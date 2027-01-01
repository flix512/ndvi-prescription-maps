# SPDX-FileCopyrightText: 2026 Felix Wierling
# SPDX-License-Identifier: AGPL-3.0-or-later
import datetime
from decimal import Decimal

import pytest
from helpers import Y
from shapely.geometry import MultiPolygon, box

from ndvi_prescription_maps import (NdviError, NdviImage, NotComparableError, common_valid_percent, from_ndvi_zones, make_zones,
                                    write_shapefile)
from ndvi_prescription_maps.ndvi import pixels_in_field
from ndvi_prescription_maps.zones import _cells, _combine

X = 391000
FIELD = box(X + 3, Y + 4, X + 303, Y + 104)      # 300 × 100 m, boundary not on the pixel grid


def image(boundary, value, date=datetime.date(2026, 6, 20)):
    """``value(column, row)`` from the south-west corner, None = no valid value"""
    every = pixels_in_field(boundary)
    values = {(c, r): value(c - X // 10, r - Y // 10) for c, r in every}
    return NdviImage(date, {p: v for p, v in values.items() if v is not None}, len(every))


def thirds(c, r):
    return 300 if c < 10 else 500 if c < 20 else 800


def test_zones_cover_the_field_without_overlap():
    result = make_zones(image(FIELD, thirds), FIELD, 3)
    assert [(z.number, z.level, z.mean) for z in result] == [(1, 0, Decimal("0.3")), (2, 1, Decimal("0.5")), (3, 2, Decimal("0.8"))]
    areas = [a for z in result for a in z.areas]
    assert sum(a.area for a in areas) == pytest.approx(FIELD.area, abs=1)
    for i, a in enumerate(areas):
        assert a.is_valid and a.difference(FIELD).area < 0.01
        assert all(a.intersection(b).area < 0.01 for b in areas[i + 1:])
    assert result[0].areas[0].bounds[0] == pytest.approx(X + 3)       # weak is in the west


@pytest.mark.parametrize("cells, stays", [(4, False), (5, True)])
def test_patches_below_500_m2_are_merged(cells, stays):
    i = image(FIELD, lambda c, r: 800 if r == 5 and 3 <= c < 3 + cells else thirds(c, r))
    assert len(make_zones(i, FIELD, 3)[2].areas) == (2 if stays else 1)


def test_pixels_without_value_belong_to_the_nearest_zone():
    i = image(FIELD, lambda c, r: None if c < 4 or (c, r) == (25, 5) else thirds(c, r))
    result = make_zones(i, FIELD, 3)
    assert [round(z.ha, 1) for z in result] == [1, 1, 1] and [len(z.areas) for z in result] == [1, 1, 1]


# --- Fields made of several parts ---

LARGE, SMALL = box(X, Y, X + 200, Y + 100), box(X + 1000, Y, X + 1100, Y + 100)      # 2 ha and 1 ha, 800 m apart
PARTS = MultiPolygon([LARGE, SMALL])


def test_part_without_valid_value_belongs_to_the_nearest_zone():
    result = make_zones(image(PARTS, lambda c, r: None if c >= 100 else 300 if c < 10 else 800), PARTS, 3)
    assert sum(z.ha for z in result) == pytest.approx(3)
    assert [(z.mean, round(z.ha, 2), round(z.unrated_ha, 2)) for z in result] == [(Decimal("0.3"), 1, 0), (Decimal("0.8"), 2, 1)]


def test_unrated_part_is_not_torn_apart():
    """One zone for the whole part, even if other zones are nearest to some of its pixels"""
    parts = MultiPolygon([LARGE, box(X, Y + 200, X + 200, Y + 250)])
    result = make_zones(image(parts, lambda c, r: None if r >= 20 else 300 if c < 10 else 800), parts, 3)
    assert sum(z.ha for z in result) == pytest.approx(3) and sorted(round(z.unrated_ha, 2) for z in result) == [0, 1]


def test_nearest_zone_after_merging_small_patches():
    """A patch below 500 m² at the edge does not pass its level on"""
    i = image(PARTS, lambda c, r: None if c >= 100 else 300 if c >= 17 and 4 <= r < 6 else 800 if c >= 10 else 300)
    result = make_zones(i, PARTS, 3)
    assert [round(z.unrated_ha, 2) for z in result] == [0, 1]


def test_part_too_narrow_for_a_whole_pixel():
    """Its mixed pixels are not rated as long as the field has whole ones"""
    parts = MultiPolygon([LARGE, box(X + 1000, Y + 2, X + 1100, Y + 9)])
    result = make_zones(image(parts, lambda c, r: 300 if c < 10 else 800), parts, 3)
    assert sum(z.ha for z in result) == pytest.approx(Decimal("2.07")) and sum(z.unrated_ha for z in result) == pytest.approx(Decimal("0.07"))


def test_unrated_part_next_to_a_rated_one():
    """Shares pixels with its neighbour, e.g. across a track: its area is still reported"""
    parts = MultiPolygon([LARGE, box(X + 204, Y, X + 304, Y + 100)])
    result = make_zones(image(parts, lambda c, r: None if c >= 20 else 300 if c < 10 else 800), parts, 3)
    assert sum(z.ha for z in result) == pytest.approx(3) and sum(z.unrated_ha for z in result) == pytest.approx(1)


def test_part_with_a_value_on_one_of_two_days_is_rated():
    days = [image(PARTS, v, d) for v, d in ((lambda c, r: 300 if c < 10 else 800, datetime.date(2026, 5, 1)),
                                            (lambda c, r: None if c >= 100 else 300 if c < 10 else 800, datetime.date(2026, 6, 1)))]
    assert sum(z.unrated_ha for z in make_zones(days, PARTS, 3)) == 0


def test_parts_with_values_are_all_rated():
    result = make_zones(image(PARTS, lambda c, r: 500 if c >= 100 else 300 if c < 10 else 800), PARTS, 3)
    assert [(z.mean, round(z.ha, 2), z.unrated_ha) for z in result] == [
        (Decimal("0.3"), 1, 0), (Decimal("0.5"), 1, 0), (Decimal("0.8"), 1, 0)]


def test_uniform_and_very_small_field():
    (zone,) = make_zones(image(FIELD, lambda c, r: 600), FIELD, 5)
    assert zone.ha == pytest.approx(3)
    small = box(X, Y, X + 20, Y + 20)
    (zone,) = make_zones(image(small, lambda c, r: 300 + 500 * c), small, 3)
    assert zone.ha == pytest.approx(Decimal("0.04"))


def test_edge_pixels_do_not_count():
    """Mixed pixels at the edge (hedge, track) form no zone and shift neither levels nor means"""
    result = make_zones(image(FIELD, lambda c, r: 100 if c in (0, 30) or r in (0, 10) else thirds(c, r)), FIELD, 3)
    assert [(z.mean, len(z.areas)) for z in result] == [(Decimal("0.3"), 1), (Decimal("0.5"), 1), (Decimal("0.8"), 1)]


def test_narrow_field_without_a_whole_pixel():
    """Then all pixels count"""
    narrow = box(X, Y + 2, X + 300, Y + 9)
    assert [z.mean for z in make_zones(image(narrow, thirds), narrow, 3)] == [Decimal("0.3"), Decimal("0.5"), Decimal("0.8")]


def test_no_valid_pixels_or_wrong_count():
    with pytest.raises(NdviError, match="no pixel") as e:
        make_zones(image(FIELD, lambda c, r: None), FIELD, 3)
    assert e.value.code == "no_valid_pixel"
    with pytest.raises(ValueError, match="3, 4 or 5"):
        make_zones(image(FIELD, thirds), FIELD, 7)


def test_map_from_zones():
    zones = make_zones(image(FIELD, thirds), FIELD, 3)
    m = from_ndvi_zones(zones, [200, 180, "150.5"], name="N 2nd dose", unit="kg/ha", field_name="Meadow")
    assert [z.rate for z in m.zones] == [200, 180, Decimal("150.5")] and m.ha == pytest.approx(3)
    assert write_shapefile(m)
    with pytest.raises(ValueError):
        from_ndvi_zones(zones, [200, 180], name="N", unit="kg/ha")


# --- Several images ---

MAY, JUNE, JULY = datetime.date(2026, 5, 10), datetime.date(2026, 6, 10), datetime.date(2026, 7, 10)


def shapes(result):
    return [[a.normalize().wkt for a in z.areas] for z in result]


def combine(*images):
    return _combine(images, FIELD, _cells(FIELD))


def test_same_pattern_with_different_ndvi():
    """Each day counts relative to its field mean; the zones stay the same"""
    a, b = image(FIELD, thirds, MAY), image(FIELD, lambda c, r: thirds(c, r) // 2, JUNE)
    result = make_zones([a, b], FIELD, 3)
    assert shapes(result) == shapes(make_zones(a, FIELD, 3)) == shapes(make_zones([a], FIELD, 3))
    # 29 × 9 pixels are entirely inside the field, 9 × 9 with 300, 10 × 9 with 500 and 10 × 9 with 800; mean 541
    assert [z.mean for z in result] == [55, 92, 148]


def test_weak_spot_on_one_of_three_days():
    """Its influence drops to a third"""
    def with_spot(c, r):
        return 300 if 5 <= c < 15 and 3 <= r < 7 else 600
    a, b, d = (image(FIELD, v, t) for v, t in ((lambda c, r: 600, MAY), (with_spot, JUNE), (lambda c, r: 600, JULY)))
    x, y = X // 10, Y // 10

    def gap(v):
        return v[(x + 20, y + 5)] - v[(x + 10, y + 5)]
    alone = gap(combine(b, b))
    assert alone > 50 and gap(combine(a, b, d)) == pytest.approx(alone / 3, abs=0.01)


def test_cloud_on_one_day():
    """The average of the other days counts, the field mean only uses pixels valid on all days"""
    a, b = image(FIELD, thirds, MAY), image(FIELD, lambda c, r: None if c >= 20 else thirds(c, r), JUNE)
    assert shapes(make_zones([a, b], FIELD, 3)) == shapes(make_zones(a, FIELD, 3))
    assert 60 < common_valid_percent([a, b], FIELD) < 70


def test_uniform_days_give_one_zone():
    """Calculation residues do not form levels"""
    assert len(make_zones([image(FIELD, lambda c, r: 600, MAY), image(FIELD, lambda c, r: 700, JUNE)], FIELD, 3)) == 1


def test_days_that_cannot_be_compared():
    a = image(FIELD, lambda c, r: thirds(c, r) if c < 18 else None, MAY)
    b = image(FIELD, lambda c, r: thirds(c, r) if c >= 12 else None, JUNE)
    with pytest.raises(NotComparableError, match="Less than 50 %"):
        make_zones([a, b], FIELD)
    bare = image(FIELD, lambda c, r: -50, JUNE)
    with pytest.raises(NotComparableError, match="2026-06-10 shows no crop") as e:
        make_zones([image(FIELD, thirds, MAY), bare], FIELD)
    assert e.value.details == {"date": JUNE}
    assert make_zones(bare, FIELD)        # possible on its own


def test_images_that_do_not_belong_together():
    a, b = image(FIELD, thirds, MAY), image(FIELD, thirds, JUNE)
    b.epsg = 25833
    with pytest.raises(ValueError, match="UTM"):
        make_zones([a, b], FIELD)
    with pytest.raises(ValueError, match="at least one"):
        make_zones([], FIELD)
    other = box(X + 1000, Y, X + 1300, Y + 100)       # images of another field
    with pytest.raises(NotComparableError):
        make_zones([a, a], other)


def test_percent_map_from_three_days():
    zones = make_zones([image(FIELD, thirds, d) for d in (MAY, JUNE, JULY)], FIELD, 3)
    m = from_ndvi_zones(zones, [120, 100, 80], name="K", unit="%", base_rate=200, base_unit="kg/ha")
    assert [s.per_ha for s in m.levels()] == [160, 200, 240]
