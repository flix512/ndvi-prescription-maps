# SPDX-FileCopyrightText: 2026 Felix Wierling
# SPDX-License-Identifier: AGPL-3.0-or-later
from decimal import Decimal

import pytest
from helpers import rectangle
from shapely.geometry import MultiPolygon

from ndvi_prescription_maps import MapFile, NothingOnFieldError, PrescriptionMap, RawZone, Zone, from_file
from ndvi_prescription_maps.prescription import clip, share_inside, to_rate

FIELD = rectangle(0, 0, 200, 100)


def area(*r):
    return MultiPolygon([rectangle(*r)])


def simple_map(unit, *rates):
    return PrescriptionMap("K", unit, [Zone(area(i * 100, 0, 100, 100), r) for i, r in enumerate(rates)])


@pytest.mark.parametrize("value, rate", [(None, None), (-1, None), (float("nan"), None), (1e20, None), ("x", None),
                                         (0, Decimal("0.00")), (120.456, Decimal("120.46"))])
def test_to_rate(value, rate):
    assert to_rate(value) == rate


@pytest.mark.parametrize("unit, rates, amount", [
    ("kg/ha", (100, 200.5), (Decimal("300.5"), "kg")), ("seeds/m²", (100, 200.5), (Decimal("3.005"), "million seeds")),
    ("seeds/ha", (90000, 90000), (Decimal("0.18"), "million seeds"))])
def test_amount(unit, rates, amount):
    m = simple_map(unit, *rates)
    assert m.ha == 2 and m.amount == amount and m.mean_rate == Decimal(str(sum(rates))) / 2


def test_invalid_input():
    for wrong in (-5, None, 10**8):
        with pytest.raises(ValueError):
            Zone(FIELD, wrong)
    with pytest.raises(ValueError):
        PrescriptionMap("K", "buckets/ha")
    with pytest.raises(ValueError):
        PrescriptionMap("K", "kg/ha", epsg=4326)


def test_geojson():
    (a, b) = simple_map("kg/ha", 1, 2).geojson()["features"]
    assert (a["properties"], b["id"]) == ({"rate": 1.0}, 2) and 7 < a["geometry"]["coordinates"][0][0][0][0] < 8


@pytest.fixture
def large_map():
    """4 ha, 2 ha of them on the field: one zone entirely, one half, one not at all"""
    return MapFile("Large", ["R"], [RawZone(area(*r), {"R": v}) for r, v in
                                    [((0, 0, 100, 100), 100), ((100, 0, 100, 200), 200), ((0, 100, 100, 100), 300)]])


def test_from_file_with_and_without_clipping(large_map):
    whole, _ = from_file(large_map, "R", unit="kg/ha")
    assert (len(whole.zones), whole.ha, whole.amount[0]) == (3, 4, 800)
    assert share_inside(FIELD, [z.area for z in whole.zones]) == pytest.approx(0.5)
    clipped, skipped = from_file(large_map, "R", unit="kg/ha", boundary=FIELD, name="N", field_name="Meadow")
    assert (len(clipped.zones), clipped.ha, clipped.amount[0], clipped.name, skipped) == (2, 2, 300, "N", 0)


def test_from_file_reports_skipped_zones_and_missing_input(large_map):
    large_map.zones[2].values["R"] = -9999
    assert from_file(large_map, "R", unit="kg/ha")[1] == 1
    with pytest.raises(ValueError, match="unit"):
        from_file(large_map, "R")
    with pytest.raises(ValueError, match="column"):
        from_file(large_map, "Rate", unit="kg/ha")
    with pytest.raises(NothingOnFieldError):
        from_file(large_map, "R", unit="kg/ha", boundary=rectangle(5000, 0, 100, 100))


def test_clipping_leaves_no_slivers():
    """Remainders below 1 m² are dropped"""
    assert clip(FIELD, [area(-50, 0, 50.005, 100)]) == [None]


# --- Rates in % of a base rate ---

def percent_map(base_rate="200", base_unit="kg/ha", rates=(80, 120)):
    return PrescriptionMap("K", "%", [Zone(area(i * 100, 0, 100, 100), r) for i, r in enumerate(rates)],
                           base_rate=base_rate, base_unit=base_unit)


def test_levels():
    """2 ha × 150 kg/ha and 1 ha × 200 kg/ha"""
    levels = simple_map("kg/ha", 200, 150, 150).levels()
    assert [(s.rate, s.per_ha, s.zones, s.ha, s.amount) for s in levels] == [(150, 150, 2, 2, 300), (200, 200, 1, 1, 200)]


def test_percent_of_a_base_rate():
    m = percent_map()
    assert [(s.per_ha, s.amount) for s in m.levels()] == [(160, 160), (240, 240)]
    assert (m.mean_rate, m.per_ha(m.mean_rate), m.amount) == (100, 200, (400, "kg"))


@pytest.mark.parametrize("base_unit, base_rate, amount", [("seeds/m²", 10, "0.2"), ("seeds/ha", 90000, "0.18")])
def test_percent_for_sowing(base_unit, base_rate, amount):
    assert percent_map(base_rate, base_unit).amount == (Decimal(amount), "million seeds")


@pytest.mark.parametrize("extra", [{}, {"base_rate": 200}, {"base_unit": "kg/ha"}, {"base_rate": 0, "base_unit": "kg/ha"},
                                   {"base_rate": "1.8755", "base_unit": "kg/ha"}, {"base_rate": 200, "base_unit": "%"},
                                   {"base_rate": "x", "base_unit": "kg/ha"}])
def test_percent_needs_a_base_rate(extra):
    with pytest.raises(ValueError):
        PrescriptionMap("K", "%", **extra)


def test_base_rate_only_for_percent():
    with pytest.raises(ValueError, match="only allowed"):
        PrescriptionMap("K", "kg/ha", base_rate=200, base_unit="kg/ha")


@pytest.mark.parametrize("column", ["PERCENT", "PROZENT"])
def test_percent_column_only_with_unit_percent(column):
    """Otherwise 80 % would become 80 kg/ha"""
    source = MapFile("K", [column], [RawZone(area(0, 0, 100, 100), {column: 80})])
    with pytest.raises(ValueError, match="percentages"):
        from_file(source, column, unit="kg/ha")
    m, _ = from_file(source, column, unit="%", base_rate=200, base_unit="kg/ha")
    assert m.amount == (160, "kg")
