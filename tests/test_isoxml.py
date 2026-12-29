# SPDX-FileCopyrightText: 2026 Felix Wierling
# SPDX-License-Identifier: AGPL-3.0-or-later
import pytest
from helpers import LAT, LON, STEP, VPN_L, ZONES, grid, shp, task, taskdata
from shapely.geometry import Point

from ndvi_prescription_maps import MapFileError, isoxml, read_maps
from ndvi_prescription_maps.geometry import reproject


def read(xml, **grids):
    return isoxml.read([("TASKDATA/TASKDATA.XML", taskdata(xml)), *((f"TASKDATA/{n}.bin", b) for n, b in grids.items())])


# South first: 100 l/ha below, 150 l/ha above, one row of mixed values in between; one column without a rate on the left
A, B, MIXED = 1000000, 1500000, 1240000
STRIPS = [[0, *[A] * 6]] * 4 + [[0, *[MIXED] * 6]] + [[0, *[B] * 6]] * 4


def test_grid_with_rates():
    """Position, unit and conversion; mixed values at the level border go to the most similar level"""
    (m,), messages = read(VPN_L + task("Rapeseed", 7, 9), GRD00001=grid(STRIPS))
    assert (m.name, m.unit, m.columns, messages) == ("Rapeseed", "l/ha", ["Rate (l/ha)"], [])
    assert [z.values["Rate (l/ha)"] for z in m.zones] == [100, 150]
    lower, upper = (z.area for z in m.zones)
    point = reproject(Point(LON + 4 * STEP, LAT + 2 * STEP), 4326, 25832)
    assert lower.contains(point) and not upper.contains(point)
    assert upper.area / lower.area == pytest.approx(4 / 5, rel=1e-3)      # 1,240,000 is closer to 1,000,000
    outside = reproject(Point(LON + 0.5 * STEP, LAT + 2 * STEP), 4326, 25832)
    assert not lower.contains(outside)
    assert "11.1 % of the area" in m.note and m.note.code == "smoothed"


def test_grid_without_levels_stays_unchanged():
    """Finely graded map without rate levels"""
    values = [[(y * 5 + x + 1) * 10000 for x in range(5)] for y in range(5)]
    (m,), _ = read(VPN_L + task("Fine", 5, 5), GRD00001=grid(values))
    assert len(m.zones) == 25 and m.note == ""


def test_small_island_and_edge_strip_stay():
    """Intended rates that nowhere cover 3 × 3 cells are not overwritten"""
    values = [[A] * 10 for _ in range(10)]
    for y, x in ((4, 4), (4, 5), (5, 4), (5, 5)):
        values[y][x] = B
    values[0] = values[1] = [A // 2] * 10
    values[9] = [A // 4] * 10       # one cell wide at the edge: only partly covered
    (m,), _ = read(VPN_L + task("Island", 10, 10), GRD00001=grid(values))
    assert sorted(z.values["Rate (l/ha)"] for z in m.zones) == [50, 100, 150]
    assert "10.0 % of the area" in m.note


def test_incomplete_zones_are_reported():
    """Cells must not be dropped silently"""
    kg, litres = '<PDV A="0006" B="10000" />', '<PDV A="0001" B="1000000" />'
    grid1 = bytes([1, 1, 1, 2, 2, 2] * 3)
    for two, text in ((None, "information about the rate is missing"), (kg + litres, "different kinds of rates"), (litres, "different")):
        tzn = f'<TZN A="1">{kg}</TZN>' + (f'<TZN A="2">{two}</TZN>' if two else "")
        with pytest.raises(MapFileError, match=text):
            read(task("K", 6, 3, tzn=tzn, kind=1), GRD00001=grid1)
    maps, messages = read('<XFR A="TSK00001" B="1" />' + task("K", 3, 3, tzn=f'<TZN A="1">{kg}<PDV A="0099" B="5" /></TZN>', kind=1),
                          GRD00001=bytes([1] * 9))
    assert [m.name for m in maps] == ["K (1)"]
    assert "TSK00001.XML is missing" in messages[0] and "“K (2)” skipped" in messages[1]


def test_hole_and_separate_areas():
    """A hole stays free, separate areas with the same rate are zones of their own"""
    values = [[A] * 5 + [0] + [A] * 3 for _ in range(5)]
    values[3][1] = 0
    (m,), _ = read(VPN_L + task("Hole", 9, 5), GRD00001=grid(values))
    areas = sorted((z.area for z in m.zones), key=lambda a: a.area)
    assert [1 + len(a.geoms[0].interiors) for a in areas] == [1, 2] and all(a.is_valid for a in areas)
    assert areas[1].area / areas[0].area == pytest.approx(24 / 15, rel=1e-3)


@pytest.mark.parametrize("ddi, raw, unit, rate", [("0001", 1586000, "l/ha", 158.6), ("0006", 18500, "kg/ha", 185),
                                                  ("000B", 320000, "seeds/m²", 320)])
def test_unit_from_the_data_dictionary(ddi, raw, unit, rate):
    """Without a value presentation the unit of ISO 11783-11 applies"""
    (m,), _ = read(task("K", 3, 3, tzn=f'<TZN A="0"><PDV A="{ddi}" B="0" /></TZN>'), GRD00001=grid([[raw] * 3] * 3))
    assert m.unit == unit and list(m.zones[0].values.values()) == [rate]


@pytest.mark.parametrize("unit, expected", [("Körner/m²", "seeds/m²"), ("1/m2", "seeds/m²"), ("seeds/ha", "seeds/ha"), ("m3/ha", "m³/ha")])
def test_unit_spellings(unit, expected):
    vpn = f'<VPN A="VPN-1" B="0" C="1" D="0" E="{unit}" />'
    (m,), _ = read(vpn + task("K", 3, 3), GRD00001=grid([[300] * 3] * 3))
    assert m.unit == expected and list(m.zones[0].values.values()) == [300]


def test_grid_with_zone_numbers_and_two_rates():
    """Grid with zone numbers; one map per rate; tasks in a file of their own"""
    zones = "".join(f'<TZN A="{n}"><PDV A="0006" B="{kg}" /><PDV A="0001" B="{l}" /></TZN>' for n, kg, l in
                    [(1, 10000, 1000000), (2, 20000, 3000000)])
    parts = [("TASKDATA.XML", taskdata('<XFR A="TSK00001" B="1" />')),
             ("TSK00001.XML", f'<XFC>{task("Two", 6, 3, tzn=zones, kind=1)}</XFC>'.encode()),
             ("GRD00001.BIN", bytes([1, 1, 1, 2, 2, 2] * 3))]
    kg, litres = isoxml.read(parts)[0]
    assert (kg.name, litres.name) == ("Two (1)", "Two (2)")
    assert [list(z.values.values()) for z in kg.zones] == [[100], [200]]
    assert [list(z.values.values()) for z in litres.zones] == [[100], [300]]


def test_unusable_task_is_reported():
    """The other tasks are still read"""
    maps, messages = read(VPN_L + task("Good", 3, 3) + '<TSK A="TSK-2" B="No grid" />' + task("Gone", 3, 3, "GRD00009")
                          + task("Short", 4, 4) + task("Foreign", 3, 3, tzn='<TZN A="0"><PDV A="0099" B="0" /></TZN>')
                          + task("Broken", "x", 3), GRD00001=grid([[A] * 3] * 3))
    assert [m.name for m in maps] == ["Good"] and len(messages) == 5
    text = " ".join(messages)
    for part in ("no grid", "GRD00009.bin is missing", "wrong size", "unit of the rate is unknown", "damaged"):
        assert part in text
    assert {m.code for m in messages} == {"task_skipped"}
    assert [m.details["reason"].code for m in messages] == ["no_grid", "grid_file_missing", "grid_file_size", "unit_unknown", "task_damaged"]


@pytest.mark.parametrize("parts, text", [
    ([("TASKDATA.XML", b"not xml")], "cannot be read"),
    ([("TASKDATA.XML", b'<!DOCTYPE x [<!ENTITY a "b">]><x>&a;</x>')], "cannot be read"),
    ([("TASKDATA.XML", taskdata(""))], "no readable prescription map"),
    ([("A/TASKDATA.XML", b""), ("B/TASKDATA.XML", b"")], "several TASKDATA"),
    ([("TASKDATA.XML", taskdata(VPN_L + task("Zero", 3, 3))), ("GRD00001.bin", grid([[0] * 3] * 3))], "all rates are 0"),
])
def test_read_errors(parts, text):
    with pytest.raises(MapFileError, match=text):
        isoxml.read(parts)


def test_shapefile_next_to_isoxml(tmp_path):
    """ISOXML without a map: Shapefile; otherwise a message about the Shapefile that was not read"""
    parts = [(f"SHAPE/K{s}", b) for s, b in shp(tmp_path, ZONES).items()]
    (m,), messages = read_maps([*parts, ("TASKDATA/TASKDATA.XML", taskdata(""))])
    assert m.name == "K" and not messages
    maps, messages = read_maps([*parts, ("T/TASKDATA.XML", taskdata(VPN_L + task("Iso", 3, 3))), ("T/GRD00001.bin", grid([[A] * 3] * 3))])
    assert [m.name for m in maps] == ["Iso"] and messages[0].code == "shapefile_ignored"
