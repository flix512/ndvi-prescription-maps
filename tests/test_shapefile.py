# SPDX-FileCopyrightText: 2026 Felix Wierling
# SPDX-License-Identifier: AGPL-3.0-or-later
import io
import struct
import zipfile

import numpy as np
import pyogrio
import pytest
import shapely
from helpers import X, Y, ZONES, as_zip, rectangle, shp
from shapely.geometry import MultiPolygon, Polygon

from ndvi_prescription_maps import MapFileError, PrescriptionMap, Zone, read_maps, write_shapefile
from ndvi_prescription_maps.geometry import reproject


def read(files, **kw):
    (source,), messages = read_maps(files, **kw)
    assert not messages
    return source


@pytest.mark.parametrize("srid, prj", [(25832, True), (4326, True), (3857, True), (25833, True), (25832, False), (4326, False)])
def test_reading_reprojects(tmp_path, srid, prj):
    source = read([as_zip(("Map", shp(tmp_path, ZONES, srid, prj)))])
    assert source.name == "Map" and set(source.columns) == {"Rate", "No"}      # no text columns
    area = source.zones[0].area
    assert area.area == pytest.approx(10000, rel=1e-4)
    assert area.centroid.x == pytest.approx(X + 50, abs=0.05) and area.centroid.y == pytest.approx(Y + 50, abs=0.05)
    assert source.zones[0].values == {"Rate": 120.5, "No": 1}


def test_single_files_and_upper_case(tmp_path):
    assert len(read([(f"K{s.upper()}", b) for s, b in shp(tmp_path, ZONES).items()]).zones) == 2


def test_self_intersecting_zone_is_repaired(tmp_path):
    bow = Polygon(((X, Y), (X + 100, Y + 100), (X + 100, Y), (X, Y + 100), (X, Y)))
    area = read([as_zip(("K", shp(tmp_path, [(bow, {"Rate": 5})])))]).zones[0].area
    assert area.is_valid and area.area == pytest.approx(5000)


def test_read_errors(tmp_path):
    parts = shp(tmp_path, ZONES)
    for files, code in [
        ([("x.zip", b"not a zip")], "zip_unreadable"),
        ([("x.pdf", b"%PDF")], "no_map"),
        ([], "no_map"),
        ([("x.shp", parts[".shp"])], "missing_parts"),
        ([as_zip(("A", parts), ("B", parts))], "several_shapefiles"),
        ([(f"x{s}", b"nonsense") for s in parts], "shapefile_unreadable"),
        ([as_zip(("P", shp(tmp_path, [(ZONES[0][0].centroid, {"Rate": 1})], geometry="Point")))], "not_areas"),
        ([as_zip(("T", shp(tmp_path, [(ZONES[0][0], {"Text": "a"})])))], "no_number_column"),
    ]:
        with pytest.raises(MapFileError) as e:
            read(files)
        assert e.value.code == code
    with pytest.raises(MapFileError, match="Missing parts of the Shapefile: .shx, .dbf"):
        read([("x.shp", parts[".shp"])])


def test_zip_too_large(monkeypatch, tmp_path):
    monkeypatch.setattr("ndvi_prescription_maps.reader.MAX_BYTES", 10)
    with pytest.raises(MapFileError, match="too large"):
        read([as_zip(("A", shp(tmp_path, ZONES)))])


def test_row_without_area_and_empty_number(tmp_path):
    zones = [(rectangle(0, 0, 10, 10), {"Rate": 5.0}), (None, {"Rate": 6.0}), (rectangle(20, 0, 10, 10), {"Rate": float("nan")})]
    source = read([as_zip(("K", shp(tmp_path, zones)))])
    assert [z.values["Rate"] for z in source.zones] == [5, None] and source.skipped == 1


@pytest.mark.parametrize("encoding, cpg", [("UTF-8", True), ("UTF-8", False), ("ISO-8859-1", True), ("ISO-8859-1", False)])
def test_column_names_with_umlauts_and_yes_no_columns(tmp_path, encoding, cpg):
    pyogrio.raw.write(tmp_path / "u.shp", np.array([shapely.to_wkb(rectangle(0, 0, 100, 100))], dtype=object),
                      [np.array([100.5]), np.array([True])], ["Düngung", "on"], driver="ESRI Shapefile", geometry_type="Polygon",
                      crs="EPSG:25832", encoding=encoding)
    files = [(f"u{s}", (tmp_path / f"u{s}").read_bytes()) for s in (".shp", ".shx", ".dbf", ".prj", *([".cpg"] if cpg else []))]
    assert read(files).zones[0].values == {"Düngung": 100.5, "on": 1}


# --- Writing ---

@pytest.fixture
def prescription():
    return PrescriptionMap("N 1st dose", "kg/ha", [Zone(MultiPolygon([rectangle(0, 0, 100, 100)]), 100),
                                                  Zone(MultiPolygon([rectangle(100, 0, 100, 100)]), 200.5)], field_name="Große Wiese")


def test_writing(prescription, tmp_path):
    data = write_shapefile(prescription)
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        assert sorted(z.namelist()) == [f"Grosse_Wiese_N_1st_dose{s}" for s in (".dbf", ".prj", ".shp", ".shx")]
        # as a Windows ZIP without a folder, this is how the CCI 1200 reads it
        assert {(i.create_system, i.compress_type) for i in z.infolist()} == {(0, zipfile.ZIP_DEFLATED)}
        assert z.testzip() is None
        z.extractall(tmp_path)
    path = tmp_path / "Grosse_Wiese_N_1st_dose.shp"
    info = pyogrio.read_info(path)
    assert info["fields"].tolist() == ["ZONE", "RATE"] and "4326" in info["crs"]
    x1, y1, x2, y2 = info["total_bounds"]
    assert 6 < x1 < x2 < 9 and 51 < y1 < y2 < 53        # longitude, latitude
    _, _, _, (zone, rate) = pyogrio.raw.read(path)
    assert zone.tolist() == [1, 2] and rate.tolist() == [100, 200.5]
    source = read([("k.zip", data)])                    # can be read back unchanged
    assert source.zones[0].area.area == pytest.approx(10000, rel=1e-6)


def test_table_has_fixed_widths(prescription):
    """dBASE III layout: header, two number fields, one row per zone"""
    with zipfile.ZipFile(io.BytesIO(write_shapefile(prescription))) as z:
        dbf = z.read("Grosse_Wiese_N_1st_dose.dbf")
    count, header, record = struct.unpack("<IHH", dbf[4:12])
    assert (count, header, record, len(dbf)) == (2, 97, 21, 97 + 2 * 21 + 1)
    assert dbf[97:118] == b"      1        100.00"


@pytest.mark.parametrize("base_rate, unit, rates", [("200", "kg/ha", [160, 240]), ("0.12", "l/ha", [0.096, 0.144])])
def test_writing_in_percent(base_rate, unit, rates):
    """PERCENT and the calculated RATE; both can be chosen again when reading"""
    zones = [Zone(MultiPolygon([rectangle(x, 0, 100, 100)]), p) for x, p in ((0, 80), (100, 120))]
    m = PrescriptionMap("K", "%", zones, base_rate=base_rate, base_unit=unit)
    source = read([("k.zip", write_shapefile(m))])
    assert source.columns == ["ZONE", "PERCENT", "RATE"]
    assert [(z.values["PERCENT"], z.values["RATE"]) for z in source.zones] == list(zip([80, 120], rates))
    assert read([("k.zip", write_shapefile(m, rate_column="MENGE", percent_column="PROZENT"))]).columns == ["ZONE", "PROZENT", "MENGE"]


@pytest.mark.parametrize("name", ["", "more_than_10", "Menge ä", "zone", "PERCENT"])
def test_invalid_column_names(prescription, name):
    with pytest.raises(ValueError, match="Column names"):
        write_shapefile(prescription, rate_column=name)


def test_multipart_zone_with_hole_in_round_trip(prescription):
    hole = Polygon(rectangle(0, 0, 100, 100).exterior, [rectangle(40, 40, 20, 20).exterior])
    prescription.zones = [Zone(MultiPolygon([hole, rectangle(150, 0, 10, 10)]), 5)]
    source = read([("k.zip", write_shapefile(prescription))])
    assert len(source.zones) == 1 and source.zones[0].area.area == pytest.approx(9700, rel=1e-6)


def test_other_utm_zone(prescription):
    """East of 12° longitude the fields are in zone 33"""
    prescription.epsg = 25833
    back = read([("k.zip", write_shapefile(prescription))], epsg=25833)
    assert back.epsg == 25833 and back.zones[0].area.centroid.x == pytest.approx(X + 50, abs=0.01)
    in_32 = read([("k.zip", write_shapefile(prescription))]).zones[0].area
    assert in_32.centroid.distance(reproject(prescription.zones[0].area, 25833, 25832).centroid) < 0.01


def test_empty_map_is_not_written(prescription):
    prescription.zones = []
    with pytest.raises(ValueError):
        write_shapefile(prescription)


def test_name_without_usable_characters(prescription):
    prescription.field_name, prescription.name = "", "…"
    with zipfile.ZipFile(io.BytesIO(write_shapefile(prescription))) as z:
        assert "Map.shp" in z.namelist()
