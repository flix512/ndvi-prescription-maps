# SPDX-FileCopyrightText: 2026 Felix Wierling
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Read and write prescription maps as Shapefile"""
import datetime
import io
import math
import re
import struct
import tempfile
import zipfile
from pathlib import Path

import numpy as np
import pyogrio
import shapely
from pyogrio.errors import DataLayerError, DataSourceError
from pyproj.exceptions import ProjError

from .geometry import UTM32, WGS84, check_epsg, multipolygon, reproject
from .mapfile import MAX_ZONES, MapFile, MapFileError, RawZone
from .prescription import PERCENT_COLUMN

SUFFIXES = (".shp", ".shx", ".dbf", ".prj", ".cpg")
REQUIRED = (".shp", ".shx", ".dbf")
ZONE_COLUMN = "ZONE"
RATE_COLUMN = "RATE"


def _select(files):
    """Name and {suffix: bytes} of the one Shapefile"""
    found = {}
    for name, data in files:
        path = Path(name)
        if path.suffix.lower() in SUFFIXES:
            found.setdefault(str(path.with_suffix("")).lower(), (path.stem, {}))[1][path.suffix.lower()] = data
    with_shp = [f for f in found.values() if ".shp" in f[1]]
    if not with_shp:
        raise MapFileError("No prescription map found. Please select the ZIP file, for a Shapefile .shp, .shx and .dbf together, "
                           "or for ISOXML all files of the TASKDATA folder.", "no_map")
    if len(with_shp) > 1:
        raise MapFileError("The selection contains several Shapefiles; please read them one by one.", "several_shapefiles")
    name, parts = with_shp[0]
    if missing := [s for s in REQUIRED if s not in parts]:
        raise MapFileError(f"Missing parts of the Shapefile: {', '.join(missing)}.", "missing_parts", missing=missing)
    return name, parts


def _source_crs(info, geometries, epsg):
    if info["crs"]:
        return info["crs"]
    x1, y1, x2, y2 = shapely.total_bounds(geometries)
    if -180 <= x1 <= x2 <= 180 and -90 <= y1 <= y2 <= 90:
        return WGS84
    if 200000 < x1 <= x2 < 900000 and 5000000 < y1 <= y2 < 6200000:
        return epsg
    raise MapFileError("The coordinate system is unknown; please include the .prj file.", "unknown_crs")


def read(files, *, epsg=UTM32) -> MapFile:
    """Map from [(file name, bytes)], see ``reader.unpack``.

    ``epsg``: UTM zone of the result; it is also assumed for files with UTM coordinates but without .prj."""
    check_epsg(epsg)
    name, parts = _select(files)
    with tempfile.TemporaryDirectory() as folder:
        for suffix, data in parts.items():
            (Path(folder) / f"map{suffix}").write_bytes(data)
        if ".cpg" not in parts and _names_in_utf8(parts[".dbf"]):
            (Path(folder) / "map.cpg").write_text("UTF-8")
        try:
            return _read(name, Path(folder) / "map.shp", epsg)
        except (DataSourceError, DataLayerError, ProjError, shapely.errors.ShapelyError, UnicodeDecodeError, ValueError) as e:
            raise MapFileError("The Shapefile cannot be read.", "shapefile_unreadable") from e


def _names_in_utf8(dbf):
    """Without .cpg GDAL assumes Latin-1; UTF-8 column names such as “Düngung” would be garbled"""
    header = dbf[32:int.from_bytes(dbf[8:10], "little")]
    try:
        for i in range(0, len(header) - 31, 32):
            header[i:i + 11].split(b"\0")[0].decode()
    except UnicodeDecodeError:
        return False
    return True


def _number(value):
    """Python number, 1 and 0 for yes and no; None for empty fields, which arrive as NaN"""
    value = value.item()
    if isinstance(value, bool):
        return int(value)
    return None if isinstance(value, float) and math.isnan(value) else value


def _read(name, path, epsg):
    info = pyogrio.read_info(path, force_feature_count=True)
    count = info["features"]
    if count == 0:
        raise MapFileError("The Shapefile is empty.", "shapefile_empty")
    if count > MAX_ZONES:
        raise MapFileError(f"The Shapefile has more than {MAX_ZONES} zones.", "too_many_zones", maximum=MAX_ZONES)
    if "Polygon" not in (info["geometry_type"] or ""):
        raise MapFileError("The Shapefile contains points or lines, not areas.", "not_areas")
    columns = [f for f, dtype in zip(info["fields"].tolist(), info["dtypes"]) if str(dtype).startswith(("int", "float", "bool"))]
    if not columns:
        raise MapFileError("The Shapefile has no column with numbers.", "no_number_column")
    meta, _, wkb, values = pyogrio.raw.read(path, columns=columns, force_2d=True)
    geometries = shapely.from_wkb(wkb)
    values = dict(zip(meta["fields"].tolist(), values))
    source = _source_crs(info, geometries, epsg)
    zones = []
    for i, geometry in enumerate(geometries):
        if geometry is None or geometry.is_empty:
            continue
        area = multipolygon(reproject(geometry, source, epsg))
        if not area.is_empty:
            zones.append(RawZone(area, {c: _number(values[c][i]) for c in columns}))
    if not zones:
        raise MapFileError("The Shapefile contains no areas.", "no_areas")
    return MapFile(name=name, columns=columns, zones=zones, skipped=count - len(zones), epsg=epsg)


def file_stem(prescription):
    """Short name without umlauts and special characters, so that every terminal can read it"""
    text = f"{prescription.field_name}_{prescription.name}".translate(str.maketrans(
        {"ä": "ae", "ö": "oe", "ü": "ue", "Ä": "Ae", "Ö": "Oe", "Ü": "Ue", "ß": "ss"}))
    return re.sub(r"[^A-Za-z0-9]+", "_", text).strip("_")[:40] or "Map"


def _dbf(columns, rows):
    """Table in dBASE III format; ``columns``: (name, width, decimals), ``rows``: numbers in this order.

    Written by hand, because pyogrio cannot set the field widths."""
    today = datetime.date.today()
    header = struct.pack("<4BIHH17xB2x", 3, today.year - 1900, today.month, today.day, len(rows), 32 + 32 * len(columns) + 1,
                         1 + sum(width for _, width, _ in columns), 0x57)
    fields = b"".join(struct.pack("<11sc4xBB14x", name.encode(), b"N", width, decimals) for name, width, decimals in columns)
    records = "".join(" " + "".join(f"{v:>{width}.{decimals}f}" for v, (_, width, decimals) in zip(row, columns)) for row in rows)
    return header + fields + b"\r" + records.encode() + b"\x1a"


def _table(prescription, rate_column, percent_column):
    if not prescription.in_percent:
        return _dbf([(ZONE_COLUMN, 6, 0), (rate_column, 14, 2)], [(i, z.rate) for i, z in enumerate(prescription.zones, 1)])
    return _dbf([(ZONE_COLUMN, 6, 0), (percent_column, 14, 2), (rate_column, 21, 4)],
                [(i, z.rate, float(prescription.per_ha(z.rate))) for i, z in enumerate(prescription.zones, 1)])


def write_shapefile(prescription, *, rate_column=RATE_COLUMN, percent_column=PERCENT_COLUMN) -> bytes:
    """ZIP for the USB stick: areas in WGS84, column RATE per hectare.

    The files are in the ZIP without a folder and are marked as created on Windows: a CCI 1200 only read ZIP files built
    like this without unpacking them, not those with a folder SHAPE.

    For rates in % there is an additional column PERCENT; RATE is then calculated, with four decimals for the small rates
    in crop protection. Other column names: up to 10 letters, digits or underscores."""
    if not prescription.zones:
        raise ValueError("The map has no zones.")
    if len(prescription.zones) > MAX_ZONES:
        raise ValueError(f"The map has more than {MAX_ZONES} zones.")
    names = [ZONE_COLUMN, rate_column, percent_column]
    if not all(re.fullmatch(r"[A-Za-z][A-Za-z0-9_]{0,9}", n) for n in names) or len({n.upper() for n in names}) < 3:
        raise ValueError("Column names must differ and have up to 10 letters, digits or underscores.")
    areas = np.array([shapely.to_wkb(reproject(z.area, prescription.epsg, WGS84)) for z in prescription.zones], dtype=object)
    stem = file_stem(prescription)
    with tempfile.TemporaryDirectory() as folder:
        target = Path(folder) / f"{stem}.shp"
        pyogrio.raw.write(target, areas, [np.arange(1, len(areas) + 1, dtype="int32")], [ZONE_COLUMN], driver="ESRI Shapefile",
                          geometry_type="MultiPolygon", crs=f"EPSG:{WGS84}")
        target.with_suffix(".dbf").write_bytes(_table(prescription, rate_column, percent_column))
        buffer = io.BytesIO()
        with zipfile.ZipFile(buffer, "w", zipfile.ZIP_DEFLATED) as z:
            for suffix in (*REQUIRED, ".prj"):
                file = target.with_suffix(suffix)
                entry = zipfile.ZipInfo.from_file(file, file.name)
                entry.create_system = 0         # Windows; Python on Linux would set Unix
                entry.compress_type = zipfile.ZIP_DEFLATED
                z.writestr(entry, file.read_bytes())
    return buffer.getvalue()
