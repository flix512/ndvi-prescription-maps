# SPDX-FileCopyrightText: 2026 Felix Wierling
# SPDX-License-Identifier: AGPL-3.0-or-later
import io
import struct
import zipfile

import numpy as np
import pyogrio
import shapely
from shapely.geometry import box

from ndvi_prescription_maps.geometry import reproject

X, Y = 390000, 5745000
LAT, LON, STEP = 51.5, 7.5, 0.00001
VPN_L = '<VPN A="VPN-1" B="0" C="0.0001" D="2" E="l/ha" />'
TZN_L = '<TZN A="0"><PDV A="0001" B="0" E="VPN-1" /></TZN>'


def rectangle(x, y, w, h):
    return box(X + x, Y + y, X + x + w, Y + y + h)


def shp(tmp_path, zones, srid=25832, prj=True, geometry="Polygon"):
    """{suffix: bytes} of a Shapefile; ``zones``: (area in UTM 32 or None, properties)"""
    folder = tmp_path / f"s{len(list(tmp_path.iterdir()))}"
    folder.mkdir()
    areas = np.array([None if g is None else shapely.to_wkb(reproject(g, 25832, srid) if srid != 25832 else g)
                      for g, _ in zones], dtype=object)
    names = list(zones[0][1])
    values = [np.array([p[n] for _, p in zones], dtype=object if isinstance(zones[0][1][n], str) else None) for n in names]
    pyogrio.raw.write(folder / "a.shp", areas, values, names, driver="ESRI Shapefile", geometry_type=geometry, crs=f"EPSG:{srid}")
    return {s: (folder / f"a{s}").read_bytes() for s in (".shp", ".shx", ".dbf", *([".prj"] if prj else []))}


def as_zip(*maps):
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, "w") as z:
        for stem, parts in maps:
            for suffix, data in parts.items():
                z.writestr(f"Folder/{stem}{suffix}", data)
    return "map.zip", buffer.getvalue()


ZONES = [(rectangle(0, 0, 100, 100), {"Rate": 120.5, "No": 1, "Text": "a"}),
         (rectangle(100, 0, 100, 100), {"Rate": 180.0, "No": 2, "Text": "b"})]


def grid(values):
    return b"".join(struct.pack("<i", v) for row in values for v in row)


def task(name, width, height, file="GRD00001", tzn=TZN_L, kind=2):
    return (f'<TSK A="TSK-1" B="{name}" G="1"><GRD A="{LAT}" B="{LON}" C="{STEP}" D="{STEP}" E="{width}" F="{height}" '
            f'G="{file}" I="{kind}" J="0" />{tzn}</TSK>')


def taskdata(content):
    return f'\ufeff<?xml version="1.0" encoding="utf-8"?><ISO11783_TaskData VersionMajor="4">{content}</ISO11783_TaskData>'.encode()
