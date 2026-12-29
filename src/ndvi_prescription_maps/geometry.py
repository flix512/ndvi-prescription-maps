# SPDX-FileCopyrightText: 2026 Felix Wierling
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Coordinate systems and helpers for areas.

All calculations are done in metres, in ETRS89 / UTM. The default is zone 32 (EPSG:25832); zone 31 is 25831, zone 33 is 25833.
"""
from functools import lru_cache

import numpy as np
import shapely
from pyproj import CRS, Transformer
from shapely.geometry import MultiPolygon, Polygon

WGS84 = 4326
UTM32 = 25832
SUPPORTED = (25831, 25832, 25833)


def check_epsg(epsg):
    if epsg not in SUPPORTED:
        raise ValueError(f"EPSG:{epsg} is not supported, use one of {', '.join(map(str, SUPPORTED))}.")
    return epsg


@lru_cache(maxsize=32)
def _transformer(source, target):
    return Transformer.from_crs(CRS.from_user_input(source), CRS.from_user_input(target), always_xy=True)


def reproject(geometry, source, target):
    """Geometry from one coordinate system to another (EPSG code or WKT); the order is always east, north or longitude, latitude"""
    transformer = _transformer(source, target)
    result = shapely.transform(geometry, lambda xy: np.column_stack(transformer.transform(xy[:, 0], xy[:, 1])))
    if not np.isfinite(shapely.get_coordinates(result)).all():
        raise ValueError("Coordinates are outside the coordinate system.")
    return result


def polygons(geometry):
    """Only the areas, e.g. after repairing a self-intersecting zone"""
    if isinstance(geometry, Polygon):
        return [geometry] if not geometry.is_empty else []
    if geometry.geom_type in ("MultiPolygon", "GeometryCollection"):
        return [p for g in geometry.geoms for p in polygons(g)]
    return []


def multipolygon(geometry):
    """Polygon or MultiPolygon as a valid MultiPolygon"""
    return MultiPolygon(polygons(geometry if geometry.is_valid else shapely.make_valid(geometry)))


def make_valid(boundary):
    return boundary if boundary.is_valid else boundary.buffer(0)


def union(parts):
    """Merges rectangles with integer corners and removes redundant points on straight edges"""
    return shapely.union_all(parts).simplify(0, preserve_topology=False)
