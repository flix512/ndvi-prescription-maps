# SPDX-FileCopyrightText: 2026 Felix Wierling
# SPDX-License-Identifier: AGPL-3.0-or-later
"""NDVI per field from Sentinel-2 bands, calculated entirely on your computer"""
import datetime
import math
from dataclasses import dataclass
from decimal import Decimal

import numpy as np
import shapely
from shapely.geometry import box, mapping

from .copernicus import PIXEL_M, TILE_PX, Tile
from .geometry import UTM32, WGS84, check_epsg, make_valid, reproject

# Sen2Cor classes with a usable soil or plant signal: vegetation, bare soil, water, unclassified.
# Clouds, cloud shadows, dark areas, snow and defective pixels have no value.
VALID_CLASSES = {4, 5, 6, 7}
MAX_CLOUDS = 80                 # percent of the whole scene; for a field, the share of valid pixels decides
MIN_VALID_PERCENT = 50          # an image with fewer valid pixels is not usable


@dataclass
class NdviImage:
    """NDVI of a field on one day. Pixels are 10 × 10 m and count from the origin of the UTM zone to the east and north."""

    date: datetime.date
    pixels: dict             # {(column, row): NDVI × 1000}, valid pixels only
    total: int               # pixels in the field, including invalid ones
    epsg: int = UTM32

    @property
    def valid_percent(self):
        return math.floor(len(self.pixels) / self.total * 100) if self.total else 0

    @property
    def usable(self):
        return bool(self.pixels) and len(self.pixels) * 100 >= MIN_VALID_PERCENT * self.total

    @property
    def mean(self):
        return Decimal(round(sum(self.pixels.values()) / len(self.pixels))) / 1000 if self.pixels else None

    @property
    def minimum(self):
        return Decimal(min(self.pixels.values())) / 1000 if self.pixels else None

    @property
    def maximum(self):
        return Decimal(max(self.pixels.values())) / 1000 if self.pixels else None


def pixels_in_field(boundary):
    """[(column, row)] of the 10 m pixels whose centre lies in the field; rows count to the north"""
    boundary = make_valid(boundary)
    if boundary.is_empty:
        return []
    x1, y1, x2, y2 = boundary.bounds
    r, c = np.meshgrid(np.arange(math.floor(y1 / PIXEL_M), math.ceil(y2 / PIXEL_M)),
                       np.arange(math.floor(x1 / PIXEL_M), math.ceil(x2 / PIXEL_M)), indexing="ij")
    inside = shapely.contains_xy(boundary, (c + 0.5) * PIXEL_M, (r + 0.5) * PIXEL_M)
    return list(zip(c[inside].tolist(), r[inside].tolist()))


def tile_of(pixel, epsg=UTM32):
    return Tile(pixel[0] // TILE_PX, pixel[1] // TILE_PX, epsg)


def ndvi(red, nir, scene_class, present):
    """NDVI × 1000 as an integer; None without a valid value"""
    if not present or scene_class not in VALID_CLASSES or red + nir == 0:
        return None
    return round((nir - red) / (nir + red) * 1000)


def _value(pixel, tiles, epsg):
    c, r = pixel
    # Image rows start in the north; int, because unsigned band values cannot be subtracted otherwise
    return ndvi(*map(int, tiles[tile_of(pixel, epsg)][:, TILE_PX - 1 - r % TILE_PX, c % TILE_PX]))


def _tiles(pixels_per_field, epsg):
    return sorted({tile_of(p, epsg) for pixels in pixels_per_field for p in pixels})


def find_dates(session, boundaries, start, end, *, max_clouds=MAX_CLOUDS, epsg=UTM32):
    """Dates with an image in the period, latest first.

    ``boundaries``: field boundaries as Polygon or MultiPolygon in ``epsg``. Only the tiles they lie in are sent."""
    check_epsg(epsg)
    dates = set()
    for tile in _tiles(map(pixels_in_field, boundaries), epsg):
        dates |= {datetime.date.fromisoformat(d) for d in session.dates(tile, start, end, max_clouds)}
    return sorted(dates, reverse=True)


def fetch_images(session, boundaries, date, *, epsg=UTM32):
    """{key: NdviImage} for ``boundaries`` = {key: field boundary}. Fields without a single pixel are missing.

    Images with too many clouds are included, see ``NdviImage.usable``."""
    check_epsg(epsg)
    pixels = {k: p for k, boundary in boundaries.items() if (p := pixels_in_field(boundary))}
    tiles = {t: session.bands(t, date.isoformat()) for t in _tiles(pixels.values(), epsg)}
    return {k: NdviImage(date, {p: v for p in listed if (v := _value(p, tiles, epsg)) is not None}, len(listed), epsg)
            for k, listed in pixels.items()}


# --- Display ---

def level_limits(values, count=5):
    """Levels of equal width between the 5 % and 95 % value, so that outliers do not hide the differences"""
    ordered = sorted(values)
    low, high = ordered[int((len(ordered) - 1) * 0.05)], ordered[int((len(ordered) - 1) * 0.95)]
    return [low + (high - low) * i / count for i in range(1, count)] if high > low else []


def square(pixel):
    c, r = pixel
    return box(c * PIXEL_M, r * PIXEL_M, (c + 1) * PIXEL_M, (r + 1) * PIXEL_M)


def geojson(image, levels=5):
    """Pixels as GeoJSON in WGS84; ``level`` from 0 (weak) to ``levels`` - 1 (strong) for colouring"""
    limits = level_limits(image.pixels.values(), levels) if image.pixels else []
    return {"type": "FeatureCollection", "features": [
        {"type": "Feature", "properties": {"ndvi": v / 1000, "level": sum(v >= g for g in limits)},
         "geometry": mapping(reproject(square(p), image.epsg, WGS84))} for p, v in image.pixels.items()]}
