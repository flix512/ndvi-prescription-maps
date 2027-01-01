# SPDX-FileCopyrightText: 2026 Felix Wierling
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Zones from NDVI images, from weak to strong crop"""
import math
from collections import Counter, deque
from dataclasses import dataclass
from decimal import Decimal

import numpy as np
import shapely
from shapely.geometry import MultiPolygon

from .copernicus import PIXEL_M
from .geometry import make_valid, polygons, union
from .messages import DisplayError
from .ndvi import MIN_VALID_PERCENT, NdviImage, level_limits, pixels_in_field, square
from .prescription import SLIVER_M2

ZONE_COUNTS = (3, 4, 5)
MIN_PATCH_M2 = 500          # smaller patches merge into the neighbouring zone, so that the map can be driven
SIDES = ((-1, 0), (1, 0), (0, -1), (0, 1))
NEIGHBOURS = (*SIDES, (-1, -1), (-1, 1), (1, -1), (1, 1))


class NdviError(DisplayError, ValueError):
    """No zones can be made from the images."""


class NotComparableError(NdviError):
    """The images cannot be combined."""


@dataclass
class NdviZone:
    number: int             # 1 = weakest crop
    level: int              # 0 to count - 1, for colouring; levels without an area are missing
    mean: Decimal | None    # NDVI, for several images % of the field mean; None without a valid pixel
    areas: list             # connected parts (MultiPolygon, UTM)
    unrated_m2: float = 0   # area of field parts without a rated pixel, which only follow the nearest zone

    @property
    def ha(self):
        return Decimal(str(sum(a.area for a in self.areas))) / 10000

    @property
    def unrated_ha(self):
        return Decimal(str(self.unrated_m2)) / 10000


def _days(images, boundary):
    """({pixel: value} inside the field for each image, share of pixels valid in all of them in %)"""
    field = set(pixels_in_field(boundary))
    days = [{p: v for p, v in i.pixels.items() if p in field} for i in images]
    return days, 100 * len(set.intersection(*map(set, days))) / (len(field) or 1)


def common_valid_percent(images, boundary):
    """Share of the pixels in the field that have a valid value in all images, in %"""
    return _days(images, boundary)[1]


def _combine(images, boundary, cells):
    """{pixel: % of the field mean}, averaged over the images with a valid value.

    Each image is related to its own mean, otherwise a day with a high NDVI would count more. The mean only uses pixels
    that are valid on all days, otherwise clouds would shift it."""
    days, share = _days(images, boundary)
    if share < MIN_VALID_PERCENT:
        raise NotComparableError(f"Less than {MIN_VALID_PERCENT} % of the pixels have a valid value on all selected days. "
                                 "Please choose other images.", "too_few_common_pixels", minimum=MIN_VALID_PERCENT)
    common = set.intersection(*map(set, days))
    if not common:
        return {}
    basis = [p for p in common if cells.get(p) == PIXEL_M * PIXEL_M] or common
    means = [sum(d[p] for p in basis) / len(basis) for d in days]
    for image, mean in zip(images, means):
        if mean <= 0:
            raise NotComparableError(f"The image of {image.date:%Y-%m-%d} shows no crop (mean NDVI 0 or below) and cannot be "
                                     "compared with others.", "no_crop", date=image.date)
    result = {}
    for p in set.union(*map(set, days)):
        shares = [100 * d[p] / m for d, m in zip(days, means) if p in d]
        result[p] = round(sum(shares) / len(shares), 3)      # rounded, so that calculation residues do not form levels
    return result


def make_zones(images, boundary, count=3):
    """[NdviZone], clipped to the field boundary. ``boundary`` is in the coordinate system of the images.

    ``images``: one NdviImage or several of the same field. A single image counts with its NDVI, several are combined.
    Only pixels entirely inside the field are rated, because hedges, tracks or neighbouring fields blend in at the edge.
    The edge and pixels without a valid value belong to the nearest zone. If the field has several parts, a part without any
    rated pixel (clouds, or too narrow for a whole pixel) belongs to the nearest zone as a whole; if its pixels touch those of a
    rated part, each pixel follows its nearest zone. ``unrated_ha`` tells the area."""
    if count not in ZONE_COUNTS:
        raise ValueError("Choose 3, 4 or 5 zones.")
    images = [images] if isinstance(images, NdviImage) else list(images)
    if not images:
        raise ValueError("Please give at least one image.")
    if len({i.epsg for i in images}) > 1:
        raise ValueError("The images are in different UTM zones.")
    boundary = make_valid(boundary)
    cells = _cells(boundary)
    several = len(images) > 1
    values = _combine(images, boundary, cells) if several else images[0].pixels
    inside = {p: v for p, v in values.items() if p in cells}
    if not inside:
        raise NdviError("There is no pixel with a valid value on the field.", "no_valid_pixel")
    # No whole pixel with a valid value, e.g. in narrow fields: then all of them count
    values = {p: v for p, v in inside.items() if cells[p] == PIXEL_M * PIXEL_M} or inside
    limits = level_limits(values.values(), count)
    levels = _fill({p: sum(v >= g for g in limits) for p, v in values.items()}, cells)
    levels = _merge_patches(levels, cells)
    levels = _fill_parts(levels, cells)
    unrated = _unrated_parts(boundary, values)
    result = []
    for level in sorted(set(levels.values())):
        members = [p for p, k in levels.items() if k == level]
        # Merge in whole metres, so that shared edges match exactly
        shape = union([square(p) for p in members])
        parts = [p for p in polygons(shape.intersection(boundary)) if p.area >= SLIVER_M2]
        rated = [values[p] for p in members if p in values]
        if parts:
            mean = Decimal(round(sum(rated) / len(rated))) if rated else None
            result.append(NdviZone(len(result) + 1, level, mean if mean is None or several else mean / 1000,
                                   [MultiPolygon([p]) for p in parts],
                                   sum(u.intersection(p).area for u in unrated for p in parts)))
    return result


def _cells(boundary):
    """{(column, row): m² inside the field boundary} of all pixels touching the field"""
    if boundary.is_empty:
        return {}
    x1, y1, x2, y2 = boundary.bounds
    r, c = (a.ravel() for a in np.meshgrid(np.arange(math.floor(y1 / PIXEL_M), math.ceil(y2 / PIXEL_M)),
                                         np.arange(math.floor(x1 / PIXEL_M), math.ceil(x2 / PIXEL_M)), indexing="ij"))
    squares = shapely.box(c * PIXEL_M, r * PIXEL_M, (c + 1) * PIXEL_M, (r + 1) * PIXEL_M)
    shapely.prepare(boundary)
    m2 = np.where(shapely.contains(boundary, squares), float(PIXEL_M * PIXEL_M), 0.0)
    edge = (m2 == 0) & shapely.intersects(boundary, squares)
    m2[edge] = shapely.area(shapely.intersection(squares[edge], boundary))
    return {(a, b): m for a, b, m in zip(c.tolist(), r.tolist(), m2.tolist()) if m > 0}


def _fill(levels, cells):
    """Spreads the levels to cells without a value, step by step from the cells with a value"""
    result, queue = dict(levels), deque(sorted(levels))
    while queue:
        c, r = queue.popleft()
        for dc, dr in NEIGHBOURS:
            p = (c + dc, r + dr)
            if p in cells and p not in result:
                result[p] = result[(c, r)]
                queue.append(p)
    return result


def _fill_parts(levels, cells):
    """Gives every field part that ``_fill`` could not reach the level of the nearest cell, one level for the whole part"""
    missing = {p: None for p in cells if p not in levels}
    if not missing:
        return levels
    result, known = dict(levels), sorted(levels)
    tree = shapely.STRtree(shapely.points(known))
    for part in _patches(missing, NEIGHBOURS):
        (_, nearest), distances = tree.query_nearest(shapely.points(sorted(part)), return_distance=True)
        # Equally near: the first cell, so that the result does not depend on the order
        _, i = min(zip(distances.tolist(), nearest.tolist()))
        result.update(dict.fromkeys(part, levels[known[i]]))
    return result


def _unrated_parts(boundary, values):
    """Parts of the field without the centre of a rated pixel"""
    parts = polygons(boundary)
    if len(parts) < 2:
        return []
    centres = (np.array(list(values)) + 0.5) * PIXEL_M
    return [p for p in parts if not shapely.contains_xy(p, centres).any()]


def _patches(levels, steps=SIDES):
    """[set of connected cells of the same level]"""
    remaining, result = set(levels), []
    for start in sorted(levels):
        if start not in remaining:
            continue
        remaining.remove(start)
        patch, stack = {start}, [start]
        while stack:
            c, r = stack.pop()
            for dc, dr in steps:
                p = (c + dc, r + dr)
                if p in remaining and levels[p] == levels[start]:
                    remaining.remove(p)
                    patch.add(p)
                    stack.append(p)
        result.append(patch)
    return result


def _merge_patches(levels, cells):
    """Assigns patches below 500 m², smallest first, to the zone with the longest shared edge"""
    levels = dict(levels)
    while True:
        by_size = sorted((sum(cells[p] for p in f), min(f), f) for f in _patches(levels))
        for m2, _, patch in by_size:
            if m2 >= MIN_PATCH_M2:
                return levels
            own = levels[min(patch)]
            edges = Counter(levels[n] for c, r in patch for dc, dr in SIDES
                            if (n := (c + dc, r + dr)) in levels and n not in patch)
            if edges:
                new = min(edges, key=lambda k: (-edges[k], abs(k - own), k))
                levels.update(dict.fromkeys(patch, new))
                break
        else:           # only patches without neighbours left, e.g. a very small field
            return levels
