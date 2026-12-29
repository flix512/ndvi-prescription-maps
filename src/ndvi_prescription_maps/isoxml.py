# SPDX-FileCopyrightText: 2026 Felix Wierling
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Read prescription maps from ISOXML (ISO 11783-10): folder TASKDATA with TASKDATA.XML and grid files.

Each task with a grid becomes a map (with several rates per cell, one map per rate)."""
import struct
from dataclasses import dataclass
from decimal import Decimal, InvalidOperation
from itertools import groupby
from pathlib import PurePosixPath
from xml.etree import ElementTree as ET

from shapely.geometry import MultiPolygon, Polygon, box

from .geometry import UTM32, WGS84, check_epsg, polygons, reproject, union
from .mapfile import MAX_ZONES, MapFile, MapFileError, RawZone
from .messages import DisplayError, Message
from .prescription import Unit

MAX_CELLS = 2_000_000
LEVEL_EDGE = 3                  # a rate level covers at least 3 × 3 equal cells somewhere
NEARBY = 2                      # adjacent levels are searched within this many cells
TOLERANCE = 0.02

U = Unit
UNITS = {"l/ha": U.L, "kg/ha": U.KG, "t/ha": U.T, "m³/ha": U.M3, "m3/ha": U.M3,
         "1/m²": U.SEEDS_M2, "/m²": U.SEEDS_M2, "1/m2": U.SEEDS_M2, "/m2": U.SEEDS_M2, "seeds/m²": U.SEEDS_M2,
         "seeds/m2": U.SEEDS_M2, "körner/m²": U.SEEDS_M2,
         "1/ha": U.SEEDS_HA, "/ha": U.SEEDS_HA, "seeds/ha": U.SEEDS_HA, "körner/ha": U.SEEDS_HA}
# Data dictionary ISO 11783-11, setpoints per area: 0.01 mm³/m² · 1 mg/m² · 0.001 pieces/m²
DDI = {0x0001: (Decimal("0.0001"), U.L), 0x0006: (Decimal("0.01"), U.KG), 0x000B: (Decimal("0.001"), U.SEEDS_M2)}


class TaskError(DisplayError):
    """A task cannot be used; the others are still read."""


@dataclass
class Grid:
    lat: float
    lon: float
    height: float        # cell size in degrees
    width: float
    columns: int
    rows: int


def is_isoxml(files):
    return any(PurePosixPath(name).name.lower() == "taskdata.xml" for name, _ in files)


def _skipped(name, reason):
    return Message(f"“{name}” skipped: {reason}", "task_skipped", name=name, reason=reason)


def read(files, *, epsg=UTM32):
    """([MapFile], [Message] about skipped tasks) from [(file name, bytes)]"""
    check_epsg(epsg)
    xml = [n for n, _ in files if PurePosixPath(n).name.lower() == "taskdata.xml"]
    if not xml:
        raise MapFileError("The file TASKDATA.XML is missing.", "no_taskdata")
    if len(xml) > 1:
        raise MapFileError("The selection contains several TASKDATA folders; please read them one by one.", "several_taskdata")
    folder = PurePosixPath(xml[0]).parent
    data = {PurePosixPath(n).name.lower(): b for n, b in files if PurePosixPath(n).parent == folder}
    root = _xml(data["taskdata.xml"])
    nodes, maps, messages = list(root), [], []
    for reference in root.findall("XFR"):           # parts in files of their own, e.g. TSK00001.XML
        if content := data.get(f"{reference.get('A', '')}.xml".lower()):
            nodes += list(_xml(content))
        else:
            file = f"{reference.get('A')}.XML"
            messages.append(Message(f"The file {file} is missing; its contents were not read.", "file_missing", file=file))
    presentations = {n.get("A"): n for n in nodes if n.tag == "VPN"}
    for task in (n for n in nodes if n.tag == "TSK"):
        name = (task.get("B") or task.get("A") or "Task").strip()
        try:
            maps += _task(task, name, data, presentations, messages, epsg)
        except TaskError as e:
            messages.append(_skipped(name, e.message))
        except (ValueError, TypeError, InvalidOperation, OverflowError):
            messages.append(_skipped(name, Message("the data is incomplete or damaged.", "task_damaged")))
    if not maps:
        raise MapFileError(" ".join(["The ISOXML file contains no readable prescription map.", *messages]), "isoxml_no_map",
                           messages=messages)
    return maps, messages


def _xml(content):
    if b"<!DOCTYPE" in content:
        raise MapFileError("The ISOXML file cannot be read.", "isoxml_unreadable")
    try:
        return ET.fromstring(content)
    except (ET.ParseError, ValueError, LookupError) as e:
        raise MapFileError("The ISOXML file cannot be read.", "isoxml_unreadable") from e


def _task(task, name, data, presentations, messages, epsg):
    grids = task.findall("GRD")
    if not grids:
        raise TaskError("it contains no grid with rates.", "no_grid")
    if len(grids) > 1:
        raise TaskError("several grids in one task.", "several_grids")
    g = grids[0]
    grid = Grid(float(g.get("A")), float(g.get("B")), float(g.get("C")), float(g.get("D")), int(g.get("E")), int(g.get("F")))
    if not (-90 <= grid.lat <= 90 and -180 <= grid.lon <= 180 and 0 < grid.height < 1 and 0 < grid.width < 1
            and grid.columns > 0 and grid.rows > 0):
        raise TaskError("the position or size of the grid is invalid.", "grid_invalid")
    count = grid.columns * grid.rows
    if count > MAX_CELLS:
        raise TaskError("the grid is too large.", "grid_too_large")
    content = data.get(f"{g.get('G', '')}.bin".lower())
    if content is None:
        raise TaskError(f"the file {g.get('G')}.bin is missing.", "grid_file_missing", file=f"{g.get('G')}.bin")
    rates = {z.get("A"): z.findall("PDV") for z in task.findall("TZN")}

    if g.get("I") == "2":           # each cell holds the rates themselves
        pdv = rates.get(g.get("J")) or []
        if not pdv:
            raise TaskError("information about the rate is missing.", "rate_missing")
        if len(content) != count * len(pdv) * 4:
            raise TaskError("the grid file has the wrong size.", "grid_file_size")
        numbers = struct.unpack(f"<{count * len(pdv)}i", content)
        layers = [(p, list(numbers[i::len(pdv)])) for i, p in enumerate(pdv)]
    elif g.get("I") == "1":         # each cell holds the number of a zone whose rates are in the task
        if len(content) != count:
            raise TaskError("the grid file has the wrong size.", "grid_file_size")
        zones = {int(number): pdv for number, pdv in rates.items()}
        used = sorted(set(content) - ({0} if not zones.get(0) else set()))      # 0 without a rate: outside the map
        if not used or not all(zones.get(n) for n in used):
            raise TaskError("information about the rate is missing.", "rate_missing")
        if len({tuple((p.get("A"), p.get("E")) for p in zones[n]) for n in used}) > 1:
            raise TaskError("the zones have different kinds of rates.", "mixed_rates")
        layers = []
        for i, p in enumerate(zones[used[0]]):
            values = {n: int(zones[n][i].get("B")) for n in used}
            layers.append((p, [values.get(n, 0) for n in content]))
    else:
        raise TaskError("unknown type of grid.", "grid_type")

    maps = []
    for number, (p, values) in enumerate(layers, 1):
        try:
            maps.append(_map(name if len(layers) == 1 else f"{name} ({number})", grid, values, p, presentations, epsg))
        except TaskError as e:
            if len(layers) == 1:
                raise
            messages.append(_skipped(f"{name} ({number})", e.message))
    return maps


def _conversion(p, presentations):
    """(offset, factor, unit), preferably as stated in the file (VPN), otherwise from the data dictionary"""
    vpn = presentations.get(p.get("E"))
    unit = UNITS.get((vpn.get("E") or "").strip().lower()) if vpn is not None else None
    if unit:
        return Decimal(vpn.get("B") or 0), Decimal(vpn.get("C")), unit
    if known := DDI.get(int(p.get("A"), 16)):
        return Decimal(0), *known
    raise TaskError("the unit of the rate is unknown.", "unit_unknown")


def _map(name, grid, values, p, presentations, epsg):
    offset, factor, unit = _conversion(p, presentations)
    used = sum(1 for v in values if v)
    if not used:
        raise TaskError("all rates are 0.", "all_zero")
    values, changed = smooth(values, grid.columns)
    column = f"Rate ({unit})"
    zones = [RawZone(a, {column: float((v + offset) * factor)}) for v, a in _areas(grid, values, epsg)]
    note = ""
    if changed:
        percent = changed / used * 100
        note = Message(f"Intermediate values at the borders of the rate levels ({percent:.1f} % of the area) were assigned to the "
                       "adjacent level.", "smoothed", percent=percent)
    return MapFile(name=name, columns=[column], zones=zones, unit=unit, note=note, epsg=epsg)


def smooth(values, columns):
    """Assigns averaged intermediate values at level borders to the most similar level nearby; (values, number changed).

    A level is a value that covers at least 3 × 3 cells somewhere. Only values between two nearby levels are assigned, or at
    most 2 % away from a level, or lower ones in a seam one cell wide at the edge of the map. Everything else, e.g. a small
    island with its own rate, stays unchanged. 0 means: outside the map."""
    k, rows = LEVEL_EDGE, len(values) // columns
    levels = set()
    for y in range(rows - k + 1):
        for i in range(y * columns, (y + 1) * columns - k + 1):
            v = values[i]
            if v and v not in levels and all(values[j:j + k] == [v] * k for j in range(i, i + k * columns, columns)):
                levels.add(v)
    result, changed = list(values), 0
    for i, v in enumerate(values):
        if not v or v in levels:
            continue
        x, y = i % columns, i // columns
        surroundings = {values[b * columns + a] for b in range(max(y - NEARBY, 0), min(y + NEARBY + 1, rows))
                        for a in range(max(x - NEARBY, 0), min(x + NEARBY + 1, columns))}
        near = surroundings & levels
        if not near:
            continue
        nearest = min(near, key=lambda s: (abs(s - v), s))
        at_edge = 0 in surroundings or min(x, y, columns - 1 - x, rows - 1 - y) < NEARBY
        if (min(near) < v < max(near) or abs(nearest - v) <= abs(nearest) * TOLERANCE
                or at_edge and 0 < v < min(near) and _seam(values, columns, i)):
            result[i] = nearest
            changed += 1
    return result, changed


def _seam(values, columns, i):
    """Only one cell wide, so not part of 2 × 2 cells with the same rate; an intended edge strip is wider"""
    x = i % columns
    return not any(0 <= x + dx < columns and 0 <= i + dy < len(values)
                   and values[i] == values[i + dx] == values[i + dy] == values[i + dx + dy]
                   for dx in (-1, 1) for dy in (-columns, columns))


def _areas(grid, values, epsg):
    """[(value, MultiPolygon in UTM)]: connected cells with the same rate; the grid starts in the south-west"""
    strips = {}
    for y in range(grid.rows):
        x = 0
        for v, group in groupby(values[y * grid.columns:(y + 1) * grid.columns]):
            width = len(list(group))
            if v:
                strips.setdefault(v, []).append(box(x, y, x + width, y + 1))
            x += width
    result = []
    for v, parts in sorted(strips.items()):
        # Merge in whole cells, so that shared edges match exactly
        for p in polygons(union(parts)):
            shell, *holes = [[(grid.lon + x * grid.width, grid.lat + y * grid.height) for x, y in ring.coords]
                             for ring in (p.exterior, *p.interiors)]
            result.append((v, MultiPolygon([reproject(Polygon(shell, holes), WGS84, epsg)])))
        if len(result) > MAX_ZONES:
            raise TaskError(f"more than {MAX_ZONES} zones.", "too_many_zones", maximum=MAX_ZONES)
    return result
