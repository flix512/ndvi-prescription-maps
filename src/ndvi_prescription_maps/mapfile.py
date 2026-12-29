# SPDX-FileCopyrightText: 2026 Felix Wierling
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Maps read from a file, not yet confirmed by a person"""
from dataclasses import dataclass

from shapely.geometry import MultiPolygon

from .geometry import UTM32
from .messages import DisplayError

MAX_ZONES = 20000


class MapFileError(DisplayError):
    """The file cannot be used."""


@dataclass
class RawZone:
    area: MultiPolygon
    values: dict             # {column: number or None}


@dataclass
class MapFile:
    """One map from a file. A person has to confirm which column holds the rate and which unit applies."""

    name: str
    columns: list
    zones: list              # [RawZone]
    skipped: int = 0         # zones without an area
    unit: str = ""           # if the file states it
    note: str = ""
    epsg: int = UTM32
