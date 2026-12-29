# SPDX-FileCopyrightText: 2026 Felix Wierling
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Prescription maps: zones with a rate per hectare"""
from dataclasses import dataclass, field
from decimal import Decimal, InvalidOperation
from enum import StrEnum

import shapely
from shapely.geometry import MultiPolygon, mapping

from .geometry import UTM32, WGS84, check_epsg, make_valid, polygons, reproject
from .messages import DisplayError

SLIVER_M2 = 1          # smaller remainders of clipping are dropped
ZERO = Decimal(0)


class Unit(StrEnum):
    KG = "kg/ha"
    T = "t/ha"
    L = "l/ha"
    M3 = "m³/ha"
    SEEDS_M2 = "seeds/m²"
    SEEDS_HA = "seeds/ha"
    PERCENT = "%"            # of a base rate per hectare


PERCENT_COLUMN = "PERCENT"
PERCENT_COLUMNS = (PERCENT_COLUMN, "PROZENT")       # recognised when reading; German software writes the latter


class NothingOnFieldError(DisplayError):
    """No zone is left after clipping."""


def to_rate(value):
    """Number as a rate with two decimals; None if it is missing, negative or too large"""
    if value is None:
        return None
    try:
        number = Decimal(str(value))
    except InvalidOperation:
        return None
    if not number.is_finite() or not 0 <= number < 10**8:
        return None
    return number.quantize(Decimal("0.01"))


@dataclass
class Zone:
    area: MultiPolygon       # in the UTM zone of the map
    rate: Decimal            # per hectare, for the unit % the percentage

    def __post_init__(self):
        rate = to_rate(self.rate)
        if rate is None:
            raise ValueError(f"Invalid rate: {self.rate}")
        self.rate = rate

    @property
    def ha(self):
        return Decimal(str(self.area.area)) / 10000


@dataclass
class RateLevel:
    """All zones with the same rate"""

    rate: Decimal
    per_ha: Decimal          # same as ``rate``, for % calculated from the base rate
    zones: int
    ha: Decimal
    amount: Decimal          # product needed, unit as in ``PrescriptionMap.amount``


@dataclass
class PrescriptionMap:
    """For the unit %, ``base_rate`` (= 100 %) and ``base_unit`` are required; otherwise both stay empty."""

    name: str
    unit: Unit
    zones: list = field(default_factory=list)
    field_name: str = ""     # only used for the file name
    epsg: int = UTM32
    base_rate: Decimal | None = None
    base_unit: Unit | str = ""

    def __post_init__(self):
        self.unit = Unit(self.unit)
        check_epsg(self.epsg)
        if self.in_percent:
            self.base_rate = _base_rate(self.base_rate)
            self.base_unit = Unit(self.base_unit) if self.base_unit else ""
            if self.base_unit in ("", Unit.PERCENT):
                raise ValueError("Rates in % need the unit of the base rate, e.g. kg/ha.")
        elif self.base_rate is not None or self.base_unit:
            raise ValueError("A base rate is only allowed for the unit %.")

    @property
    def in_percent(self):
        return self.unit == Unit.PERCENT

    def per_ha(self, rate):
        """Rate per hectare for the rate of a zone, for % calculated from the base rate (in ``base_unit``)"""
        return rate * self.base_rate / 100 if self.in_percent else rate

    @property
    def ha(self):
        return sum((z.ha for z in self.zones), ZERO)

    @property
    def mean_rate(self):
        """Mean rate of the zones, for % the mean percentage; None without an area"""
        return sum((z.rate * z.ha for z in self.zones), ZERO) / self.ha if self.ha else None

    @property
    def amount(self):
        """(amount, unit) of product for the whole map"""
        return self._amount(sum((z.rate * z.ha for z in self.zones), ZERO))

    def _amount(self, total):
        return amount(total, self.unit, self.base_rate, self.base_unit)

    def levels(self):
        """[RateLevel] for each rate, lowest first"""
        result = []
        for rate in sorted({z.rate for z in self.zones}):
            zones = [z for z in self.zones if z.rate == rate]
            ha = sum((z.ha for z in zones), ZERO)
            result.append(RateLevel(rate, self.per_ha(rate), len(zones), ha, self._amount(rate * ha)[0]))
        return result

    def geojson(self):
        """Zones in WGS84 with the property ``rate``, for % the percentage"""
        return {"type": "FeatureCollection", "features": [
            {"type": "Feature", "id": i, "properties": {"rate": float(z.rate)},
             "geometry": mapping(reproject(z.area, self.epsg, WGS84))} for i, z in enumerate(self.zones, 1)]}


def _base_rate(value):
    """Base rate above 0 with at most three decimals"""
    try:
        number = Decimal(str(value))
    except InvalidOperation:
        number = ZERO
    if not number.is_finite() or not 0 < number < 10**8:
        raise ValueError("Rates in % need a base rate above 0.")
    if number != number.quantize(Decimal("0.001")):
        raise ValueError("The base rate can have at most three decimals.")
    return number


def amount(total, unit, base_rate=None, base_unit=""):
    """(amount, unit) from rate per hectare × ha; seeds in millions, seeds/m² × 10,000 m²/ha.

    For % via the base rate; without it the unit stays empty."""
    if unit == Unit.PERCENT:
        if not base_rate or not base_unit:
            return ZERO, ""
        total, unit = total * base_rate / 100, base_unit
    divisor = {Unit.SEEDS_M2: 100, Unit.SEEDS_HA: 1_000_000}.get(unit)
    return (total / divisor, "million seeds") if divisor else (total, unit.removesuffix("/ha"))


def clip(boundary, areas):
    """For each area the part inside the field boundary; None if there is nothing"""
    boundary = make_valid(boundary)
    shapely.prepare(boundary)
    result = []
    for a in areas:
        if boundary.contains(a):
            result.append(a)
            continue
        parts = [p for p in polygons(a.intersection(boundary)) if p.area >= SLIVER_M2] if boundary.intersects(a) else []
        result.append(MultiPolygon(parts) if parts else None)
    return result


def share_inside(boundary, areas):
    """Share of the area inside the field boundary (0 to 1), e.g. to find the matching field"""
    boundary = make_valid(boundary)
    shapely.prepare(boundary)
    total = sum(a.area for a in areas)
    return sum(a.intersection(boundary).area for a in areas if boundary.intersects(a)) / total if total else 0


def from_file(source, column, *, unit=None, base_rate=None, base_unit="", boundary=None, name=None, field_name=""):
    """(PrescriptionMap, number of skipped zones without a valid rate or area) from a ``MapFile``.

    ``unit`` is required if the file does not state one. For %, ``base_rate`` and ``base_unit`` are needed as well.
    With ``boundary`` the map is clipped to the field."""
    if column not in source.columns:
        raise ValueError(f"The file has no column “{column}”.")
    if not (unit or source.unit):
        raise ValueError("The file does not state a unit; please give one.")
    if column.upper() in PERCENT_COLUMNS and (unit or source.unit) != Unit.PERCENT:
        raise ValueError(f"The column {column} holds percentages; only the unit % fits.")
    zones = [(z.area, rate) for z in source.zones if (rate := to_rate(z.values.get(column))) is not None]
    areas = [a for a, _ in zones]
    if boundary is not None:
        areas = clip(boundary, areas)
        if not any(a is not None for a in areas):
            raise NothingOnFieldError("No part of the map lies on this field.", "nothing_on_field")
    result = PrescriptionMap(name or source.name, unit or source.unit,
                             [Zone(a, rate) for a, (_, rate) in zip(areas, zones) if a is not None], field_name, source.epsg,
                             base_rate, base_unit)
    return result, source.skipped + len(source.zones) - len(zones)


def from_ndvi_zones(zones, rates, *, name, unit, base_rate=None, base_unit="", field_name="", epsg=UTM32):
    """Map with one rate per NDVI zone; each connected part becomes a zone of its own"""
    parts = [Zone(a, rate) for zone, rate in zip(zones, rates, strict=True) for a in zone.areas]
    return PrescriptionMap(name, unit, parts, field_name, epsg, base_rate, base_unit)
