# SPDX-FileCopyrightText: 2026 Felix Wierling
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Test maps for the terminal, without a Copernicus account and without network access.

Field and NDVI are made up: only for importing and viewing, not for application.
Usage: python examples/test_maps.py"""
import datetime
import math
from pathlib import Path

from shapely.geometry import Polygon

import ndvi_prescription_maps as npm
from ndvi_prescription_maps.ndvi import pixels_in_field

X, Y = 390000, 5745000      # ETRS89 / UTM 32
OUTLINE = [(0, 0), (260, -15), (330, 120), (300, 290), (120, 320), (-20, 210)]
HOLE = [(150, 150), (180, 150), (180, 180), (150, 180)]


def main():
    boundary = Polygon([(X + x, Y + y) for x, y in OUTLINE], [[(X + x, Y + y) for x, y in HOLE]])
    pixels = {(c, r): round(550 + 220 * math.sin((c * 10 - X) / 110) * math.cos((r * 10 - Y) / 130))
              for c, r in pixels_in_field(boundary)}
    image = npm.NdviImage(datetime.date(2026, 5, 1), pixels, len(pixels))
    zones = npm.make_zones(image, boundary, 3)
    maps = {
        "test_map_kg.zip": npm.from_ndvi_zones(zones, [240, 200, 160], name="Test kg", unit="kg/ha", field_name="Test field"),
        "test_map_percent.zip": npm.from_ndvi_zones(zones, [120, 100, 80], name="Test percent", unit="%", base_rate=200,
                                                    base_unit="kg/ha", field_name="Test field")}
    for file, prescription in maps.items():
        Path(file).write_bytes(npm.write_shapefile(prescription))
        print(file)
        for level in prescription.levels():
            print(f"  {level.rate:.0f} {prescription.unit} = {level.per_ha:.0f} kg/ha on {level.ha:.2f} ha")


if __name__ == "__main__":
    main()
