# ndvi-prescription-maps

**English:** Python package for arable farming: NDVI from Sentinel-2 images, turned into zones and prescription maps for your terminal. It runs without a database or user interface and can be built into your own software.

**Deutsch:** Python-Paket für den Ackerbau: NDVI aus Sentinel-2-Aufnahmen, daraus Zonen und Applikationskarten für das Terminal. Es läuft ohne Datenbank und Oberfläche und lässt sich in eigene Programme einbauen.

![Field with three zones and the rates 240, 200 and 160 kg/ha](docs/zones.svg)

- **NDVI per field** from Sentinel-2 (Copernicus Data Space), clouds and shadows are left out
- **3, 4 or 5 zones** from one or several images, clipped to the field boundary; patches below 500 m² merge into the neighbouring zone
- **Read prescription maps:** Shapefile and ISOXML (folder TASKDATA), as single files or ZIP
- **Write prescription maps:** Shapefile as a ZIP for the USB stick
- **Area and product amount** per map and rate level, rates also in % of a base rate

This is a building block for people who write software, not a ready-made program. It was created on an arable farm for its own farm management software.

**Privacy:** Copernicus only receives tiles of a fixed 10 × 10 km grid, the period and your credentials. Field boundaries and field names are not sent; NDVI and clipping are calculated on your computer.

## Disclaimer

The software comes without any warranty. **Check position, unit and rates of every map before you apply it**, also on the display of the terminal. The package does not suggest rates and does not check legal limits (e.g. fertiliser or crop protection rules).

## Installation

Python 3.11 or later and Git:

```
pip install git+https://github.com/felixfarms/ndvi-prescription-maps
```

In your own software, better pin a version, e.g. with `@v0.3.0` at the end of the address. Very slim Linux systems sometimes lack `libexpat`; on Debian and Ubuntu `apt install libexpat1` helps.

## Try it without an account

[`examples/test_maps.py`](examples/test_maps.py) creates two test maps with a made-up field, in kg/ha and in %. You can also use them to check whether your terminal reads the files:

```
git clone https://github.com/felixfarms/ndvi-prescription-maps
cd ndvi-prescription-maps
pip install .
python examples/test_maps.py
```

## Access to Copernicus

1. Create a free account: <https://dataspace.copernicus.eu>
2. Open the settings: <https://shapps.dataspace.copernicus.eu/dashboard/#/account/settings>
3. Create a client under "OAuth clients" and copy the client ID and client secret.

The terms and quotas of your account apply. Never write credentials into the source code or upload them; set them as environment variables, for example.

## Example: from satellite image to map

```python
import datetime
import os
from pathlib import Path

from shapely.geometry import Polygon

import ndvi_prescription_maps as npm

# Field boundary in ETRS89 / UTM 32 (EPSG:25832), here a made-up rectangle
boundary = Polygon([(391000, 5745000), (391300, 5745000), (391300, 5745200), (391000, 5745200)])

session = npm.Session(os.environ["COPERNICUS_CLIENT_ID"], os.environ["COPERNICUS_CLIENT_SECRET"])
dates = npm.find_dates(session, [boundary], datetime.date(2026, 5, 1), datetime.date(2026, 5, 31))

for date in dates[:5]:                               # latest first
    image = npm.fetch_images(session, {"Meadow": boundary}, date)["Meadow"]
    if image.usable:                                 # at least 50 % valid pixels
        break
else:
    raise SystemExit("No usable image found.")

zones = npm.make_zones(image, boundary, 3)           # zone 1 = weakest crop
for zone in zones:
    print(zone.number, zone.mean, round(zone.ha, 2), "ha")

rates = {1: 200, 2: 180, 3: 150}                     # up to you; a uniform crop gives fewer zones
prescription = npm.from_ndvi_zones(zones, [rates[z.number] for z in zones], name="N 2nd dose", unit="kg/ha", field_name="Meadow")
print(prescription.amount)
Path("map.zip").write_bytes(npm.write_shapefile(prescription))
```

If a field has several parts, pass them as one MultiPolygon. A part without any rated pixel (clouds, or too narrow for a whole pixel) belongs to the nearest zone (as a whole, unless its pixels touch those of a rated part); `zone.unrated_ha` tells its area, so that you can check the rate there.

## Example: several images, rates in %

```python
images = [i for date in dates[:3] if (i := npm.fetch_images(session, {"Meadow": boundary}, date)["Meadow"]).usable]
zones = npm.make_zones(images, boundary, 3)          # with several images, zone.mean is % of the field mean

percent = {1: 120, 2: 100, 3: 80}
prescription = npm.from_ndvi_zones(zones, [percent[z.number] for z in zones], name="N 3rd dose", unit="%",
                                   base_rate=200, base_unit="kg/ha", field_name="Meadow")
for level in prescription.levels():
    print(level.rate, "% =", level.per_ha, "kg/ha,", round(level.amount), "kg")
```

Each image is related to its own field mean, then the average counts for each pixel. If less than 50 % of the pixels are valid on all days, or if a day shows no crop, the package raises `NotComparableError`.

## Example: read an existing map

```python
maps, messages = npm.read_maps(npm.load_files("map.zip"))
print(maps[0].columns, maps[0].unit)                 # a Shapefile does not state a unit

prescription, skipped = npm.from_file(maps[0], "RATE", unit="kg/ha", boundary=boundary)
```

Units: `kg/ha`, `t/ha`, `l/ha`, `m³/ha`, `seeds/m²`, `seeds/ha` and `%`, the latter with `base_rate` and `base_unit`.

## The map on the terminal

Copy the ZIP file to the USB stick as it is, do not unpack it. On the terminal, select the column `RATE` and the unit per hectare. For rates in %, `RATE` holds the calculated rate per hectare and there is an additional column `PERCENT`.

You can choose other column names, e.g. German ones: `npm.write_shapefile(prescription, rate_column="MENGE", percent_column="PROZENT")`.

## Coordinates

Field boundaries are given in ETRS89 / UTM. The default is zone 32 (`epsg=25832`). Farms further east use zone 33 (`epsg=25833`), those in the far west zone 31 (`epsg=25831`). Then pass the value in every call that accepts `epsg`. Other coordinate systems are not supported, so the package currently fits Central Europe.

## Translating messages

Errors that are meant for users inherit from `DisplayError`. Their text is English; `error.code` and `error.details` stay the same across languages, so your software can show its own text. The messages returned by `read_maps` have `code` and `details` as well.

## Limits

- Tested on a CCI 1200 with rates in kg/ha and in % (with the column names `MENGE` and `PROZENT`). The CCI 800 and other terminals are not tested; feedback is welcome.
- ISOXML is only read, not written.
- ISOXML tasks with one grid (type 1 and 2) are supported.

## Tests

```
pip install ".[test]"
pytest
```

The tests simulate Copernicus and need neither network access nor credentials.

## Contributing

Bugs and suggestions are welcome as issues, changes as pull requests with a test. Issues in German are fine, too. Contributions are under the same licence. Please attach **no real farm data**, not even field boundaries; rectangles with made-up coordinates are usually enough.

## Licence

Copyright © 2026 Felix Wierling. `AGPL-3.0-or-later`, see [LICENSE](LICENSE). Use and sale are allowed; anyone who passes the package on, or offers a modified version over a network, must make the source code available to the users.

Sentinel images: when publishing them, state "Contains modified Copernicus Sentinel data [year]".
