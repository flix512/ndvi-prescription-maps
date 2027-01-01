# Changelog

## 0.4.0

- `make_zones`: in fields made of several parts, a part without any rated pixel (clouds, or too narrow for a whole pixel) now belongs to the nearest zone. Before, it was missing from the result. `NdviZone.unrated_ha` tells the area. Results do not change if every part has rated pixels.

## 0.3.0

First public release:

- NDVI per field from Sentinel-2 (Copernicus Data Space)
- 3, 4 or 5 zones from one or several images
- Read prescription maps from Shapefile and ISOXML
- Write prescription maps as Shapefile, rates per hectare or in % of a base rate
