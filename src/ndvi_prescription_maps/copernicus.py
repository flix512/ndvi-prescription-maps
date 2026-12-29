# SPDX-FileCopyrightText: 2026 Felix Wierling
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Fetch Sentinel-2 images from the Copernicus Data Space (Sentinel Hub).

Only tiles of a fixed 10 km grid are requested, never field boundaries, names or other farm data.
"""
import http.client
import json
import urllib.error
import urllib.parse
import urllib.request
from dataclasses import dataclass

from rasterio.errors import RasterioError
from rasterio.io import MemoryFile
from shapely.geometry import box

from .geometry import UTM32, WGS84, check_epsg, reproject
from .messages import DisplayError

LOGIN_URL = "https://identity.dataspace.copernicus.eu/auth/realms/CDSE/protocol/openid-connect/token"
SEARCH_URL = "https://sh.dataspace.copernicus.eu/catalog/v1/search"
IMAGE_URL = "https://sh.dataspace.copernicus.eu/process/v1"
COLLECTION = "sentinel-2-l2a"
USER_AGENT = "ndvi-prescription-maps"       # says nothing about the farm or the person
TIMEOUT_S = 60

PIXEL_M = 10
TILE_PX = 1000
TILE_M = PIXEL_M * TILE_PX

EVALSCRIPT = """//VERSION=3
function setup() {
  return {
    input: [{bands: ["B04", "B08", "SCL", "dataMask"], units: "DN"}],
    output: {bands: 4, sampleType: "UINT16"}
  };
}
function evaluatePixel(s) { return [s.B04, s.B08, s.SCL, s.dataMask]; }
"""


class CopernicusError(DisplayError):
    """The text never contains credentials."""


def _unexpected(step):
    return CopernicusError(f"Unexpected response from Copernicus ({step}).", "unexpected_response", step=step)


def _send(url, data, headers, step):
    request = urllib.request.Request(url, data=data, headers={"User-Agent": USER_AGENT, **headers})
    try:
        with urllib.request.urlopen(request, timeout=TIMEOUT_S) as response:
            return response.read()
    except urllib.error.HTTPError as e:
        if e.code in (401, 403) or (step == "login" and e.code == 400):
            raise CopernicusError("Copernicus rejects the credentials. Please check client ID and client secret.",
                                  "credentials_rejected") from e
        if e.code == 429:
            raise CopernicusError("The Copernicus quota is used up at the moment. Please try again later.", "quota_exceeded") from e
        raise CopernicusError(f"Copernicus reports an error ({step}, code {e.code}).", "http_error", step=step, status=e.code) from e
    except (OSError, http.client.HTTPException) as e:
        raise CopernicusError("Copernicus cannot be reached.", "unreachable") from e


def _json(raw, step):
    try:
        return json.loads(raw)
    except ValueError as e:
        raise _unexpected(step) from e


@dataclass(frozen=True, order=True)
class Tile:
    """Tile of the fixed grid; column and row count from the origin of the UTM zone."""

    column: int
    row: int
    epsg: int = UTM32

    def __post_init__(self):
        check_epsg(self.epsg)

    @property
    def bbox(self):
        return (self.column * TILE_M, self.row * TILE_M, (self.column + 1) * TILE_M, (self.row + 1) * TILE_M)

    @property
    def crs(self):
        """UTM on WGS84 as used by Sentinel; differs from the ETRS89 of the boundaries by less than a metre, a pixel is 10 m"""
        return f"http://www.opengis.net/def/crs/EPSG/0/{self.epsg - 25800 + 32600}"


class Session:
    """One login. Credentials: https://dataspace.copernicus.eu (free account, OAuth client)"""

    def __init__(self, client_id, client_secret):
        data = urllib.parse.urlencode({
            "grant_type": "client_credentials", "client_id": client_id, "client_secret": client_secret}).encode()
        response = _json(_send(LOGIN_URL, data, {"Content-Type": "application/x-www-form-urlencoded"}, "login"), "login")
        if not isinstance(response, dict) or not response.get("access_token"):
            raise _unexpected("login")
        self._headers = {"Authorization": f"Bearer {response['access_token']}", "Content-Type": "application/json"}

    def dates(self, tile, start, end, max_clouds):
        """Dates (ISO format) in the period whose scene has at most this percentage of clouds"""
        area = reproject(box(*tile.bbox), tile.epsg, WGS84)
        request = {"collections": [COLLECTION], "bbox": list(area.bounds), "limit": 100,
                   "datetime": f"{start.isoformat()}T00:00:00Z/{end.isoformat()}T23:59:59Z",
                   "filter": f"eo:cloud_cover <= {max_clouds}"}
        found = set()
        for _ in range(20):
            response = _json(_send(SEARCH_URL, json.dumps(request).encode(), self._headers, "search"), "search")
            try:
                found |= {f["properties"]["datetime"][:10] for f in response["features"]}
            except (KeyError, TypeError) as e:
                raise _unexpected("search") from e
            following = (response.get("context") or {}).get("next")
            if not following:
                break
            request["next"] = following
        return found

    def bands(self, tile, date):
        """Array (4, 1000, 1000): red, near infrared, class, data present; rows from the north, columns from the west"""
        request = {
            "input": {
                "bounds": {"bbox": list(tile.bbox), "properties": {"crs": tile.crs}},
                "data": [{"type": COLLECTION, "dataFilter": {
                    "timeRange": {"from": f"{date}T00:00:00Z", "to": f"{date}T23:59:59Z"}, "mosaickingOrder": "leastCC"},
                    # Remove the offset of newer processing baselines, otherwise the NDVI would be shifted
                    "processing": {"harmonizeValues": True}}]},
            "output": {"width": TILE_PX, "height": TILE_PX,
                       "responses": [{"identifier": "default", "format": {"type": "image/tiff"}}]},
            "evalscript": EVALSCRIPT}
        raw = _send(IMAGE_URL, json.dumps(request).encode(), {**self._headers, "Accept": "image/tiff"}, "image")
        try:
            with MemoryFile(raw) as file, file.open(driver="GTiff") as raster:
                bands = raster.read()
        except (RasterioError, ValueError) as e:
            raise _unexpected("image") from e
        if bands.shape != (4, TILE_PX, TILE_PX):
            raise _unexpected("image")
        return bands
