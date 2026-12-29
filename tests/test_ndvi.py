# SPDX-FileCopyrightText: 2026 Felix Wierling
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Copernicus is simulated, no network access"""
import copy
import datetime
import io
import json
import pickle
import urllib.error
import urllib.parse
from decimal import Decimal

import numpy as np
import pytest
from rasterio.io import MemoryFile
from rasterio.transform import from_origin
from shapely.geometry import box

from ndvi_prescription_maps import CopernicusError, NdviImage, Session, copernicus, fetch_images, find_dates, ndvi

START, END, DAY = datetime.date(2026, 5, 1), datetime.date(2026, 5, 31), datetime.date(2026, 5, 10)
FIELD = box(391000, 5745000, 391100, 5745050)


def tiff(tile, red=1000, nir=3000, scene_class=4, present=1, change=None):
    n = copernicus.TILE_PX
    bands = np.stack([np.full((n, n), v, dtype="uint16") for v in (red, nir, scene_class, present)])
    if change:
        change(bands)
    x1, _, _, y2 = tile.bbox
    with MemoryFile() as file:
        with file.open(driver="GTiff", width=n, height=n, count=4, dtype="uint16", crs="EPSG:32632",
                       transform=from_origin(x1, y2, 10, 10)) as raster:
            raster.write(bands)
        return file.read()


class Service:
    """Simulated Copernicus; remembers all requests"""

    def __init__(self):
        self.requests, self.dates, self.image = [], ["2026-05-10"], lambda tile, day: tiff(tile)

    def __call__(self, request, timeout):
        self.requests.append(request)
        if request.full_url == copernicus.LOGIN_URL:
            return io.BytesIO(b'{"access_token": "mark"}')
        body = json.loads(request.data)
        assert request.headers["Authorization"] == "Bearer mark"
        if request.full_url == copernicus.SEARCH_URL:
            first = body.get("next", 0)
            response = {"features": [{"properties": {"datetime": f"{d}T10:36:21Z"}} for d in self.dates[first:first + 2]], "context": {}}
            if first + 2 < len(self.dates):
                response["context"]["next"] = first + 2
            return io.BytesIO(json.dumps(response).encode())
        bbox = body["input"]["bounds"]["bbox"]
        tile = copernicus.Tile(bbox[0] // 10000, bbox[1] // 10000)
        return io.BytesIO(self.image(tile, body["input"]["data"][0]["dataFilter"]["timeRange"]["from"][:10]))


@pytest.fixture
def service(monkeypatch):
    s = Service()
    monkeypatch.setattr(copernicus.urllib.request, "urlopen", s)
    return s


@pytest.fixture
def session(service):
    return Session("client", "hidden")


@pytest.mark.parametrize("values, expected", [
    ((1000, 3000, 4, 1), 500), ((1000, 3000, 5, 1), 500), ((3000, 1000, 4, 1), -500),
    ((1000, 3000, 9, 1), None), ((1000, 3000, 3, 1), None), ((1000, 3000, 11, 1), None),      # cloud, shadow, snow
    ((1000, 3000, 4, 0), None), ((0, 0, 4, 1), None)])
def test_formula(values, expected):
    assert ndvi.ndvi(*values) == expected


def test_image_per_field(session):
    result = fetch_images(session, {"Meadow": FIELD, "tiny": box(391001, 5745001, 391002, 5745002)}, DAY)
    image = result["Meadow"]
    assert (image.date, image.mean, image.valid_percent, len(image.pixels), image.usable) == (DAY, Decimal("0.5"), 100, 50, True)
    assert "tiny" not in result


def test_negative_ndvi_does_not_overflow(service, session):
    service.image = lambda tile, day: tiff(tile, red=3000, nir=1000)
    assert fetch_images(session, {1: FIELD}, DAY)[1].mean == Decimal("-0.5")


def test_position_of_the_pixels(service, session):
    """The pixel in the north-west corner of the field ends up there and is not mirrored"""
    def corner(bands):
        bands[1, 1000 - 505, 100] = 9000        # easting 391000–391010, northing 5745040–5745050
    service.image = lambda tile, day: tiff(tile, change=corner)
    assert {p: v for p, v in fetch_images(session, {1: FIELD}, DAY)[1].pixels.items() if v != 500} == {(39100, 574504): 800}


def test_field_across_two_tiles(service, session):
    service.image = lambda tile, day: tiff(tile, nir=3000 if tile.column == 39 else 1000)
    image = fetch_images(session, {1: box(399950, 5745000, 400050, 5745050)}, DAY)[1]
    assert len(image.pixels) == 50 and (image.minimum, image.maximum) == (0, Decimal("0.5"))


def test_clouds(service, session):
    service.image = lambda tile, day: tiff(tile, scene_class=9)
    image = fetch_images(session, {1: FIELD}, DAY)[1]
    assert not image.usable and image.mean is None and image.valid_percent == 0

    def cloud(bands):
        bands[2, 495:500, 100:104] = 8
    service.image = lambda tile, day: tiff(tile, change=cloud)
    image = fetch_images(session, {1: FIELD}, DAY)[1]
    assert image.usable and image.valid_percent == 60 and len(image.pixels) == 30


def test_search_in_pages_latest_first(service, session):
    service.dates = [f"2026-05-{d:02}" for d in (1, 6, 11, 16, 21)]
    assert [d.day for d in find_dates(session, [FIELD], START, END)] == [21, 16, 11, 6, 1]


def test_no_field_boundaries_in_requests(service, session):
    """Only tiles of the fixed grid"""
    find_dates(session, [FIELD], START, END)
    fetch_images(session, {"Meadow": FIELD}, DAY)
    assert len(service.requests) == 3
    for r in service.requests:
        text = urllib.parse.unquote(r.data.decode())
        assert "Meadow" not in text and "39100" not in text and "39110" not in text and "Polygon" not in text
        assert urllib.parse.urlparse(r.full_url).hostname.endswith(".dataspace.copernicus.eu")
    assert json.loads(service.requests[-1].data)["input"]["bounds"]["bbox"] == [390000, 5740000, 400000, 5750000]


def test_utm_zone_33(service, session):
    fetch_images(session, {1: FIELD}, DAY, epsg=25833)
    assert json.loads(service.requests[-1].data)["input"]["bounds"]["properties"]["crs"].endswith("/32633")
    with pytest.raises(ValueError):
        fetch_images(session, {1: FIELD}, DAY, epsg=4326)


@pytest.mark.parametrize("error, code, text", [
    (urllib.error.HTTPError("u", 401, "", {}, None), "credentials_rejected", "credentials"),
    (urllib.error.HTTPError("u", 429, "", {}, None), "quota_exceeded", "quota"),
    (urllib.error.HTTPError("u", 500, "", {}, None), "http_error", "code 500"), (TimeoutError(), "unreachable", "cannot be reached")])
def test_errors(monkeypatch, error, code, text):
    def fails(request, timeout):
        raise error
    monkeypatch.setattr(copernicus.urllib.request, "urlopen", fails)
    with pytest.raises(CopernicusError, match=text) as e:
        Session("client", "hidden")
    assert "hidden" not in str(e.value) and e.value.code == code


def test_errors_survive_copying():
    """e.g. when they are passed between processes"""
    error = CopernicusError("Text {x}", "http_error", status=500)
    for other in (pickle.loads(pickle.dumps(error)), copy.deepcopy(error)):
        assert (str(other), other.code, other.details) == ("Text {x}", "http_error", {"status": 500})


def test_unusable_image(service, session):
    service.image = lambda tile, day: b"not an image"
    with pytest.raises(CopernicusError):
        fetch_images(session, {1: FIELD}, DAY)


def test_levels_despite_outliers():
    image = NdviImage(DAY, {**{(39100 + i, 574500): 600 + i for i in range(100)}, (39300, 574500): -900}, 101)
    features = ndvi.geojson(image)["features"]
    assert len(features) == 101 and {f["properties"]["level"] for f in features} == {0, 1, 2, 3, 4}
