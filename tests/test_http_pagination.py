"""Pagination and HTTP failure handling of the OGC API Features client.

A fake session stands in for HTTP, so these tests need no network and no
``responses`` registrations.
"""

import threading

import pytest
import requests

from brdr.utils import http
from brdr.utils import fetch_all_ogc_features, get_collection

BASE_URL = "https://example.test/collections/parcels/items"


def _feature(i):
    return {
        "type": "Feature",
        "id": i,
        "properties": {"n": i},
        "geometry": {"type": "Point", "coordinates": [i, i]},
    }


class FakeResponse:
    def __init__(self, status_code=200, payload=None, url=BASE_URL):
        self.status_code = status_code
        self._payload = payload
        self.url = url
        self.content = b"not json"

    @property
    def ok(self):
        return self.status_code < 400

    def json(self):
        if self._payload is None:
            raise ValueError("no json")
        return self._payload

    def raise_for_status(self):
        if not self.ok:
            raise requests.HTTPError(f"{self.status_code} for {self.url}")


class FakeSession:
    """Answers GET requests with a handler(url, params) -> FakeResponse."""

    def __init__(self, handler):
        self.handler = handler
        self.calls = []
        self._lock = threading.Lock()

    def get(self, url, params=None, headers=None, timeout=None):
        with self._lock:
            self.calls.append((url, dict(params or {})))
        return self.handler(url, dict(params or {}))


def _offset_server(total, page_size, failing_offsets=(), status=404):
    """An offset-paginated server with numberMatched."""

    def handler(url, params):
        start = int(params.get("startIndex", 0))
        if start in failing_offsets:
            return FakeResponse(status)
        features = [_feature(i) for i in range(start, min(start + page_size, total))]
        return FakeResponse(
            payload={
                "type": "FeatureCollection",
                "features": features,
                "numberMatched": total,
                "numberReturned": len(features),
            }
        )

    return handler


def _cursor_server(total, page_size):
    """A cursor-paginated server: only 'next' links, no numberMatched."""

    def handler(url, params):
        start = int(url.rsplit("cursor=", 1)[1]) if "cursor=" in url else 0
        end = min(start + page_size, total)
        links = []
        if end < total:
            links.append({"rel": "next", "href": f"{BASE_URL}?cursor={end}"})
        links.append({"rel": "self", "href": url})
        links.append("not-a-dict-link")
        return FakeResponse(
            payload={
                "type": "FeatureCollection",
                "features": [_feature(i) for i in range(start, end)],
                "links": links,
            },
            url=url,
        )

    return handler


def test_parallel_offsets_return_all_features_in_order():
    session = FakeSession(_offset_server(total=23, page_size=5))
    features = fetch_all_ogc_features(
        BASE_URL, params={"limit": 5}, max_workers=4, session=session
    )
    assert [f["id"] for f in features] == list(range(23))


def test_parallel_failed_page_raises_instead_of_partial_result():
    session = FakeSession(_offset_server(total=23, page_size=5, failing_offsets={10}))
    with pytest.raises(RuntimeError, match=r"1 of 4 pages .*startIndex=10"):
        fetch_all_ogc_features(BASE_URL, params={"limit": 5}, session=session)


def test_max_pages_limits_offset_requests():
    session = FakeSession(_offset_server(total=23, page_size=5))
    features = fetch_all_ogc_features(
        BASE_URL, params={"limit": 5}, max_pages=2, session=session
    )
    assert [f["id"] for f in features] == list(range(15))


def test_cursor_pagination_follows_next_links():
    session = FakeSession(_cursor_server(total=12, page_size=5))
    features = fetch_all_ogc_features(BASE_URL, session=session)
    assert [f["id"] for f in features] == list(range(12))


def test_cursor_pagination_without_session_uses_shared_session(monkeypatch):
    session = FakeSession(_cursor_server(total=7, page_size=3))
    monkeypatch.setattr(http, "get_http_session", lambda: session)
    collection = get_collection(BASE_URL)
    assert [f["id"] for f in collection["features"]] == list(range(7))


def test_cursor_pagination_stops_on_cyclic_next_link():
    def handler(url, params):
        return FakeResponse(
            payload={
                "features": [_feature(0)],
                "links": [{"rel": "next", "href": f"{BASE_URL}?cursor=loop"}],
            }
        )

    session = FakeSession(handler)
    features = fetch_all_ogc_features(BASE_URL, session=session)
    # first page + the looping page once, then the cycle is detected
    assert len(features) == 2


def test_outputformat_retried_without_it_on_client_error():
    def handler(url, params):
        if "outputFormat" in params:
            return FakeResponse(400)
        return FakeResponse(payload={"features": [_feature(1)]})

    session = FakeSession(handler)
    features = fetch_all_ogc_features(
        BASE_URL, params={"outputFormat": "application/json"}, session=session
    )
    assert [f["id"] for f in features] == [1]
    assert len(session.calls) == 2
    assert "outputFormat" not in session.calls[1][1]


@pytest.mark.parametrize("status", [429, 500, 503])
def test_outputformat_not_retried_on_server_error_or_rate_limit(status):
    session = FakeSession(lambda url, params: FakeResponse(status))
    with pytest.raises(requests.HTTPError):
        fetch_all_ogc_features(
            BASE_URL, params={"outputFormat": "application/json"}, session=session
        )
    assert len(session.calls) == 1
