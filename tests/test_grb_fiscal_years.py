"""Available years of the fiscal parcels (Adpf) service (issue #361).

HTTP is mocked with a fake session: the session-scoped ``responses`` mock in
conftest keeps a catch-all callback for geo.api.vlaanderen.be registered by
other tests, which would answer the collections request first.
"""

import pytest
import requests
from shapely import from_wkt

from brdr.aligner import Aligner
from brdr.be.grb import loader as grb_loader
from brdr.be.grb.constants import GRB_FISCAL_PARCELS_URL
from brdr.be.grb.loader import GRBFiscalParcelLoader
from brdr.be.grb.utils import get_available_fiscal_parcel_years
from brdr.errors import BrdrServiceError
from brdr.loader import DictLoader

COLLECTIONS_RESPONSE = {
    "links": [],
    "collections": [
        {"id": "Adpf", "title": "Administratieve percelen fiscaal (laatste)"},
        {"id": "Adpf2026", "title": "Adpf 2026"},
        {"id": "Adpf2017", "title": "Adpf 2017"},
        {"id": "Adpf2018", "title": "Adpf 2018"},
        {"id": "Adpf2025", "title": "Adpf 2025"},
        {"id": "AdpfOther", "title": "not a year"},
    ],
}


class _FakeResponse:
    def __init__(self, payload=None, status=200, json_error=None):
        self.payload = payload
        self.status_code = status
        self.json_error = json_error

    def raise_for_status(self):
        if self.status_code >= 400:
            raise requests.HTTPError(f"{self.status_code} Error", response=self)

    def json(self):
        if self.json_error is not None:
            raise self.json_error
        return self.payload


class _FakeSession:
    def __init__(self, response=None, error=None):
        self.response = response
        self.error = error
        self.calls = []

    def get(self, url, params=None, timeout=None):
        self.calls.append((url, params, timeout))
        if self.error is not None:
            raise self.error
        return self.response


def test_available_years_sorted_from_collection_ids():
    session = _FakeSession(_FakeResponse(COLLECTIONS_RESPONSE))
    years = get_available_fiscal_parcel_years(session=session, request_timeout=5)
    assert years == [2017, 2018, 2025, 2026]
    assert session.calls == [(GRB_FISCAL_PARCELS_URL, {"f": "json"}, 5)]


@pytest.mark.parametrize(
    "session",
    [
        _FakeSession(error=requests.ConnectionError("offline")),
        _FakeSession(error=requests.Timeout("too slow")),
        _FakeSession(_FakeResponse(status=503)),
        _FakeSession(_FakeResponse(json_error=ValueError("no json"))),
        _FakeSession(_FakeResponse({"type": "FeatureCollection"})),
        _FakeSession(_FakeResponse({"collections": [{"title": "no id"}]})),
    ],
    ids=[
        "connection",
        "timeout",
        "http-error",
        "invalid-json",
        "no-collections",
        "no-id",
    ],
)
def test_available_years_service_failure_raises_brdr_service_error(session):
    with pytest.raises(BrdrServiceError, match="fiscal parcel years") as excinfo:
        get_available_fiscal_parcel_years(session=session)
    assert excinfo.value.__cause__ is not None


def _aligner():
    aligner = Aligner(crs="EPSG:31370")
    aligner.load_thematic_data(
        DictLoader({"theme_id": from_wkt("POLYGON ((0 0,0 2,2 2,2 0,0 0))")})
    )
    return aligner


def _failing_download(**kwargs):
    raise requests.HTTPError("404 Client Error: Not Found")


def _patch_years(monkeypatch, session):
    def fake_years(request_timeout=None, session=None, _session=session):
        return get_available_fiscal_parcel_years(
            request_timeout=request_timeout, session=_session
        )

    monkeypatch.setattr(grb_loader, "get_available_fiscal_parcel_years", fake_years)


def test_loader_unavailable_year_lists_available_years(monkeypatch):
    monkeypatch.setattr(
        grb_loader, "get_collection_grb_fiscal_parcels", _failing_download
    )
    _patch_years(monkeypatch, _FakeSession(_FakeResponse(COLLECTIONS_RESPONSE)))

    loader = GRBFiscalParcelLoader(year="2010", aligner=_aligner())
    with pytest.raises(ValueError, match="2010") as excinfo:
        loader.load_data()
    assert "Available years: 2017, 2018, 2025, 2026" in str(excinfo.value)
    assert isinstance(excinfo.value.__cause__, requests.HTTPError)


def test_loader_available_year_keeps_original_error(monkeypatch):
    monkeypatch.setattr(
        grb_loader, "get_collection_grb_fiscal_parcels", _failing_download
    )
    _patch_years(monkeypatch, _FakeSession(_FakeResponse(COLLECTIONS_RESPONSE)))

    loader = GRBFiscalParcelLoader(year=2025, aligner=_aligner())
    with pytest.raises(requests.HTTPError):
        loader.load_data()


def test_loader_offline_keeps_original_error(monkeypatch):
    monkeypatch.setattr(
        grb_loader, "get_collection_grb_fiscal_parcels", _failing_download
    )
    _patch_years(monkeypatch, _FakeSession(error=requests.ConnectionError("offline")))

    loader = GRBFiscalParcelLoader(year="2010", aligner=_aligner())
    with pytest.raises(requests.HTTPError):
        loader.load_data()


def test_loader_successful_download_does_not_query_years(monkeypatch):
    monkeypatch.setattr(
        grb_loader,
        "get_collection_grb_fiscal_parcels",
        lambda **kwargs: {"type": "FeatureCollection", "features": []},
    )
    session = _FakeSession(_FakeResponse(COLLECTIONS_RESPONSE))
    _patch_years(monkeypatch, session)

    loader = GRBFiscalParcelLoader(year="2023", aligner=_aligner())
    loader.load_data()
    assert session.calls == []
