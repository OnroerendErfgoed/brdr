"""BeCadastralParcelLoader when the FOD Financiën service is unavailable (#372).

All requests are mocked. Each test opens its own `responses.RequestsMock` so
the failure registrations do not leak into the session-wide `requests_mock`.
"""

import pickle
import re

import pytest
import requests
import responses

from brdr.aligner import Aligner
from brdr.be.be import BeCadastralParcelLoader
from brdr.be.be import check_be_cadastral_service
from brdr.be.constants import BE_CADASTRAL_ARCGIS_LAYER_URL
from brdr.be.constants import BE_CADASTRAL_BASE_URL
from brdr.be.constants import BE_CADASTRAL_CONNECT_TIMEOUT
from brdr.be.constants import BE_CADASTRAL_WFS_URL
from brdr.geometry_utils import geom_from_wkt
from brdr.loader import DictLoader
from brdr.ops import list_reference_sources
from brdr.utils.http import ReferenceServiceUnavailableError

MINFIN = re.compile(re.escape(BE_CADASTRAL_BASE_URL) + r".*")
THEMATIC_WKT = (
    "POLYGON ((672875.3 671536.2, 672920.6 671524.1, 672897.1 671459.4, "
    "672859.7 671472.1, 672875.3 671536.2))"
)

# What an unavailable service looks like to `requests`.
FAILURES = {
    "unreachable": dict(
        body=requests.exceptions.ConnectionError("Failed to establish a connection")
    ),
    "timeout": dict(body=requests.exceptions.ConnectTimeout("Connection timed out")),
    "http_503": dict(status=503, body="Service Unavailable"),
    "waf_html_page": dict(
        status=200,
        body="<html><body>Request Rejected</body></html>",
        content_type="text/html",
    ),
}


@pytest.fixture
def mocked():
    with responses.RequestsMock(assert_all_requests_are_fired=False) as rsps:
        yield rsps


def _aligner():
    aligner = Aligner(crs="EPSG:3812")
    aligner.load_thematic_data(DictLoader(data_dict={"t": geom_from_wkt(THEMATIC_WKT)}))
    return aligner


def test_endpoint_constants_share_one_base_url():
    assert (
        BE_CADASTRAL_BASE_URL == "https://eservices.minfin.fgov.be/geoservices/arcgis"
    )
    assert BE_CADASTRAL_ARCGIS_LAYER_URL.startswith(BE_CADASTRAL_BASE_URL)
    assert BE_CADASTRAL_WFS_URL.startswith(BE_CADASTRAL_BASE_URL)


@pytest.mark.parametrize("service", ["arcgis", "wfs"])
@pytest.mark.parametrize("failure", sorted(FAILURES))
def test_unavailable_service_raises_clear_error(mocked, service, failure):
    mocked.add(responses.GET, MINFIN, **FAILURES[failure])
    aligner = _aligner()
    loader = BeCadastralParcelLoader(aligner=aligner, service=service)

    with pytest.raises(ReferenceServiceUnavailableError) as excinfo:
        aligner.load_reference_data(loader)

    message = str(excinfo.value)
    assert "Reference data could not be loaded" in message
    assert "data source endpoint" in message
    assert "FOD Financiën" in message
    assert BE_CADASTRAL_BASE_URL in message
    assert excinfo.value.url.startswith(BE_CADASTRAL_BASE_URL)
    # Existing network-error handlers keep catching it.
    assert isinstance(excinfo.value, ConnectionError)
    # Only the light availability check was sent: no download attempts.
    assert len(mocked.calls) == 1


@pytest.mark.parametrize("service", ["arcgis", "wfs"])
def test_availability_check_uses_short_connect_timeout(mocked, service):
    mocked.add(responses.GET, MINFIN, body=requests.exceptions.ConnectTimeout())
    with pytest.raises(ReferenceServiceUnavailableError):
        check_be_cadastral_service(service, request_timeout=30)
    assert mocked.calls[0].request.req_kwargs["timeout"] == (
        BE_CADASTRAL_CONNECT_TIMEOUT,
        30,
    )


def test_arcgis_error_object_with_http_200_is_unavailable(mocked):
    mocked.add(
        responses.GET,
        MINFIN,
        json={"error": {"code": 500, "message": "Service not started"}},
    )
    with pytest.raises(ReferenceServiceUnavailableError, match="Service not started"):
        check_be_cadastral_service("arcgis")


def test_arcgis_download_failure_after_check_is_unavailable(mocked):
    mocked.add(
        responses.GET,
        BE_CADASTRAL_ARCGIS_LAYER_URL,
        json={"name": "Cadastral_parcel", "maxRecordCount": 1000},
    )
    mocked.add(
        responses.GET,
        f"{BE_CADASTRAL_ARCGIS_LAYER_URL}/query",
        status=503,
        body="Service Unavailable",
    )
    aligner = _aligner()
    loader = BeCadastralParcelLoader(aligner=aligner, partition=0)
    with pytest.raises(ReferenceServiceUnavailableError) as excinfo:
        aligner.load_reference_data(loader)
    assert excinfo.value.url == f"{BE_CADASTRAL_ARCGIS_LAYER_URL}/query"
    assert "503" in str(excinfo.value)


def test_arcgis_available_service_loads_parcels(mocked):
    mocked.add(
        responses.GET,
        BE_CADASTRAL_ARCGIS_LAYER_URL,
        json={"name": "Cadastral_parcel", "maxRecordCount": 1000},
    )
    parcel = {
        "type": "Feature",
        "id": 1,
        "properties": {"OBJECTID": 1, "CaPaKey": "24001A0001/00A000"},
        "geometry": {
            "type": "Polygon",
            "coordinates": [
                [
                    [672850.0, 671450.0],
                    [672950.0, 671450.0],
                    [672950.0, 671550.0],
                    [672850.0, 671550.0],
                    [672850.0, 671450.0],
                ]
            ],
        },
    }
    mocked.add(
        responses.GET,
        f"{BE_CADASTRAL_ARCGIS_LAYER_URL}/query",
        json={"type": "FeatureCollection", "features": [parcel]},
    )
    aligner = _aligner()
    aligner.load_reference_data(BeCadastralParcelLoader(aligner=aligner, partition=0))

    assert len(aligner.reference_data.features) == 1
    query = [c for c in mocked.calls if "/query" in c.request.url][0]
    # Page size comes from the layer metadata of the availability check.
    assert "resultRecordCount=1000" in query.request.url
    assert query.request.req_kwargs["timeout"] == (BE_CADASTRAL_CONNECT_TIMEOUT, 60)


def test_error_is_picklable():
    error = ReferenceServiceUnavailableError("a source", "https://x", "down")
    clone = pickle.loads(pickle.dumps(error))
    assert str(clone) == str(error)
    assert (clone.source, clone.url, clone.reason) == ("a source", "https://x", "down")


def test_be_cadastral_source_is_flagged():
    flagged = {
        src.prefix: src.availability_warning
        for src in list_reference_sources()
        if src.availability_warning
    }
    assert list(flagged) == ["be-cadastral"]
    assert "#372" in flagged["be-cadastral"]


@pytest.mark.parametrize("service", ["arcgis", "wfs"])
def test_value_error_during_download_is_not_reported_as_unavailable(
    mocked, monkeypatch, service
):
    """Regression #483 (S6): a `ValueError` from user input or from a bug is not
    a service problem and must surface as itself."""
    from brdr.be import be

    mocked.add(
        responses.GET, BE_CADASTRAL_ARCGIS_LAYER_URL, json={"maxRecordCount": 10}
    )
    mocked.add(responses.GET, MINFIN, body=b"<wfs:WFS_Capabilities/>")

    def boom(*args, **kwargs):
        raise ValueError("invalid search geometry")

    monkeypatch.setattr(be, "_fetch_arcgis_partition_features", boom)
    monkeypatch.setattr(be, "get_collection_by_partition", boom)
    get = (
        be.get_collection_cadastral_arcgis
        if service == "arcgis"
        else be.get_collection_cadastral
    )
    with pytest.raises(ValueError, match="invalid search geometry") as excinfo:
        get(geom_from_wkt(THEMATIC_WKT), partition=0)
    assert not isinstance(excinfo.value, ReferenceServiceUnavailableError)


def test_arcgis_non_json_page_is_unavailable(mocked):
    mocked.add(
        responses.GET,
        BE_CADASTRAL_ARCGIS_LAYER_URL,
        json={"name": "Cadastral_parcel", "maxRecordCount": 1000},
    )
    mocked.add(
        responses.GET,
        f"{BE_CADASTRAL_ARCGIS_LAYER_URL}/query",
        body="<html>Request Rejected</html>",
        content_type="text/html",
    )
    aligner = _aligner()
    with pytest.raises(ReferenceServiceUnavailableError):
        aligner.load_reference_data(
            BeCadastralParcelLoader(aligner=aligner, partition=0)
        )
