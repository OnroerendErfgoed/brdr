import json
import os
import re
import ctypes
from copy import deepcopy

import pyogrio
import pytest
import responses

from brdr.be.constants import BE_CADASTRAL_WFS_URL
from tests.testdata.responses import grb_responses
from tests.testdata.responses import inventaris_responses

here = os.path.dirname(os.path.abspath(__file__))

# The tests must run without network access. `requests` is blocked by the
# autouse `requests_mock` fixture below, but GDAL (used by GeoPandas/pyogrio to
# read GML) has its own HTTP client. When a GML document references an
# application schema through `xsi:schemaLocation`, GDAL may download it
# (DescribeFeatureType). Disable that download and route any other GDAL HTTP
# traffic to a dead local proxy, so an unmocked GDAL request fails instead of
# silently hitting the internet.
GDAL_OFFLINE_CONFIG = {
    "GML_DOWNLOAD_WFS_SCHEMA": "NO",
    "GDAL_HTTP_PROXY": "http://127.0.0.1:9",
    "GDAL_HTTP_TIMEOUT": "5",
    "GDAL_HTTP_MAX_RETRY": "0",
}
os.environ.update(GDAL_OFFLINE_CONFIG)
pyogrio.set_gdal_config_options(GDAL_OFFLINE_CONFIG)


def pytest_configure(config):
    config.addinivalue_line("markers", "native: native/GEOS-heavy tests")
    config.addinivalue_line(
        "markers", "network: tests that rely on external network services"
    )
    config.addinivalue_line("markers", "slow: slower end-to-end or integration tests")


def pytest_collection_modifyitems(items):
    for item in items:
        nodeid = item.nodeid.lower()
        if any(
            key in nodeid
            for key in (
                "test_examples.py",
                "test_topology.py",
                "test_integration.py",
            )
        ):
            item.add_marker(pytest.mark.slow)
        if any(
            key in nodeid
            for key in (
                "test_topology.py",
                "test_processor.py",
                "test_network_directed.py",
            )
        ):
            item.add_marker(pytest.mark.native)
        # The autouse `requests_mock` fixture blocks real HTTP, so tests that
        # register mocked responses (loader, GRB, BE, OSM) are not network
        # tests and run in the fast lane too.
        if "test_examples.py" in nodeid:
            item.add_marker(pytest.mark.network)


@pytest.fixture(autouse=True)
def requests_mock():
    """Block all requests calls.

    Function-scoped: registrations never leak into other tests, so a missing
    mock fails in the test that makes the call, whatever the test order (#424).
    Not every test fires all of its registrations, hence the relaxed check.
    """
    with responses.RequestsMock(assert_all_requests_are_fired=False) as rsps:
        yield rsps


@pytest.fixture(autouse=True, scope="session")
def disable_windows_crash_dialog():
    if os.name != "nt":
        return
    sem_failcriticalerrors = 0x0001
    sem_nogpfaulterrorbox = 0x0002
    sem_noopenfileerrorbox = 0x8000
    ctypes.windll.kernel32.SetErrorMode(
        sem_failcriticalerrors | sem_nogpfaulterrorbox | sem_noopenfileerrorbox
    )
    os.environ.setdefault("PYTHONFAULTHANDLER", "1")


@pytest.fixture(scope="session")
def haspengouw_geojson():
    with open(f"{here}/testdata/haspengouw.geojson", "r") as f:
        return json.loads(f.read())


def multi_url_pattern(*urls):
    pattern = "|".join(f"(^{re.escape(url)})" for url in urls)
    return re.compile(f"{pattern}")


@pytest.fixture
def callback_grb_response(requests_mock):
    response = deepcopy(grb_responses.grb_response)

    def callback(request):
        json_response = json.dumps(response)
        return 200, {}, json_response

    requests_mock.add_callback(
        method=requests_mock.GET,
        url=multi_url_pattern(
            "https://geo.api.vlaanderen.be",
        ),
        callback=callback,
    )
    return response


@pytest.fixture
def mock_grb_response2(callback_grb_response):
    callback_grb_response.update(deepcopy(grb_responses.grb_response2))


@pytest.fixture
def mock_grb_response3(callback_grb_response):
    callback_grb_response.update(deepcopy(grb_responses.grb_response3))


@pytest.fixture
def mock_inventaris_responses(requests_mock):
    requests_mock.add(
        requests_mock.GET,
        multi_url_pattern(
            "https://inventaris.onroerenderfgoed.be/aanduidingsobjecten/131635"
        ),
        json=inventaris_responses.response_131635,
        status=200,
        content_type="application/json",
    )


@pytest.fixture
def mock_be_cadastral_responses(requests_mock):
    with open(f"{here}/testdata/be_cadastral.xml", "r") as f:
        body = f.read()

    def callback(request):
        # The loader first probes the service with GetCapabilities (#372).
        if "GETCAPABILITIES" in request.url.upper():
            return 200, {"Content-Type": "application/xml"}, BE_CADASTRAL_CAPABILITIES
        return 200, {"Content-Type": "application/xml"}, body

    requests_mock.add_callback(
        requests_mock.GET,
        multi_url_pattern(BE_CADASTRAL_WFS_URL),
        callback=callback,
    )


BE_CADASTRAL_CAPABILITIES = (
    '<?xml version="1.0" encoding="UTF-8"?>'
    '<wfs:WFS_Capabilities xmlns:wfs="http://www.opengis.net/wfs/2.0" '
    'version="2.0.0"/>'
)
