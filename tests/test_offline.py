"""The test suite must not hit the network, including GDAL's own HTTP client."""

import os

import pyogrio

from brdr.utils.http import _parse_feature_collection_response
from tests.conftest import GDAL_OFFLINE_CONFIG

here = os.path.dirname(os.path.abspath(__file__))


class _GmlResponse:
    def __init__(self, content):
        self.content = content

    def json(self):
        raise ValueError("not JSON")


def test_gdal_network_access_is_disabled():
    for key, value in GDAL_OFFLINE_CONFIG.items():
        # pyogrio returns numeric options as numbers
        assert str(pyogrio.get_gdal_config_option(key)) == value


def test_gml_with_remote_schema_location_is_parsed_offline():
    # be_cadastral.xml references remote XSDs (wfs.xsd, gml.xsd and the
    # DescribeFeatureType of the service) via xsi:schemaLocation.
    with open(f"{here}/testdata/be_cadastral.xml", "rb") as f:
        content = f.read()
    assert b"schemaLocation" in content

    data = _parse_feature_collection_response(_GmlResponse(content))

    assert len(data["features"]) == 13
    properties = data["features"][0]["properties"]
    assert properties["CaPaKey"] == "24434F0211/00W006"
    assert properties["OBJECTID"] == 8603018
    # GML datetimes are serialized as ISO strings (see #373).
    assert properties["LastUpdDTS"] == "2018-10-06T15:27:28"
