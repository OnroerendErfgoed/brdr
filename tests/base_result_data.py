"""Shared GRB-actualisation input for the ops / CLI / MCP wiring tests.

A previous brdr result (one polygon with its ``brdr_base_formula`` metadata) to
be actualised against the (mocked) GRB. Use `make_base_result()` for the dict
and `write_base_result(tmp_path)` for a GeoJSON file on disk.
"""

import json

ID_PROPERTY = "theme_identifier"
METADATA_FIELD = "brdr_base_formula"


def make_base_result():
    """Returns a fresh base-result FeatureCollection (safe to mutate)."""
    return {
        "crs": {"properties": {"name": "EPSG:31370"}, "type": "name"},
        "features": [
            {
                "geometry": {
                    "coordinates": [
                        [
                            [138541.4173, 194007.7292],
                            [138539.3263, 193994.1382],
                            [138529.3663, 193995.5664],
                            [138522.0997, 193996.6084],
                            [138514.9844, 193997.6287],
                            [138505.8261, 193996.615],
                            [138498.8406, 193996.4314],
                            [138492.9442, 193996.2895],
                            [138491.2246, 193996.2481],
                            [138491.4111, 194004.8147],
                            [138514.3685, 194005.1297],
                            [138520.2585, 194004.5753],
                            [138520.3946, 194005.5833],
                            [138520.5426, 194009.732],
                            [138541.4173, 194007.7292],
                        ]
                    ],
                    "type": "Polygon",
                },
                "properties": {
                    METADATA_FIELD: (
                        '{"alignment_date": "2024-09-19", "brdr_version": "0.2.1",'
                        ' "reference_source": {"source": "Adpf", "version_date":'
                        ' "2022-01-01"}, "full": true, "reference_features":'
                        ' {"12034A0181/00K000": {"full": true, "area": 503.68,'
                        ' "percentage": 100, "version_date": "2019-08-30"}},'
                        ' "reference_od": null, "last_version_date": "2019-08-30"}'
                    ),
                    ID_PROPERTY: "206285",
                },
                "type": "Feature",
            }
        ],
        "type": "FeatureCollection",
    }


def write_base_result(tmp_path, name="base_result.geojson"):
    """Writes the base result to ``tmp_path`` and returns the path as str."""
    path = tmp_path / name
    path.write_text(json.dumps(make_base_result()), encoding="utf-8")
    return str(path)
