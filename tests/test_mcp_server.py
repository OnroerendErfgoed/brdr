import asyncio
import json

import pytest

mcp_sdk = pytest.importorskip("mcp.server.mcpserver")

from brdr.mcp_server.server import mcp  # noqa: E402  (import after importorskip)

ToolError = mcp_sdk.exceptions.ToolError

THEMATIC_FC = {
    "type": "FeatureCollection",
    "crs": {"type": "name", "properties": {"name": "urn:ogc:def:crs:EPSG::31370"}},
    "features": [
        {
            "type": "Feature",
            "properties": {"id": "t1"},
            "geometry": {
                "type": "Polygon",
                "coordinates": [[[0, 0], [0, 10], [10, 10], [10, 0], [0, 0]]],
            },
        }
    ],
}

REFERENCE_FC = {
    "type": "FeatureCollection",
    "crs": {"type": "name", "properties": {"name": "urn:ogc:def:crs:EPSG::31370"}},
    "features": [
        {
            "type": "Feature",
            "properties": {"id": "r1"},
            "geometry": {
                "type": "Polygon",
                "coordinates": [
                    [[0.5, 0.5], [0.5, 10.5], [10.5, 10.5], [10.5, 0.5], [0.5, 0.5]]
                ],
            },
        }
    ],
}


def call_tool(name, arguments):
    """Runs one in-process tool call and returns (payload_dict, result)."""

    result = asyncio.run(mcp.call_tool(name, arguments))
    payload = json.loads(result.content[0].text)
    return payload, result


def test_list_tools_registers_all_seven():
    tools = asyncio.run(mcp.list_tools())
    names = {t.name for t in tools}
    assert names == {
        "align_geometry",
        "predict_alignment",
        "evaluate_alignment",
        "actualize_grb",
        "list_reference_sources",
        "list_processors",
        "describe_config",
    }


def test_list_reference_sources_includes_all_brdrq_sources():
    payload, _ = call_tool("list_reference_sources", {})
    prefixes = {src["prefix"] for src in payload["sources"]}
    assert prefixes == {
        "geojson:",
        "grb:",
        "grb-fiscal:",
        "be-cadastral",
        "nl-brk:",
        "osm:",
    }


def test_list_processors_matches_cli_choices():
    payload, _ = call_tool("list_processors", {})
    assert payload["processors"] == [
        "aligner",
        "dieussaert",
        "snap",
        "network",
        "anchor",
        "topology",
        "directed-network",
        "directed-anchor",
    ]


def test_describe_config_has_processor_and_aligner_sections():
    payload, _ = call_tool("describe_config", {})
    assert {"processor", "aligner"} == set(payload.keys())
    names = {field["name"] for field in payload["processor"]}
    assert "od_strategy" in names


def test_align_geometry_with_inline_geojson():
    payload, _ = call_tool(
        "align_geometry",
        {
            "crs": "EPSG:31370",
            "thematic": THEMATIC_FC,
            "reference": REFERENCE_FC,
            "relevant_distances": [0.1, 1.0],
        },
    )
    assert payload["summary"]["thematic_feature_count"] == 1
    assert payload["summary"]["relevant_distances"] == [0.1, 1.0]
    assert "result" in payload["geojson"]
    assert payload["geojson"]["result"]["features"]


def test_align_geometry_accepts_processor_and_thematic_ids():
    payload, _ = call_tool(
        "align_geometry",
        {
            "crs": "EPSG:31370",
            "thematic": THEMATIC_FC,
            "reference": REFERENCE_FC,
            "relevant_distances": [1.0],
            "processor": "snap",
            "thematic_ids": ["t1"],
        },
    )
    assert payload["summary"]["thematic_feature_count"] == 1


def test_align_geometry_accepts_processor_config_override():
    payload, _ = call_tool(
        "align_geometry",
        {
            "crs": "EPSG:31370",
            "thematic": THEMATIC_FC,
            "reference": REFERENCE_FC,
            "relevant_distances": [1.0],
            "processor_config": {"od_strategy": "EXCLUDE"},
        },
    )
    assert payload["summary"]["thematic_feature_count"] == 1


def test_align_geometry_truncates_large_feature_collections():
    payload, _ = call_tool(
        "align_geometry",
        {
            "crs": "EPSG:31370",
            "thematic": THEMATIC_FC,
            "reference": REFERENCE_FC,
            "relevant_distances": [1.0],
            "max_features": 0,
        },
    )
    assert payload["geojson"]["result"]["features"] == []
    assert "result" in payload["geojson"]["_truncated"]["keys"]


def test_align_geometry_unknown_reference_raises_tool_error_with_message():
    with pytest.raises(ToolError, match="Unknown reference source"):
        asyncio.run(
            mcp.call_tool(
                "align_geometry",
                {
                    "crs": "EPSG:31370",
                    "thematic": THEMATIC_FC,
                    "reference": "wfs:http://example.com",
                    "relevant_distances": [1.0],
                },
            )
        )


def test_predict_alignment_with_inline_geojson():
    payload, _ = call_tool(
        "predict_alignment",
        {
            "crs": "EPSG:31370",
            "thematic": THEMATIC_FC,
            "reference": REFERENCE_FC,
            "relevant_distances": [0.1, 0.5, 1.0],
        },
    )
    assert payload["summary"]["thematic_feature_count"] == 1
    assert "result" in payload["geojson"]


def test_predict_alignment_default_distances():
    payload, _ = call_tool(
        "predict_alignment",
        {"thematic": THEMATIC_FC, "reference": REFERENCE_FC, "crs": "EPSG:31370"},
    )
    assert payload["summary"]["thematic_feature_count"] == 1


def test_evaluate_alignment_with_prediction_strategy():
    payload, _ = call_tool(
        "evaluate_alignment",
        {
            "crs": "EPSG:31370",
            "thematic": THEMATIC_FC,
            "reference": REFERENCE_FC,
            "relevant_distances": [0, 0.5, 1.0],
            "prediction_strategy": "best",
        },
    )
    assert payload["summary"]["thematic_feature_count"] == 1
    assert "result" in payload["geojson"]


def test_evaluate_alignment_unknown_prediction_strategy_raises():
    with pytest.raises(ToolError):
        asyncio.run(
            mcp.call_tool(
                "evaluate_alignment",
                {
                    "crs": "EPSG:31370",
                    "thematic": THEMATIC_FC,
                    "reference": REFERENCE_FC,
                    "prediction_strategy": "bogus",
                },
            )
        )


@pytest.mark.network
def test_actualize_grb_with_inline_geojson(callback_grb_response):
    base_result = {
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
                    "brdr_base_formula": (
                        '{"alignment_date": "2024-09-19", "brdr_version": "0.2.1",'
                        ' "reference_source": {"source": "Adpf", "version_date":'
                        ' "2022-01-01"}, "full": true, "reference_features":'
                        ' {"12034A0181/00K000": {"full": true, "area": 503.68,'
                        ' "percentage": 100, "version_date": "2019-08-30"}},'
                        ' "reference_od": null, "last_version_date": "2019-08-30"}'
                    ),
                    "theme_identifier": "206285",
                },
                "type": "Feature",
            }
        ],
        "type": "FeatureCollection",
    }

    payload, _ = call_tool(
        "actualize_grb",
        {
            "thematic": base_result,
            "id_property": "theme_identifier",
            "metadata_field": "brdr_base_formula",
            "crs": "EPSG:31370",
        },
    )
    assert payload["summary"]["feature_count"] == 1
    assert payload["summary"]["input_count"] == 1
    assert "result" in payload["geojson"]


def _schema(tool_name):
    tools = asyncio.run(mcp.list_tools())
    return next(t for t in tools if t.name == tool_name).input_schema


def test_tool_schemas_require_crs_and_describe_every_parameter():
    for name in ("align_geometry", "predict_alignment", "evaluate_alignment"):
        schema = _schema(name)
        assert "crs" in schema["required"]
        for prop, spec in schema["properties"].items():
            assert spec.get("description"), f"{name}.{prop} has no description"


def test_include_is_restricted_to_result_geometries():
    with pytest.raises(ToolError):
        call_tool(
            "align_geometry",
            {
                "crs": "EPSG:31370",
                "thematic": THEMATIC_FC,
                "reference": REFERENCE_FC,
                "relevant_distances": [1.0],
                "include": ["bogus"],
            },
        )


def test_predict_alignment_returns_predictions_by_default():
    args = {
        "crs": "EPSG:31370",
        "thematic": THEMATIC_FC,
        "reference": REFERENCE_FC,
        "include": ["result"],
    }
    predictions, _ = call_tool("predict_alignment", args)
    everything, _ = call_tool(
        "predict_alignment", {**args, "result_type": "processresults"}
    )
    n_pred = len(predictions["geojson"]["result"]["features"])
    n_all = len(everything["geojson"]["result"]["features"])
    assert 0 < n_pred < n_all


def test_evaluate_alignment_summary_counts_evaluations():
    payload, _ = call_tool(
        "evaluate_alignment",
        {
            "crs": "EPSG:31370",
            "thematic": THEMATIC_FC,
            "reference": REFERENCE_FC,
            "relevant_distances": [0, 0.5, 1.0],
        },
    )
    assert sum(payload["summary"]["evaluations"].values()) >= 1


def test_aligner_config_typo_raises_tool_error():
    with pytest.raises(ToolError, match="line_stabilty_tolerance"):
        call_tool(
            "align_geometry",
            {
                "crs": "EPSG:31370",
                "thematic": THEMATIC_FC,
                "reference": REFERENCE_FC,
                "relevant_distances": [1.0],
                "aligner_config": {"line_stabilty_tolerance": 1.0},
            },
        )


def test_actualize_grb_accepts_max_workers():
    assert "max_workers" in _schema("actualize_grb")["properties"]


def test_actualize_grb_accepts_processor():
    properties = _schema("actualize_grb")["properties"]
    assert "processor" in properties and "processor_config" in properties


def test_list_reference_sources_flags_be_cadastral_availability():
    payload, _ = call_tool("list_reference_sources", {})
    warnings = {
        src["prefix"]: src["availability_warning"] for src in payload["sources"]
    }
    assert warnings["be-cadastral"] and "#372" in warnings["be-cadastral"]
    assert warnings["grb:"] is None


def test_align_be_cadastral_unavailable_names_the_endpoint():
    import re

    import requests
    import responses

    from brdr.be.constants import BE_CADASTRAL_BASE_URL

    with responses.RequestsMock(assert_all_requests_are_fired=False) as rsps:
        rsps.add(
            responses.GET,
            re.compile(re.escape(BE_CADASTRAL_BASE_URL) + r".*"),
            body=requests.exceptions.ConnectionError("Failed to establish"),
        )
        with pytest.raises(ToolError, match="data source endpoint") as excinfo:
            call_tool(
                "align_geometry",
                {
                    "thematic": THEMATIC_FC,
                    "reference": "be-cadastral",
                    "relevant_distances": [1],
                    "crs": "EPSG:31370",
                },
            )
    assert BE_CADASTRAL_BASE_URL in str(excinfo.value)
