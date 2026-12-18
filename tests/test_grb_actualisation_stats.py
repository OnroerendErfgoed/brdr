"""Statistics of a GRB actualisation result (#270): all input features are
counted (not affected, affected but unchanged, evaluated, per label)."""

import json

import brdr.be.grb.grb as grb_module
from brdr.be.grb.grb import summarize_grb_actualisation
from brdr.constants import EVALUATION_FIELD_NAME, ID_THEME_FIELD_NAME
from brdr.enums import Evaluation
from brdr.loader import DictLoader
from brdr.ops import summarize_grb_actualisation as ops_summarize
from shapely import box


def _row(theme_id, evaluation):
    return {
        "type": "Feature",
        "geometry": None,
        "properties": {
            ID_THEME_FIELD_NAME: theme_id,
            EVALUATION_FIELD_NAME: evaluation,
        },
    }


# A result as returned by update_featurecollection_to_actual_grb: "c" has two
# prediction rows, labels are Evaluation members or (after a JSON round trip)
# plain strings.
FIXTURE_RESULT = {
    "result": {
        "type": "FeatureCollection",
        "features": [
            _row("a", Evaluation.NOT_EVALUATED),
            _row("b", "not_evaluated"),
            _row("c", Evaluation.TO_CHECK_PREDICTION_MULTI),
            _row("c", Evaluation.TO_CHECK_PREDICTION_MULTI),
            _row("d", Evaluation.NO_CHANGE),
            _row("e", Evaluation.EQUALITY_BY_ID_AND_FULL_REFERENCE),
        ],
    }
}


def test_summary_counts_all_input_features():
    stats = summarize_grb_actualisation(FIXTURE_RESULT)

    assert stats == {
        "feature_count": 6,
        "evaluations": {
            "not_evaluated": 2,
            "to_check_prediction_multi": 2,
            "no_change": 1,
            "equality_by_id_and_full_reference": 1,
        },
        "input_count": 5,
        "not_affected": 2,
        "affected_unchanged": 1,
        "affected_evaluated": 2,
        "input_evaluations": {
            "not_evaluated": 2,
            "to_check_prediction_multi": 1,
            "no_change": 1,
            "equality_by_id_and_full_reference": 1,
        },
    }
    # JSON-friendly (used as CLI/MCP output).
    json.dumps(stats)


def test_summary_of_empty_result():
    for empty in ({}, {"result": {"features": []}}):
        stats = summarize_grb_actualisation(empty)
        assert stats["feature_count"] == 0
        assert stats["input_count"] == 0
        assert stats["not_affected"] == 0
        assert stats["affected_unchanged"] == 0
        assert stats["affected_evaluated"] == 0
        assert stats["evaluations"] == {}
        assert stats["input_evaluations"] == {}


def test_ops_summary_delegates_to_public_helper():
    assert ops_summarize(FIXTURE_RESULT) == summarize_grb_actualisation(FIXTURE_RESULT)


def _feature(theme_id, geometry):
    xmin, ymin, xmax, ymax = geometry.bounds
    observation = {"last_version_date": "2022-01-01"}
    return {
        "type": "Feature",
        "properties": {"id": theme_id, "observation": json.dumps(observation)},
        "geometry": {
            "type": "Polygon",
            "coordinates": [
                [[xmin, ymin], [xmax, ymin], [xmax, ymax], [xmin, ymax], [xmin, ymin]]
            ],
        },
    }


def test_summary_of_update_result_offline(monkeypatch):
    """End to end on a local reference: 'a' is not affected by a GRB change,
    'b' is affected but equal to the reference, 'c' is affected and changes."""
    monkeypatch.setattr(
        grb_module,
        "GRBActualLoader",
        lambda **kwargs: DictLoader(
            {
                "r1": box(0, 0, 10, 10),
                "r2": box(10, 0, 20, 10),
                "r3": box(20, 0, 30, 10),
            }
        ),
    )
    monkeypatch.setattr(
        grb_module, "get_affected_ids_by_grb_change", lambda **kwargs: ["b", "c"]
    )
    featurecollection = {
        "type": "FeatureCollection",
        "features": [
            _feature("a", box(0, 0, 10, 10)),
            _feature("b", box(10, 0, 20, 10)),
            _feature("c", box(20, 0, 30.4, 9.7)),
        ],
    }

    result = grb_module.update_featurecollection_to_actual_grb(
        featurecollection,
        "id",
        base_metadata_field="observation",
        crs="EPSG:31370",
    )
    stats = summarize_grb_actualisation(result)

    assert stats["input_count"] == 3
    assert stats["not_affected"] == 1
    assert stats["affected_unchanged"] == 1
    assert stats["affected_evaluated"] == 1
    assert stats["input_evaluations"]["not_evaluated"] == 1
    assert stats["input_evaluations"]["no_change"] == 1
    assert sum(stats["input_evaluations"].values()) == 3
    assert sum(stats["evaluations"].values()) == stats["feature_count"]
