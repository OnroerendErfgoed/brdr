"""Statistics of a GRB actualisation result (#270): all input features are
counted (not affected, affected but unchanged, evaluated, per label)."""

import json

import pytest
from shapely import box, from_geojson

import brdr.be.grb.grb as grb_module
from brdr.be.grb.grb import summarize_grb_actualisation
from brdr.configs import ProcessorConfig
from brdr.constants import (
    EVALUATION_FIELD_NAME,
    ID_THEME_FIELD_NAME,
    PREDICTION_SCORE,
    RELEVANT_DISTANCE_FIELD_NAME,
)
from brdr.enums import Evaluation
from brdr.loader import DictLoader
from brdr.ops import summarize_grb_actualisation as ops_summarize
from brdr.processor import AlignerGeometryProcessor


def _row(theme_id, evaluation, score=None):
    properties = {
        ID_THEME_FIELD_NAME: theme_id,
        EVALUATION_FIELD_NAME: evaluation,
    }
    if score is not None:
        properties[PREDICTION_SCORE] = score
    return {"type": "Feature", "geometry": None, "properties": properties}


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


def test_summary_counts_feature_with_mixed_labels_under_best_row():
    """#395: the rows of one feature can have different labels; the feature
    is counted once, under the label of its highest-scoring row."""
    multi = Evaluation.TO_CHECK_PREDICTION_MULTI.value
    multi_full = Evaluation.TO_CHECK_PREDICTION_MULTI_FULL.value
    result = {
        "result": {
            "features": [
                # best row is not the first row
                _row("a", multi, 6.67),
                _row("a", multi_full, 83.33),
                # tie: the first row wins
                _row("b", multi_full, 50),
                _row("b", multi, 50),
                # a row without a (valid) score ranks lowest
                _row("c", multi),
                _row("c", multi_full, "n/a"),
                _row("c", Evaluation.PREDICTION_UNIQUE, 10),
                # a row without a label is not used for the feature's label
                _row("d", None, 100),
                _row("d", multi, 1),
            ]
        }
    }

    stats = summarize_grb_actualisation(result)

    assert stats["feature_count"] == 9
    assert stats["input_count"] == 4
    assert stats["input_evaluations"] == {
        multi_full: 2,
        "prediction_unique": 1,
        multi: 1,
    }
    assert stats["affected_evaluated"] == 4
    assert sum(stats["input_evaluations"].values()) == stats["input_count"]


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


def _mock_grb(monkeypatch, affected):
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
        grb_module, "get_affected_ids_by_grb_change", lambda **kwargs: affected
    )


INPUT_GEOMETRIES = {
    "a": box(0, 0, 10, 10),
    "b": box(10, 0, 20, 10),
    "c": box(20, 0, 30.4, 9.7),
}


def _update(processor=None):
    featurecollection = {
        "type": "FeatureCollection",
        "features": [_feature(k, v) for k, v in INPUT_GEOMETRIES.items()],
    }
    return grb_module.update_featurecollection_to_actual_grb(
        featurecollection,
        "id",
        base_metadata_field="observation",
        crs="EPSG:31370",
        processor=processor,
    )


def _rows_by_id(result):
    rows = {}
    for feature in result["result"]["features"]:
        rows.setdefault(feature["properties"][ID_THEME_FIELD_NAME], []).append(feature)
    return rows


def test_rows_of_one_feature_can_have_different_labels(monkeypatch):
    """#395: evidence that the labels of one feature's rows can differ. 'c'
    has a prediction at 0 m (not made of full reference features) and one at
    0.5 m (made of full reference features): each prediction is labelled on
    its own, so the summary counts 'c' under the label of its best row."""
    _mock_grb(monkeypatch, ["b", "c"])

    result = _update()
    rows_c = _rows_by_id(result)["c"]
    labels = {f["properties"][RELEVANT_DISTANCE_FIELD_NAME]: _label(f) for f in rows_c}
    scores = {
        f["properties"][RELEVANT_DISTANCE_FIELD_NAME]: f["properties"][PREDICTION_SCORE]
        for f in rows_c
    }

    assert labels == {
        0.0: Evaluation.TO_CHECK_PREDICTION_MULTI.value,
        0.5: Evaluation.TO_CHECK_PREDICTION_MULTI_FULL.value,
    }
    assert scores[0.5] > scores[0.0]
    stats = summarize_grb_actualisation(result)
    assert stats["input_evaluations"] == {
        "not_evaluated": 1,
        "no_change": 1,
        Evaluation.TO_CHECK_PREDICTION_MULTI_FULL.value: 1,
    }


def _label(feature):
    value = feature["properties"][EVALUATION_FIELD_NAME]
    return value.value if hasattr(value, "value") else value


class _FailingProcessor(AlignerGeometryProcessor):
    """Fails (ValueError, as a processor does for a geometry it cannot align)
    for the input geometries that start at x >= `fail_from_x`."""

    def __init__(self, fail_from_x):
        super().__init__(ProcessorConfig())
        self.fail_from_x = fail_from_x

    def process(self, **kwargs):
        if kwargs["input_geometry"].bounds[0] >= self.fail_from_x:
            raise ValueError("processing failed (test)")
        return super().process(**kwargs)


@pytest.mark.parametrize(
    "fail_from_x, failed_ids",
    [(20, {"c"}), (10, {"b", "c"})],
    ids=["one-feature-fails", "all-affected-fail"],
)
def test_feature_without_process_result_is_kept(monkeypatch, fail_from_x, failed_ids):
    """#395: an affected feature whose processing fails (no process result)
    stays in the output with its original geometry and the label
    TO_CHECK_NO_PREDICTION, and is counted in the stats."""
    _mock_grb(monkeypatch, ["b", "c"])

    result = _update(processor=_FailingProcessor(fail_from_x))
    rows = _rows_by_id(result)

    assert set(rows) == {"a", "b", "c"}
    for theme_id in failed_ids:
        assert len(rows[theme_id]) == 1
        row = rows[theme_id][0]
        assert _label(row) == Evaluation.TO_CHECK_NO_PREDICTION.value
        assert row["properties"][PREDICTION_SCORE] == -1
        geometry = from_geojson(json.dumps(row["geometry"]))
        assert geometry.equals(INPUT_GEOMETRIES[theme_id])
    assert _label(rows["a"][0]) == Evaluation.NOT_EVALUATED.value

    stats = summarize_grb_actualisation(result)
    assert stats["input_count"] == 3
    assert stats["not_affected"] == 1
    assert stats["affected_unchanged"] == 2 - len(failed_ids)
    assert stats["affected_evaluated"] == len(failed_ids)
    assert stats["input_evaluations"]["to_check_no_prediction"] == len(failed_ids)
    assert sum(stats["input_evaluations"].values()) == stats["input_count"]
