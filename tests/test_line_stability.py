"""Stability/prediction for lines: LINE_CHANGE_BETWEEN_DISTANCES."""

import math

import numpy as np
import pytest
import shapely
from shapely.geometry import LineString, Polygon, box

from brdr.aligner import Aligner
from brdr.configs import AlignerConfig, ProcessorConfig
from brdr.constants import PREDICTION_SCORE, STABILITY
from brdr.enums import DiffMetric
from brdr.loader import DictLoader
from brdr.processor import NetworkGeometryProcessor
from brdr.utils import (
    determine_stability,
    get_geometry_difference_metrics_from_processresults,
    line_change_between_distances,
)

ORIGINAL = LineString([(0, 0.8), (50, 0.9), (100, 0.7)])
TARGET = LineString([(0, 0), (100, 0)])


def _wobbly_target(rd):
    """Same route as TARGET with sub-tolerance variations depending on rd."""
    offset = 0.05 * math.sin(rd * 7)
    return LineString([(0, offset), (50, -offset), (100 + 0.03 * rd, offset)])


def _results(distances):
    out = {}
    for rd in distances:
        result = ORIGINAL if rd < 1 else _wobbly_target(rd)
        out[rd] = {"result": result}
    return out


def test_same_route_with_small_variations_is_flat():
    distances = [round(x, 1) for x in np.arange(1, 3.05, 0.1)]
    diffs = line_change_between_distances(_results(distances), tolerance=0.5)
    assert set(diffs.values()) == {0.0}


def test_route_change_is_a_step():
    distances = [0.0, 0.5, 1.0, 1.5]
    diffs = line_change_between_distances(_results(distances), tolerance=0.5)
    assert diffs[0.0] == diffs[0.5] == 0.0
    # ORIGINAL (0.7-0.9 m away) -> TARGET: both lines fully outside the
    # 0.5 m buffer of the other.
    assert diffs[1.0] == pytest.approx(ORIGINAL.length + TARGET.length, abs=0.5)
    assert diffs[1.5] == diffs[1.0]


def test_gradual_drift_is_not_hidden():
    """An end point creeping 0.1 m per step stays below the tolerance per step,
    but not compared with the start of the stable stretch."""
    results = {
        round(i / 10, 1): {"result": LineString([(0, 0), (100 + i * 0.1, 0)])}
        for i in range(31)
    }
    diffs = line_change_between_distances(results, tolerance=0.5)
    assert diffs[0.0] == diffs[0.5] == 0.0
    assert diffs[3.0] > diffs[1.0] > 0


def test_one_off_outliers_are_ignored():
    """A single distance with a deviating result (e.g. a fallback to the input
    line, or no result) does not break the stable stretch."""
    distances = [round(x, 1) for x in np.arange(1, 2.05, 0.1)]
    results = _results(distances)
    results[1.5] = {"result": ORIGINAL}
    results[1.8] = {"result": None}
    diffs = line_change_between_distances(results, tolerance=0.5)
    assert set(diffs.values()) == {0.0}


def test_two_deviating_results_in_a_row_are_a_change():
    distances = [round(x, 1) for x in np.arange(1, 2.05, 0.1)]
    results = _results(distances)
    results[1.5] = {"result": ORIGINAL}
    results[1.6] = {"result": ORIGINAL}
    diffs = line_change_between_distances(results, tolerance=0.5)
    assert diffs[1.4] == 0.0
    assert diffs[1.5] > 0
    assert diffs[1.7] > diffs[1.6] == diffs[1.5]


def test_empty_results_count_as_change():
    results = {0: {"result": TARGET}, 1: {"result": None}, 2: {"result": None}}
    diffs = line_change_between_distances(results)
    assert diffs == {0: 0.0, 1: 100.0, 2: 100.0}


def test_lines_use_line_change_unless_a_length_metric_is_given():
    results = {
        rd: {**r, "result_diff": TARGET, "result_diff_plus": TARGET}
        for rd, r in _results([0.0, 1.0, 2.0]).items()
    }
    default = get_geometry_difference_metrics_from_processresults(
        results, ORIGINAL, None, DiffMetric.SYMMETRICAL_AREA_CHANGE
    )
    assert default == line_change_between_distances(results)
    explicit = get_geometry_difference_metrics_from_processresults(
        results, ORIGINAL, None, DiffMetric.LENGTH_ADDED_AND_REMOVED
    )
    assert set(explicit.values()) == {100.0}


def test_line_metric_on_polygons_falls_back_to_area():
    square = Polygon([(0, 0), (10, 0), (10, 10), (0, 10)])
    results = {1: {"result": square, "result_diff": box(0, 0, 2, 2)}}
    diffs = get_geometry_difference_metrics_from_processresults(
        results, square, None, DiffMetric.LINE_CHANGE_BETWEEN_DISTANCES
    )
    assert diffs == {1: 4.0}


def test_wobbly_results_give_one_long_stable_stretch():
    distances = [round(x, 1) for x in np.arange(0, 3.05, 0.1)]
    diffs = line_change_between_distances(_results(distances))
    stability = determine_stability(distances, list(diffs.values()))
    streaks = [
        s["brdr_zero_streak"] for s in stability.values() if s["brdr_zero_streak"]
    ]
    # rd 0-0.9 (original) and rd 1.0-3.0 (aligned): two plateaus, no breaks.
    assert [(s[0], s[1]) for s in streaks] == [(0.0, 0.9), (1.0, 3.0)]


def test_predict_lines_with_network_processor():
    reference = {
        f"r{i}_{j}": box(i * 20, j * 20, i * 20 + 20, j * 20 + 20)
        for i in range(6)
        for j in range(3)
    }
    rng = np.random.default_rng(1)
    line = LineString(
        [
            (x, 20.8 + 0.25 * math.sin(x / 3) + rng.uniform(-0.15, 0.15))
            for x in np.arange(2, 118, 2.0)
        ]
    )
    aligner = Aligner(
        crs="EPSG:31370",
        config=AlignerConfig(),
        processor=NetworkGeometryProcessor(ProcessorConfig()),
    )
    aligner.load_thematic_data(DictLoader({"line": line}))
    aligner.load_reference_data(DictLoader(reference))
    results = aligner.predict().results["line"]
    predictions = {
        rd: r for rd, r in results.items() if PREDICTION_SCORE in r["properties"]
    }
    on_boundary = [
        rd
        for rd, r in predictions.items()
        if r["properties"][STABILITY]
        and shapely.hausdorff_distance(
            r["result"],
            LineString([(0, 20), (120, 20)]).intersection(
                r["result"].envelope.buffer(0.01)
            ),
        )
        < 0.05
    ]
    # A stable prediction that follows the parcel boundary y=20.
    assert on_boundary


class _ResultWrap:
    def __init__(self, results):
        self.results = results


class _LineAligner:
    """Minimal aligner for AlignerPredictor: per-distance results from a function."""

    def __init__(self, result_for):
        feature = type("F", (), {"geometry": ORIGINAL})()
        self.thematic_data = type("T", (), {"features": {"line": feature}})()
        self.reference_data = type("R", (), {"union": None})()
        self.diff_metric = DiffMetric.SYMMETRICAL_AREA_CHANGE
        self.line_stability_tolerance = 0.5
        self._result_for = result_for

    def process(self, thematic_ids=None, relevant_distances=None, processing_area=None):
        return _ResultWrap(
            {
                "line": {
                    rd: {
                        "result": self._result_for(rd),
                        "result_diff": TARGET,
                        "properties": {},
                    }
                    for rd in relevant_distances
                }
            }
        )


def test_predict_marks_one_off_outlier_as_not_stable():
    from brdr.predictor import AlignerPredictor

    aligner = _LineAligner(lambda rd: ORIGINAL if rd == 1.5 else _wobbly_target(rd))
    distances = [round(x, 1) for x in np.arange(1, 2.05, 0.1)]
    results = (
        AlignerPredictor()
        .predict(aligner=aligner, relevant_distances=distances)
        .results["line"]
    )
    # The outlier does not break the plateau for its neighbours...
    assert results[1.4]["properties"][STABILITY]
    assert results[1.6]["properties"][STABILITY]
    # ...but is not stable itself.
    assert results[1.5]["properties"][STABILITY] is False


@pytest.mark.parametrize(
    "result_at_2, expected", [(ORIGINAL, False), (_wobbly_target(2.0), True)]
)
def test_predict_single_distance(result_at_2, expected):
    """One relevant distance (the predictor adds 2.1 to check stability): a
    deviating result at 2.0 is never marked stable."""
    from brdr.predictor import AlignerPredictor

    aligner = _LineAligner(lambda rd: result_at_2 if rd == 2.0 else _wobbly_target(rd))
    results = (
        AlignerPredictor()
        .predict(aligner=aligner, relevant_distances=[2.0])
        .results["line"]
    )
    assert results[2.0]["properties"][STABILITY] is expected
