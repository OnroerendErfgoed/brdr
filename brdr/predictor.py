from abc import ABC
from abc import abstractmethod
from typing import List
from typing import Optional
from typing import Union

import numpy as np
from shapely.geometry.base import BaseGeometry

from brdr.constants import PREDICTION_COUNT
from brdr.constants import PREDICTION_SCORE
from brdr.constants import RELEVANT_DISTANCE_DECIMALS
from brdr.constants import STABILITY
from brdr.constants import ZERO_STREAK
from brdr.enums import DiffMetric
from brdr.logger import Logger
from brdr.result import AlignerResult
from brdr.strategy_context import AlignerContext
from brdr.strategy_context import PredictionContext
from brdr.typings import InputId
from brdr.utils.metrics import coverage_ratio
from brdr.utils.metrics import determine_stability
from brdr.utils.metrics import (  # noqa: F401 (re-exported)
    DEFAULT_LINE_STABILITY_TOLERANCE,
)
from brdr.utils.metrics import get_geometry_difference_metrics_from_processresults
from brdr.utils.metrics import line_change_series
from brdr.utils.metrics import resolve_diff_metric


class BasePredictor(ABC):
    """
    Abstract base class for prediction strategies.

    A predictor analyzes process results across a series of relevant distances
    and marks interesting candidate results with prediction metadata.

    `Aligner.predict` calls `predict` with the `Aligner` as ``aligner=``. That
    keyword is a supported extension API: a custom predictor may use the
    members of `brdr.strategy_context.AlignerContext` of it (for example
    ``aligner.process``, ``aligner.thematic_data``, ``aligner.reference_data``
    and ``aligner.diff_metric``).
    """

    def __init__(self, feedback=None):
        self.logger = Logger(feedback)

    @abstractmethod
    def predict(
        self,
        *,
        aligner: AlignerContext,
        relevant_distances: Optional[Union[List[float], np.ndarray]] = None,
        thematic_ids: Optional[List[InputId]] = None,
        diff_metric: Optional[DiffMetric] = None,
        processing_area: BaseGeometry = None,
    ) -> AlignerResult:
        """Execute prediction strategy for the given aligner context."""
        pass


class AlignerPredictor(BasePredictor):
    """
    Default predictor implementation with the original Aligner prediction logic.

    It only uses the members of `PredictionContext` of ``aligner``, so any
    object that has them can stand in for the `Aligner`.
    """

    def predict(
        self,
        *,
        aligner: PredictionContext,
        relevant_distances: Optional[Union[List[float], np.ndarray]] = None,
        thematic_ids: Optional[List[InputId]] = None,
        diff_metric: Optional[DiffMetric] = None,
        processing_area: BaseGeometry = None,
    ) -> AlignerResult:
        if thematic_ids is None:
            thematic_ids = aligner.thematic_data.features.keys()
        if any(
            id_to_predict not in aligner.thematic_data.features.keys()
            for id_to_predict in thematic_ids
        ):
            raise ValueError("not all ids are found in the thematic data")
        if relevant_distances is None:
            relevant_distances = [
                round(k, RELEVANT_DISTANCE_DECIMALS)
                for k in np.arange(0, 310, 10, dtype=int) / 100
            ]
        rd_prediction = list(relevant_distances)
        max_relevant_distance = max(rd_prediction)
        cvg_ratio = coverage_ratio(values=relevant_distances, min_val=0, bin_count=10)
        cvg_ratio_threshold = 0.75
        # cvg_ratio: indication of the rd values can be used to make a brdr_prediction_score. When there is enough coverage of predictions to determine a prediction_score we also add 0 and a long-range value(+1).
        # Otherwise we only add a short-range value (+0.1) to check for stability
        if cvg_ratio > cvg_ratio_threshold:
            rd_prediction.append(round(0, RELEVANT_DISTANCE_DECIMALS))
            rd_prediction.append(
                round(max_relevant_distance + 0.1, RELEVANT_DISTANCE_DECIMALS)
            )
            rd_prediction.append(
                round(max_relevant_distance + 1, RELEVANT_DISTANCE_DECIMALS)
            )
        else:
            rd_prediction.append(
                round(max_relevant_distance + 0.1, RELEVANT_DISTANCE_DECIMALS)
            )
        rd_prediction = list(set(rd_prediction))
        rd_prediction = sorted(rd_prediction)

        # Get aligner_result for all relevant_distances
        aligner_result = aligner.process(
            thematic_ids=thematic_ids,
            relevant_distances=rd_prediction,
            processing_area=processing_area,
        )
        process_results = aligner_result.results

        # Search for predictions
        if diff_metric is None:
            diff_metric = aligner.diff_metric
        # Only REFERENCE_USAGE needs the union of the complete reference layer.
        reference_union = (
            aligner.reference_data.union
            if diff_metric == DiffMetric.REFERENCE_USAGE
            else None
        )
        line_stability_tolerance = aligner.line_stability_tolerance
        for theme_id, process_result in process_results.items():
            geom_thematic = aligner.thematic_data.features.get(theme_id).geometry
            if any(pr is None for pr in process_result.values()):
                # Processing failed for some distance (already logged): no
                # stability can be determined, so no predictions.
                self.logger.feedback_warning(
                    f"No predictions for thematic element {theme_id}: processing "
                    "failed for one or more relevant distances."
                )
                for rd in rd_prediction:
                    if rd not in relevant_distances:
                        process_result.pop(rd, None)
                continue
            outliers = set()
            if (
                resolve_diff_metric(geom_thematic, diff_metric)
                == DiffMetric.LINE_CHANGE_BETWEEN_DISTANCES
            ):
                # Lines: one-off outliers do not break a plateau, but are not
                # stable themselves.
                diffs, outliers = line_change_series(
                    process_result, tolerance=line_stability_tolerance
                )
            else:
                diffs = get_geometry_difference_metrics_from_processresults(
                    process_result,
                    geom_thematic,
                    reference_union,
                    diff_metric=diff_metric,
                    line_stability_tolerance=line_stability_tolerance,
                )
            if len(diffs) != len(rd_prediction):
                self.logger.feedback_warning(
                    f"Number of computed diffs for thematic element {theme_id} does "
                    f"not match the number of relevant distances."
                )
                continue
            diff_values = list(diffs.values())
            dict_stability = determine_stability(rd_prediction, diff_values)
            for rd in outliers:
                if rd in dict_stability:
                    dict_stability[rd][STABILITY] = False
            _drop_trivial_baseline_streak(rd_prediction, dict_stability)
            prediction_count = 0
            predicted_geoms = []
            for rd in rd_prediction:
                if rd not in relevant_distances:
                    del process_results[theme_id][rd]
                    continue

                process_results[theme_id][rd]["properties"][STABILITY] = dict_stability[
                    rd
                ][STABILITY]
                # Keep potential unchanged baseline prediction at rd=0,
                # but skip unchanged results for rd>0 (e.g. guardrail fallbacks).
                if rd > 0:
                    result_diff = process_results[theme_id][rd].get("result_diff")
                    if result_diff is None or result_diff.is_empty:
                        continue
                if dict_stability[rd][ZERO_STREAK] is not None:
                    result_geom = process_results[theme_id][rd].get("result")
                    if result_geom is None or result_geom.is_empty:
                        continue
                    if cvg_ratio > cvg_ratio_threshold:
                        # De-duplication (#70, #485): the same geometry at a
                        # higher rd is not a new prediction (lowest rd wins).
                        if any(
                            _is_same_geometry(result_geom, g) for g in predicted_geoms
                        ):
                            continue
                        predicted_geoms.append(result_geom)
                        prediction_count += 1
                        process_results[theme_id][rd]["properties"][
                            PREDICTION_SCORE
                        ] = dict_stability[rd][ZERO_STREAK][3]
            for process_result in process_results[theme_id].values():
                if PREDICTION_SCORE in process_result["properties"]:
                    process_result["properties"][PREDICTION_COUNT] = prediction_count
        return AlignerResult(process_results)


def _is_same_geometry(geom_a, geom_b, tolerance: float = 1e-6) -> bool:
    """
    True when two geometries are the same within `tolerance`.

    The size of the symmetric difference is measured in the dimension of the
    geometry: area (m2) for polygons, length (m) for lines, otherwise equality.
    """
    if geom_a.geom_type != geom_b.geom_type:
        return False
    diff = geom_a.symmetric_difference(geom_b)
    if geom_a.geom_type in ("Polygon", "MultiPolygon"):
        return diff.area <= tolerance
    if geom_a.geom_type in ("LineString", "MultiLineString"):
        return diff.length <= tolerance
    return diff.is_empty


def _drop_trivial_baseline_streak(rd_prediction, dict_stability) -> None:
    """
    Remove a trivial stable stretch at the start of the series (#374).

    A zero-streak that only spans the first step (e.g. 0.0-0.1) is no evidence
    of a stable result when the geometry keeps changing afterwards and no other
    stable stretch exists: presenting it as a unique prediction would report a
    changing geometry as unchanged. The streak and its stability flag are
    cleared in place.
    """
    if len(rd_prediction) < 3:
        return
    first, second = rd_prediction[0], rd_prediction[1]
    streak = dict_stability[first][ZERO_STREAK]
    if streak is None or streak[1] > second:
        return
    # The series must keep changing after the trivial streak: no other stable
    # rd and no other stable stretch exist.
    for rd in rd_prediction[1:]:
        entry = dict_stability.get(rd)
        if entry is not None and (entry[STABILITY] or entry[ZERO_STREAK] is not None):
            return
    dict_stability[first][ZERO_STREAK] = None
    dict_stability[first][STABILITY] = False


class ConservativeAlignerPredictor(AlignerPredictor):
    """
    Conservative predictor that keeps only high-confidence stable predictions.

    This strategy runs the default prediction logic first, then narrows the
    predicted candidates per thematic feature to reduce ambiguity.
    """

    def __init__(
        self,
        feedback=None,
        *,
        min_prediction_score: float = 60.0,
        score_tolerance_from_best: float = 5.0,
        require_stable: bool = True,
    ):
        super().__init__(feedback=feedback)
        self.min_prediction_score = float(min_prediction_score)
        self.score_tolerance_from_best = float(score_tolerance_from_best)
        self.require_stable = bool(require_stable)

    def predict(
        self,
        *,
        aligner: PredictionContext,
        relevant_distances: Optional[Union[List[float], np.ndarray]] = None,
        thematic_ids: Optional[List[InputId]] = None,
        diff_metric: Optional[DiffMetric] = None,
        processing_area: BaseGeometry = None,
    ) -> AlignerResult:
        result = super().predict(
            aligner=aligner,
            relevant_distances=relevant_distances,
            thematic_ids=thematic_ids,
            diff_metric=diff_metric,
            processing_area=processing_area,
        )
        process_results = result.results

        for _theme_id, rd_results in process_results.items():
            candidates: list[tuple[float, dict, float]] = []
            for rd, process_result in rd_results.items():
                if not process_result:
                    continue
                props = process_result.get("properties", {})
                if PREDICTION_SCORE not in props:
                    continue
                if self.require_stable and not props.get(STABILITY, False):
                    continue
                score = float(props.get(PREDICTION_SCORE, -1))
                candidates.append((rd, process_result, score))

            if not candidates:
                for process_result in rd_results.values():
                    if not process_result:
                        continue
                    props = process_result.get("properties", {})
                    props.pop(PREDICTION_SCORE, None)
                    props.pop(PREDICTION_COUNT, None)
                continue

            best_score = max(score for _, _, score in candidates)
            score_cutoff = max(
                self.min_prediction_score, best_score - self.score_tolerance_from_best
            )
            kept_rds = {
                rd
                for rd, _, score in candidates
                if score >= score_cutoff and score >= self.min_prediction_score
            }
            if not kept_rds:
                # Fallback: keep the single best candidate.
                best_rd = max(candidates, key=lambda item: item[2])[0]
                kept_rds = {best_rd}

            for rd, process_result in rd_results.items():
                if not process_result:
                    continue
                props = process_result.get("properties", {})
                if rd in kept_rds and PREDICTION_SCORE in props:
                    props[PREDICTION_COUNT] = len(kept_rds)
                else:
                    props.pop(PREDICTION_SCORE, None)
                    props.pop(PREDICTION_COUNT, None)

        return result
