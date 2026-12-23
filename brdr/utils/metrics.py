"""Difference metrics between results and the stability of results over relevant distances."""

import weakref

import numpy as np
from shapely.geometry.base import BaseGeometry

from brdr.logger import get_logger
from brdr.constants import STABILITY
from brdr.constants import ZERO_STREAK
from brdr.enums import DiffMetric
from brdr.geometry.normalize import LocalClipper
from brdr.geometry.operations import buffer_pos
from brdr.geometry.operations import safe_difference
from brdr.geometry.operations import safe_intersection
from brdr.geometry.shapes import total_vertex_distance
from brdr.typings import ProcessResult

log = get_logger(__name__)


def coverage_ratio(values, min_val=0, bin_count=10):
    if len(values) == 0:
        return 0.0
    max_val = max(values)
    if max_val <= 0:
        return 0.0
    bin_size = round((max_val - min_val) / bin_count, 2)
    bins = np.arange(min_val, max_val + bin_size, bin_size)

    # Tel hoeveel bins minstens één waarde bevatten
    bin_counts, _ = np.histogram(values, bins)
    filled_bins = np.count_nonzero(bin_counts)

    total_bins = len(bins) - 1  # histogram geeft n-1 bins
    return filled_bins / total_bins


def determine_stability(x, y):
    """
    Determine the stability and indicators ('zero_streaks') based on the derivative of the difference measurement (y) of a xy-plot

    Args:
        x (numpy.ndarray): The x values of the plot: relevant distances
        y (numpy.ndarray): The y values of the plot: difference measurement

    Returns:
        dict: Per relevant distance a dict with `STABILITY` (bool) and
        `ZERO_STREAK` (None, or the streak info whose last item is the
        prediction score).
    """
    derivative = _numerical_derivative(x, y)
    max_zero_streak_score = x[-1] - x[0]
    start_streak = None
    streak = 0
    write_zero_streak = False
    dict_stability = dict()
    for i in range(1, len(x)):
        dict_stability[x[i - 1]] = dict()
        dict_stability[x[i - 1]][STABILITY] = False
        dict_stability[x[i - 1]][ZERO_STREAK] = None
        if round(derivative[i], 2) == 0:  # noqa
            dict_stability[x[i - 1]][STABILITY] = True
            streak = streak + 1
            if start_streak is None:
                start_streak = x[i - 1]
        elif streak != 0:
            write_zero_streak = True
        if start_streak is not None and (write_zero_streak or len(x) - 1 == i):
            end_streak = x[i - 1]
            if derivative[i] == 0:
                end_streak = x[i]
            score_streak = round(
                (end_streak - start_streak) * 100 / max_zero_streak_score, 2
            )
            center_streak = start_streak + (end_streak - start_streak) / 2

            dict_stability[start_streak][ZERO_STREAK] = (
                start_streak,
                end_streak,
                center_streak,
                score_streak,
            )

            streak = 0
            start_streak = None
            write_zero_streak = False
            log.debug("end_streak")

    return dict_stability


def _numerical_derivative(x, y):
    """
    Calculate the numerical derivative of a graph.

    Parameters:
      x (numpy.ndarray): The x values of the graph.
      y (numpy.ndarray): The y values of the graph.

    Returns:
      numpy.ndarray: The derivative of y with respect to x.
    """

    dx = np.diff(x)
    dy = np.diff(y)
    derivative = dy / dx
    derivative = np.insert(derivative, 0, 0)
    # derivative = np.append(derivative, 0)

    return derivative


DEFAULT_LINE_STABILITY_TOLERANCE = 0.5


# Metrics that are meaningful for line geometries; others (area-based) are
# replaced by LINE_CHANGE_BETWEEN_DISTANCES for lines.
_LINE_METRICS = {
    DiffMetric.LENGTH_CHANGE,
    DiffMetric.LENGTH_PERCENTAGE_CHANGE,
    DiffMetric.LENGTH_ADDED_AND_REMOVED,
    DiffMetric.LENGTH_REMOVED,
    DiffMetric.LINE_CHANGE_BETWEEN_DISTANCES,
}


def _line_change(geom_a, geom_b, tolerance: float) -> float:
    """Length of each line outside the `tolerance` buffer of the other, summed."""
    empty_a = geom_a is None or geom_a.is_empty
    empty_b = geom_b is None or geom_b.is_empty
    if empty_a and empty_b:
        return 0.0
    if empty_a or empty_b:
        return (0.0 if empty_a else geom_a.length) + (0.0 if empty_b else geom_b.length)
    return (
        safe_difference(geom_a, buffer_pos(geom_b, tolerance)).length
        + safe_difference(geom_b, buffer_pos(geom_a, tolerance)).length
    )


def line_change_between_distances(
    dict_processresult: dict[float, ProcessResult],
    tolerance: float = DEFAULT_LINE_STABILITY_TOLERANCE,
) -> dict[float, float]:
    """
    Series of `line_change_series` without the outliers; see there.
    """
    return line_change_series(dict_processresult, tolerance)[0]


def line_change_series(
    dict_processresult: dict[float, ProcessResult],
    tolerance: float = DEFAULT_LINE_STABILITY_TOLERANCE,
) -> tuple[dict[float, float], set[float]]:
    """
    Cumulative change of the result line over increasing relevant distances.

    The network-based alignment of a line gives slightly different geometries
    for every relevant distance (clip points and connectors depend on it), even
    when it follows the same route. Comparing every result with the original
    (with a 1 cm tolerance) therefore hardly ever gives equal values, so few
    stable stretches are found. This measure compares the results with each
    other instead: each result is compared with the first result of the current
    stable stretch (the anchor), as the length of each line outside the
    `tolerance` buffer of the other. While that stays below 0.1 the value stays
    flat; otherwise the change is added and the result becomes the new anchor.
    Comparing with the anchor (not with the previous result) also catches
    gradual drift, e.g. an end point that moves a little with every distance.

    `tolerance` is a distance between geometries, not a step in relevant
    distance: a stretch stays stable for as long as the line stays within
    `tolerance` of its anchor.

    One-off outliers are ignored: a result that deviates from the anchor while
    the result of the next relevant distance is back within `tolerance` of it
    (e.g. a single distance where no network path was found and the input was
    returned) does not end the stretch. Two or more deviating results in a row
    count as a real change. The outliers are returned separately, so they can
    be marked as not stable themselves.

    Returns
    -------
    tuple
        ``(diffs, outliers)``: the cumulative change per relevant distance and
        the set of relevant distances that were ignored as one-off outliers.
    """
    distances = sorted(dict_processresult)
    outliers = set()
    results = [(dict_processresult.get(d) or {}).get("result") for d in distances]
    diffs = {}
    cumulative = 0.0
    anchor = results[0] if results else None
    for i, rel_dist in enumerate(distances):
        if i > 0:
            change = round(_line_change(anchor, results[i], tolerance), 1)
            if change > 0:
                is_outlier = (
                    i + 1 < len(results)
                    and round(_line_change(anchor, results[i + 1], tolerance), 1) == 0
                )
                if is_outlier:
                    outliers.add(rel_dist)
                else:
                    cumulative = round(cumulative + change, 1)
                    anchor = results[i]
        diffs[rel_dist] = cumulative
    return diffs, outliers


def resolve_diff_metric(
    geom_thematic: BaseGeometry, diff_metric: DiffMetric
) -> DiffMetric:
    """
    The metric actually used for `geom_thematic`: lines use
    LINE_CHANGE_BETWEEN_DISTANCES unless a length metric is given, points always
    use TOTAL_DISTANCE, and LINE_CHANGE_BETWEEN_DISTANCES on polygons falls back
    to SYMMETRICAL_AREA_CHANGE.
    """
    if geom_thematic.geom_type in ("LineString", "MultiLineString"):
        if diff_metric not in _LINE_METRICS:
            return DiffMetric.LINE_CHANGE_BETWEEN_DISTANCES
        return diff_metric
    if geom_thematic.geom_type in ("Point", "MultiPoint"):
        return DiffMetric.TOTAL_DISTANCE
    if diff_metric == DiffMetric.LINE_CHANGE_BETWEEN_DISTANCES:
        return DiffMetric.SYMMETRICAL_AREA_CHANGE
    return diff_metric


# (weak reference to the reference union, LocalClipper of its 0.01 m
# buffer): the last one used. One tuple assignment keeps it consistent when
# threads share it; it is dropped when the union is garbage collected.
_REFERENCE_UNION_BUFFER_CACHE = None


def _clear_reference_union_buffer_cache(union_ref):
    global _REFERENCE_UNION_BUFFER_CACHE
    cached = _REFERENCE_UNION_BUFFER_CACHE
    if cached is not None and cached[0] is union_ref:
        _REFERENCE_UNION_BUFFER_CACHE = None


def _buffered_reference_union(reference_union) -> LocalClipper:
    """
    The 0.01 m buffer of a reference union, for `DiffMetric.REFERENCE_USAGE`.

    Computed once per union (by identity) instead of once per feature and
    distance, and cut into local pieces, so that intersecting it with one
    result does not cost time proportional to the whole reference layer.
    """
    global _REFERENCE_UNION_BUFFER_CACHE
    cached = _REFERENCE_UNION_BUFFER_CACHE
    if cached is not None and cached[0]() is reference_union:
        return cached[1]
    clipper = LocalClipper(buffer_pos(reference_union, 0.01))
    union_ref = weakref.ref(reference_union, _clear_reference_union_buffer_cache)
    _REFERENCE_UNION_BUFFER_CACHE = (union_ref, clipper)
    return clipper


def get_geometry_difference_metrics_from_processresults(
    dict_processresult: dict[float, ProcessResult],
    geom_thematic: BaseGeometry,
    reference_union: BaseGeometry,
    diff_metric: DiffMetric = DiffMetric.SYMMETRICAL_AREA_CHANGE,
    line_stability_tolerance: float = DEFAULT_LINE_STABILITY_TOLERANCE,
):
    """
    Calculates the difference metric of one thematic geometry for each
    relevant distance of a series.

    Parameters
    ----------
    dict_processresult : dict
        The `ProcessResult` per relevant distance (a failed result may be None).
    geom_thematic : BaseGeometry
        The original thematic geometry.
    reference_union : BaseGeometry
        Union of the reference geometries (only used for
        `DiffMetric.REFERENCE_USAGE`).
    diff_metric : DiffMetric, default DiffMetric.SYMMETRICAL_AREA_CHANGE
        The metric to use. Lines use `DiffMetric.LINE_CHANGE_BETWEEN_DISTANCES`
        unless a length metric is given; points always use
        `DiffMetric.TOTAL_DISTANCE`.
    line_stability_tolerance : float, default 0.5
        Tolerance (m) for `DiffMetric.LINE_CHANGE_BETWEEN_DISTANCES`.

    Returns
    -------
    dict
        The metric value per relevant distance.
    """
    diff_metric = resolve_diff_metric(geom_thematic, diff_metric)
    if diff_metric == DiffMetric.LINE_CHANGE_BETWEEN_DISTANCES:
        return line_change_between_distances(
            dict_processresult, tolerance=line_stability_tolerance
        )

    diffs = {}
    for rel_dist in dict_processresult:
        processresult = dict_processresult.get(rel_dist) or {}
        diff = get_geometry_difference_metrics_from_processresult(
            processresult, geom_thematic, reference_union, diff_metric
        )
        diffs[rel_dist] = diff
    return diffs


def get_geometry_difference_metrics_from_processresult(
    processresult, geom_thematic, reference_union, diff_metric
):
    result = processresult.get("result")
    result_diff = processresult.get("result_diff")
    result_diff_min = processresult.get("result_diff_min")
    result_diff_plus = processresult.get("result_diff_plus")
    diff = 0
    original = geom_thematic
    if result_diff is None or result_diff.is_empty or result is None or result.is_empty:
        diff = 0
    elif diff_metric == DiffMetric.SYMMETRICAL_AREA_CHANGE:
        diff = result_diff.area
    elif diff_metric == DiffMetric.SYMMETRICAL_AREA_PERCENTAGE_CHANGE:
        diff = result_diff.area
        if original.area != 0:
            diff = diff * 100 / original.area
    elif diff_metric == DiffMetric.AREA_CHANGE:
        diff = result.area - original.area
    elif diff_metric == DiffMetric.AREA_PERCENTAGE_CHANGE:
        diff = result.area - original.area
        if original.area != 0:
            diff = diff * 100 / original.area
    elif diff_metric == DiffMetric.LENGTH_CHANGE:
        diff = result.length - original.length
    elif diff_metric == DiffMetric.LENGTH_PERCENTAGE_CHANGE:
        diff = result.length - original.length
        if original.length != 0:
            diff = diff * 100 / original.length
    elif diff_metric == DiffMetric.LENGTH_REMOVED:
        if result_diff_min is not None and not result_diff_min.is_empty:
            diff = result_diff_min.length
    elif diff_metric == DiffMetric.LENGTH_ADDED_AND_REMOVED:
        if result_diff_min is not None and not result_diff_min.is_empty:
            diff_min = result_diff_min.length
        else:
            diff_min = 0
        if result_diff_plus is not None and not result_diff_plus.is_empty:
            diff_plus = result_diff_plus.length
        else:
            diff_plus = 0
        diff = diff_plus + diff_min
    elif diff_metric == DiffMetric.REFERENCE_USAGE:
        if not reference_union is None and not reference_union.is_empty:
            reference_union_buffer = _buffered_reference_union(reference_union)
            result_buffer = buffer_pos(result, 0.01)
            reference_usage_geom = safe_intersection(
                result_buffer, reference_union_buffer.local(result_buffer)
            )
        else:
            reference_usage_geom = None
        if reference_usage_geom is not None and not reference_usage_geom.is_empty:
            diff = reference_usage_geom.area
        else:
            diff = 0
    elif diff_metric == DiffMetric.TOTAL_DISTANCE:
        diff = total_vertex_distance(original, result, bidirectional=False)

    # round, so the detected changes are within 10cm, 10cm² or 0.1%
    diff = round(abs(diff), 1)
    return diff
