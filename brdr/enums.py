from enum import Enum

from brdr import processor_registry as _processor_registry


class OpenDomainStrategy(str, Enum):
    """
    Strategies for thematic areas that are not covered by reference polygons.

    Notes
    -----
    Open-domain behavior is primarily meaningful when polygonal reference
    coverage is available.

    Attributes
    ----------
    EXCLUDE : str
        Exclude open-domain parts from the resulting geometry. A geometry
        (or part of it) outside all reference polygons is dropped, so the result
        can be empty; the Network processor reports it with
        `ProcessRemark.OD_EXCLUDED_OUTSIDE_REFERENCE`.
    AS_IS : str
        Keep open-domain parts unchanged.
    SNAP_INNER_SIDE : str
        Snap open-domain parts to inner reference boundaries.
    SNAP_ALL_SIDE : str
        Snap open-domain parts to both inner and outer sides where applicable.
    SNAP_PREFER_VERTICES : str
        Snap with preference for reference vertices.
    SNAP_PREFER_ENDS_AND_ANGLES : str
        Snap with preference for reference vertices; first ends, then angles, then other vertices.
    SNAP_NO_PREFERENCE : str
        Snap without vertex/edge preference.
    SNAP_ONLY_VERTICES : str
        Restrict snapping targets to reference vertices only.
    """

    EXCLUDE = "EXCLUDE"
    AS_IS = "AS_IS"
    SNAP_INNER_SIDE = "SNAP_INNER_SIDE"
    SNAP_ALL_SIDE = "SNAP_ALL_SIDE"
    SNAP_PREFER_VERTICES = "SNAP_PREFER_VERTICES"
    SNAP_PREFER_ENDS_AND_ANGLES = "SNAP_PREFER_ENDS_AND_ANGLES"
    SNAP_NO_PREFERENCE = "SNAP_NO_PREFERENCE"
    SNAP_ONLY_VERTICES = "SNAP_ONLY_VERTICES"


class AlignerResultType(str, Enum):
    """
    Output format of alignment runs.

    - `PREDICTIONS`: only predicted candidate results
    - `EVALUATED_PREDICTIONS`: evaluated/scored predictions
    - `PROCESSRESULTS`: full result set for all processed distances

    Attributes
    ----------
    PREDICTIONS : str
        Only predicted candidate results.
    EVALUATED_PREDICTIONS : str
        Predictions with evaluation labels and scores.
    PROCESSRESULTS : str
        Complete processing output for all requested distances.
    """

    PREDICTIONS = "predictions"
    EVALUATED_PREDICTIONS = "evaluated_predictions"
    PROCESSRESULTS = "processresults"


class AlignerInputType(str, Enum):
    """
    Role of an input dataset in the aligner pipeline.

    Attributes
    ----------
    THEMATIC : str
        The input dataset that is being aligned.
    REFERENCE : str
        The target dataset used as alignment reference.
    """

    THEMATIC = "thematic"
    REFERENCE = "reference"


class DiffMetric(str, Enum):
    """
    Metrics used to quantify geometric differences.

    Attributes
    ----------
    AREA_CHANGE : str
        Absolute area difference.
    AREA_PERCENTAGE_CHANGE : str
        Relative area difference in percent.
    SYMMETRICAL_AREA_CHANGE : str
        Symmetric-difference area.
    SYMMETRICAL_AREA_PERCENTAGE_CHANGE : str
        Symmetric-difference area in percent.
    LENGTH_CHANGE : str
        Absolute length difference.
    LENGTH_PERCENTAGE_CHANGE : str
        Relative length difference in percent.
    LENGTH_ADDED_AND_REMOVED : str
        Combined added and removed length.
    LENGTH_REMOVED : str
        Removed length only.
    TOTAL_DISTANCE : str
        Total displacement distance.
    REFERENCE_USAGE : str
        Amount of reference geometry used.
    LINE_CHANGE_BETWEEN_DISTANCES : str
        For lines: cumulative length that changes over the relevant
        distances, each result compared with the first result of the current
        stable stretch (changes within `AlignerConfig.line_stability_tolerance`
        and one-off outliers are ignored). Flat stretches mean the aligned line
        stays the same. Default for lines in `predict`/`evaluate`.
    """

    AREA_CHANGE = "AREA_CHANGE"
    AREA_PERCENTAGE_CHANGE = "AREA_PERCENTAGE_CHANGE"
    SYMMETRICAL_AREA_CHANGE = "SYMMETRICAL_AREA_CHANGE"
    SYMMETRICAL_AREA_PERCENTAGE_CHANGE = "SYMMETRICAL_AREA_PERCENTAGE_CHANGE"
    LENGTH_CHANGE = "LENGTH_CHANGE"
    LENGTH_PERCENTAGE_CHANGE = "LENGTH_PERCENTAGE_CHANGE"
    LENGTH_ADDED_AND_REMOVED = "LENGTH_ADDED_AND_REMOVED"
    LENGTH_REMOVED = "LENGTH_REMOVED"
    TOTAL_DISTANCE = "TOTAL_DISTANCE"
    REFERENCE_USAGE = "REFERENCE_USAGE"
    LINE_CHANGE_BETWEEN_DISTANCES = "LINE_CHANGE_BETWEEN_DISTANCES"


class ProcessRemark(str, Enum):
    """
    Processing status remarks for auditing and diagnostics.

    Attributes
    ----------
    RESULT_UNCHANGED : str
        Result equals original geometry within tolerance.
    INPUT_CIRCLE : str
        Circle-like input detected; original geometry returned.
    INVALID_EMPTY_RETURNED : str
        Invalid processor result detected; empty geometry returned.
    CHANGED_AMOUNT_GEOMETRIES : str
        Number of sub-geometries changed.
    MULTIPLE_PREDICTIONS_ORIGINAL_RETURNED : str
        Multiple predictions prevented single choice; original returned.
    NOT_EVALUATED_ORIGINAL_RETURNED : str
        Evaluation not possible; original returned.
    NO_DIRECTED_PATH_ORIGINAL_RETURNED : str
        DirectedNetwork / DirectedAnchor: no directed path through the network
        between the start and end of a line (DirectedAnchor: between two
        matched anchors); original line returned.
    NO_NETWORK_PATH_ORIGINAL_RETURNED : str
        Network (undirected): no path through the network between the start
        and end of a line; original line returned.
    TOPOLOGY_ARC_ORIGINAL_RETURNED : str
        Topology: at least one arc of the feature could not be aligned (no
        usable aligned line: empty or not a line); the original arc is kept
        for it.
    TOPOLOGY_ARC_REVERTED_TO_KEEP_TOPOLOGY : str
        Topology: at least one arc of the feature was aligned, but is
        returned to its original geometry to keep the topology valid (it
        crossed another aligned arc, or caused an invalid or overlapping
        feature). The alignment of the arc itself did not fail.
    ANCHOR_UNMATCHED_ORIGINAL_KEPT : str
        Anchor: at least one anchor of a line had no reference vertex within
        the relevant distance; its original point stays in the result.
    OD_EXCLUDED_OUTSIDE_REFERENCE : str
        `OpenDomainStrategy.EXCLUDE`: (a part of) the geometry lies outside
        the reference polygons and is excluded. When nothing is left, the
        result is an empty geometry.
    DIEUSSAERT_FALLBACK_NETWORK : str
        `AlignerGeometryProcessor`: the Dieussaert processor raised a
        `ValueError` for a polygon and the result comes from the Network
        processor instead.
    """

    RESULT_UNCHANGED = "resulting geometry equal to original geometry"
    INPUT_CIRCLE = "circle detected: original geometry returned"
    INVALID_EMPTY_RETURNED = "invalid processing result: empty geometry returned"
    CHANGED_AMOUNT_GEOMETRIES = (
        "resulting (multi) geometry has different amount of geometries"
    )
    MULTIPLE_PREDICTIONS_ORIGINAL_RETURNED = "MULTIPLE_PREDICTIONS_ORIGINAL_RETURNED"
    NOT_EVALUATED_ORIGINAL_RETURNED = "NOT_EVALUATED_ORIGINAL_RETURNED"
    NO_DIRECTED_PATH_ORIGINAL_RETURNED = (
        "no directed path in the network: original geometry returned"
    )
    NO_NETWORK_PATH_ORIGINAL_RETURNED = (
        "no path in the network: original geometry returned"
    )
    TOPOLOGY_ARC_ORIGINAL_RETURNED = (
        "topology: an arc could not be aligned: original arc kept"
    )
    TOPOLOGY_ARC_REVERTED_TO_KEEP_TOPOLOGY = (
        "topology: an arc was aligned but reverted to its original geometry "
        "to keep the topology valid"
    )
    ANCHOR_UNMATCHED_ORIGINAL_KEPT = (
        "anchor without a reference vertex in reach: original point kept"
    )
    OD_EXCLUDED_OUTSIDE_REFERENCE = (
        "open domain excluded: geometry outside the reference polygons is dropped"
    )
    DIEUSSAERT_FALLBACK_NETWORK = (
        "dieussaert processing failed: result from the network processor"
    )


class Evaluation(str, Enum):
    """
    Classification labels for prediction quality and confidence.

    Attributes
    ----------
    EQUALITY_BY_ID_AND_FULL_REFERENCE : str
        Match by reference identifiers and full-reference condition.
    EQUALITY_BY_ID : str
        Match by reference identifiers.
    EQUALITY_BY_FULL_REFERENCE : str
        Match by full-reference condition.
    PREDICTION_UNIQUE : str
        One unique prediction selected.
    PREDICTION_UNIQUE_AND_FULL_REFERENCE : str
        One unique prediction selected with full-reference condition.
    TO_CHECK_PREDICTION_FULL : str
        Manual check advised; prediction selected with full-reference context.
    TO_CHECK_PREDICTION_MULTI : str
        Manual check advised; multiple prediction candidates.
    TO_CHECK_PREDICTION_MULTI_FULL : str
        Manual check advised; multiple candidates with full-reference context.
    TO_CHECK_ORIGINAL : str
        Manual check advised; keep or inspect original geometry.
    TO_CHECK_NO_PREDICTION : str
        Manual check advised; no suitable prediction found.
    NOT_EVALUATED : str
        No evaluation performed.
    NO_CHANGE : str
        No meaningful change detected.
    """

    EQUALITY_BY_ID_AND_FULL_REFERENCE = "equality_by_id_and_full_reference"
    EQUALITY_BY_ID = "equality_by_id"
    EQUALITY_BY_FULL_REFERENCE = "equality_by_full_reference"
    PREDICTION_UNIQUE = "prediction_unique"
    PREDICTION_UNIQUE_AND_FULL_REFERENCE = "prediction_unique_full"
    TO_CHECK_PREDICTION_FULL = "to_check_prediction_full"
    TO_CHECK_PREDICTION_MULTI = "to_check_prediction_multi"
    TO_CHECK_PREDICTION_MULTI_FULL = "to_check_prediction_multi_full"
    TO_CHECK_ORIGINAL = "to_check_original"
    TO_CHECK_NO_PREDICTION = "to_check_no_prediction"
    NOT_EVALUATED = "not_evaluated"
    NO_CHANGE = "no_change"


# Built from the processor registry with the functional API: real Enum members
# with the same names, values and order as the former hand-written class. The
# registry is a leaf module, so there is no import cycle with `brdr.processor`.
ProcessorID = Enum(
    "ProcessorID",
    _processor_registry.processor_id_members(),
    type=str,
    module=__name__,
    qualname="ProcessorID",
)
ProcessorID.__doc__ = """
Stable identifiers for the built-in processing algorithms.

The members are generated from the processor registry
(`brdr.processor.registry`); the values are persisted in result metadata and
never change. Members: ``DIEUSSAERT``, ``SNAP``, ``NETWORK``, ``ANCHOR``,
``ALIGNER``, ``TOPOLOGY``, ``DIRECTED_NETWORK``, ``DIRECTED_ANCHOR``.
Custom processors added with ``register_processor`` use a plain string id.
"""


class SnapStrategy(str, Enum):
    """
    Priority behavior used during snapping.

    Attributes
    ----------
    ONLY_VERTICES : str
        Snap only to reference vertices.
    PREFER_VERTICES : str
        Prefer vertices over edges, based on relevant distance.
    PREFER_ENDS_AND_ANGLES : str
        Prefer end vertices first, then sharp-angle vertices, then other vertices.
    NO_PREFERENCE : str
        Use nearest valid target without preference.
    """

    ONLY_VERTICES = "only_vertices"
    PREFER_VERTICES = "prefer_vertices"
    PREFER_ENDS_AND_ANGLES = "prefer_ends_and_angles"
    NO_PREFERENCE = "no_preference"


class FullReferenceStrategy(str, Enum):
    """
    How strongly full-reference matches are preferred.

    Attributes
    ----------
    ONLY_FULL_REFERENCE : str
        Keep only full-reference matches.
    PREFER_FULL_REFERENCE : str
        Prefer full-reference matches when available.
    NO_FULL_REFERENCE : str
        Do not prioritize full-reference matches.
    """

    ONLY_FULL_REFERENCE = "only_full_reference"
    PREFER_FULL_REFERENCE = "prefer_full_reference"
    NO_FULL_REFERENCE = "no_full_reference"


class PredictionStrategy(str, Enum):
    """
    How a primary prediction is selected from candidates.

    Attributes
    ----------
    ALL : str
        Keep all prediction candidates.
    BEST : str
        Keep only the best candidate.
    ORIGINAL : str
        Keep the original geometry as final choice.
    """

    ALL = "all"
    BEST = "best"
    ORIGINAL = "original"
