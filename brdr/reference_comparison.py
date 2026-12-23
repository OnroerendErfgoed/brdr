"""
Comparison of a geometry with reference data (pure functions, no Aligner).

`compare_to_reference` builds the observation dictionary of a geometry
(coverage per reference feature and the area not covered by the reference, "OD").
`get_difference_metrics_for_thematic_data` computes difference metrics for
series of process results. Both are used by `Aligner` (thin delegates) and by
the descriptor.
"""

from datetime import datetime
from typing import Any
from typing import Dict
from typing import Optional

from shapely import GeometryCollection
from shapely import to_geojson
from shapely.geometry.base import BaseGeometry

from brdr import __version__
from brdr.constants import DATE_FORMAT
from brdr.constants import LAST_VERSION_DATE
from brdr.constants import VERSION_DATE
from brdr.enums import DiffMetric
from brdr.feature_data import AlignerFeatureCollection
from brdr.geometry.operations import buffer_neg
from brdr.geometry.operations import buffer_pos
from brdr.geometry.validity import ensure_valid
from brdr.geometry.operations import safe_difference
from brdr.geometry.operations import safe_intersection
from brdr.geometry.operations import safe_unary_union
from brdr.typings import InputId
from brdr.typings import ProcessResult
from brdr.utils.metrics import get_geometry_difference_metrics_from_processresults


def _count_points(geom: BaseGeometry) -> float:
    if geom is None or geom.is_empty:
        return 0.0
    if geom.geom_type == "Point":
        return 1.0
    if geom.geom_type == "MultiPoint":
        return float(len(geom.geoms))
    if geom.geom_type == "GeometryCollection":
        return float(sum(_count_points(g) for g in geom.geoms))
    return 0.0


def _measure_type_for_geom(geom: BaseGeometry) -> str:
    if geom.geom_type in {"Point", "MultiPoint"}:
        return "count"
    if geom.geom_type in {"LineString", "LinearRing", "MultiLineString"}:
        return "length"
    return "area"


def _reference_metric_for_pair(
    thematic_geom: BaseGeometry,
    reference_geom: BaseGeometry,
    intersection_geom: BaseGeometry,
) -> tuple[str, float, float]:
    thematic_type = _measure_type_for_geom(thematic_geom)
    reference_type = _measure_type_for_geom(reference_geom)

    # Polygon thematic geometry:
    # - polygon refs: area overlap over reference area (existing behavior)
    # - line refs: boundary coverage length over reference length
    # - point refs: intersecting points over reference point count
    if thematic_type == "area":
        if reference_type == "area":
            return (
                "area",
                float(intersection_geom.area),
                float(reference_geom.area),
            )
        if reference_type == "length":
            return (
                "length",
                float(intersection_geom.length),
                float(reference_geom.length),
            )
        return (
            "count",
            _count_points(intersection_geom),
            _count_points(reference_geom),
        )

    # Line thematic geometry:
    # - line/area refs: overlapping line length over thematic length
    # - point refs: touched reference points over reference point count
    if thematic_type == "length":
        if reference_type == "count":
            return (
                "count",
                _count_points(intersection_geom),
                _count_points(reference_geom),
            )
        return (
            "length",
            float(intersection_geom.length),
            float(thematic_geom.length),
        )

    # Point thematic geometry:
    # - always point counts over thematic point count
    return (
        "count",
        _count_points(intersection_geom),
        _count_points(thematic_geom),
    )


def _measure_value(geom: BaseGeometry, measure_type: str) -> float:
    if geom is None or geom.is_empty:
        return 0.0
    if measure_type == "count":
        return _count_points(geom)
    if measure_type == "length":
        return float(geom.length)
    return float(geom.area)


def _new_observation(
    geometry: BaseGeometry,
    reference_data: AlignerFeatureCollection,
    measure_type: str,
) -> Dict[str, Any]:
    return {
        "alignment_date": datetime.now().strftime(DATE_FORMAT),
        "brdr_version": str(__version__),
        "reference_source": reference_data.source,
        "full": True,
        "area": round(geometry.area, 2),
        "length": round(geometry.length, 2),
        "count": round(_count_points(geometry), 2),
        "measure_type": measure_type,
        "reference_features": {},
        "reference_od": None,
    }


def _describe_reference_feature(
    geometry: BaseGeometry,
    key_ref: Any,
    geom_reference: BaseGeometry,
    geom_intersection: BaseGeometry,
    reference_data: AlignerFeatureCollection,
    measure_type: str,
    with_geom: bool,
) -> Optional[tuple[Dict[str, Any], bool, Optional[datetime]]]:
    """
    Describe the coverage of one reference feature.

    Returns None when the coverage is negligible, otherwise a tuple of
    (feature description, is_full, version date of the reference feature).
    """
    (
        feature_measure_type,
        intersection_measure,
        denominator,
    ) = _reference_metric_for_pair(
        thematic_geom=geometry,
        reference_geom=geom_reference,
        intersection_geom=geom_intersection,
    )
    if denominator > 0:
        perc = round(intersection_measure * 100 / denominator, 2)
    else:
        perc = 0
    if perc < 0.01:
        return None

    geom = None
    version_date = None
    # Add a last_version_date if available in properties
    reference_feature = reference_data.features.get(key_ref)
    if reference_feature is not None and VERSION_DATE in reference_feature.properties:
        str_version_date = reference_feature.properties[VERSION_DATE]
        version_date = datetime.strptime(str_version_date, DATE_FORMAT)

    if perc > 99.99:
        full = True
        area = round(
            (geom_reference.area if measure_type == "area" else geom_intersection.area),
            2,
        )
        perc = 100
        if with_geom:
            geom = geom_reference
    else:
        full = False
        area = round(geom_intersection.area, 2)
        if with_geom:
            geom = geom_intersection

    description = {
        "full": full,
        "area": area,
        "measure_type": feature_measure_type,
        feature_measure_type: round(intersection_measure, 2),
        "percentage": perc,
        "de9im": geometry.relate(geom_reference),
    }
    if version_date is not None:
        description[VERSION_DATE] = version_date.strftime(DATE_FORMAT)
    if with_geom:
        description["geometry"] = to_geojson(geom)
    return description, full, version_date


def _add_reference_od(
    dict_observation: Dict[str, Any],
    geometry: BaseGeometry,
    intersected: list,
    measure_type: str,
    correction_distance: float,
    mitre_limit: float,
    with_geom: bool,
) -> None:
    """Add the part of `geometry` not covered by the reference ("OD")."""
    if intersected:
        intersected_union = safe_unary_union(intersected)
    else:
        intersected_union = GeometryCollection()
    if measure_type == "area":
        geom_od = buffer_pos(
            buffer_neg(
                safe_difference(geometry, intersected_union),
                correction_distance,
                mitre_limit=mitre_limit,
            ),
            correction_distance,
            mitre_limit=mitre_limit,
        )
    else:
        geom_od = safe_difference(geometry, intersected_union)
    if geom_od is None:
        return
    area_od = round(geom_od.area, 2)
    metric_od = round(_measure_value(geom_od, measure_type), 2)
    if area_od > 0 or metric_od > 0:
        dict_observation["reference_od"] = {"area": area_od}
        if measure_type != "area":
            dict_observation["reference_od"][measure_type] = metric_od
        if with_geom:
            dict_observation["reference_od"]["geometry"] = to_geojson(geom_od)
    if measure_type != "area":
        dict_observation["full"] = metric_od == 0 and bool(
            dict_observation["reference_features"]
        )


def compare_to_reference(
    geometry: BaseGeometry,
    reference_data: AlignerFeatureCollection,
    correction_distance: float,
    mitre_limit: float,
    with_geom: bool = False,
    logger=None,
) -> Dict[str, Any]:
    """
    Calculate observation-related information of a geometry against reference data.

    Determines how much of the input geometry is covered by reference features and
    which reference features are involved. Also detects the "OD" area: the part
    of the geometry that is not covered by any reference feature.

    Parameters
    ----------
    geometry : BaseGeometry
        The geometry to analyse.
    reference_data : AlignerFeatureCollection
        The reference features (with spatial index).
    correction_distance : float
        Distance used to filter insignificant slivers from the OD area.
    mitre_limit : float
        Mitre limit used for the buffers of the OD calculation.
    with_geom : bool, optional
        If True, include the GeoJSON of each intersection and of the OD area.
    logger : Logger, optional
        If given, the observation is written to its debug feedback.

    Returns
    -------
    Dict[str, Any]
        The observation dictionary, see `Aligner.compare_to_reference`.
    """
    measure_type = _measure_type_for_geom(geometry)
    dict_observation = _new_observation(geometry, reference_data, measure_type)

    full_total = True
    last_version_date = None
    # The intersects test is done by the tree query (with a temporary
    # prepared geometry). Never prepare `geometry` itself: it can be the
    # input geometry, shared with the threads of the other distances.
    ref_intersections = reference_data.items.take(
        reference_data.tree.query(geometry, predicate="intersects")
    ).tolist()
    intersected = []
    for key_ref in ref_intersections:
        geom_reference = reference_data[key_ref].geometry
        geom_intersection = ensure_valid(safe_intersection(geometry, geom_reference))
        if geom_intersection is None or geom_intersection.is_empty:
            continue
        intersected.append(geom_intersection)

        described = _describe_reference_feature(
            geometry,
            key_ref,
            geom_reference,
            geom_intersection,
            reference_data,
            measure_type,
            with_geom,
        )
        if described is None:
            continue
        description, full, version_date = described
        if version_date is not None and (
            last_version_date is None or version_date > last_version_date
        ):
            last_version_date = version_date
        if not full:
            full_total = False
        dict_observation["reference_features"][key_ref] = description

    dict_observation["full"] = full_total
    if last_version_date is not None:
        dict_observation[LAST_VERSION_DATE] = last_version_date.strftime(DATE_FORMAT)
    _add_reference_od(
        dict_observation,
        geometry,
        intersected,
        measure_type,
        correction_distance,
        mitre_limit,
        with_geom,
    )
    if logger is not None:
        logger.feedback_debug(str(dict_observation))
    return dict_observation


def get_difference_metrics_for_thematic_data(
    dict_processresults: Dict[InputId, Dict[float, Optional[ProcessResult]]],
    thematic_data: AlignerFeatureCollection,
    reference_data: AlignerFeatureCollection,
    diff_metric: DiffMetric,
    line_stability_tolerance: float,
) -> Dict[InputId, Dict[float, float]]:
    """
    Calculate difference metrics for thematic features across a series of distances.

    Compares the result geometry of each distance with the original thematic
    geometry. Only `DiffMetric.REFERENCE_USAGE` also uses the union of the
    reference data.

    Parameters
    ----------
    dict_processresults : Dict[InputId, Dict[float, Optional[ProcessResult]]]
        Thematic ids mapped to their process results per relevant distance.
    thematic_data : AlignerFeatureCollection
        The original thematic geometries. Ids that are missing are skipped.
    reference_data : AlignerFeatureCollection
        The reference features.
    diff_metric : DiffMetric
        The metric used to quantify the geometric change.
    line_stability_tolerance : float
        Tolerance used for the stability of line geometries.

    Returns
    -------
    Dict[InputId, Dict[float, float]]
        Per thematic id, the metric value per distance.
    """
    diffs = {}
    # Only REFERENCE_USAGE needs the union of the complete reference layer.
    reference_union = (
        reference_data.union if diff_metric == DiffMetric.REFERENCE_USAGE else None
    )
    for key, dict_processresult in dict_processresults.items():
        feat = thematic_data.features.get(key)
        if feat is None:
            continue
        diffs[key] = get_geometry_difference_metrics_from_processresults(
            dict_processresult=dict_processresult,
            geom_thematic=feat.geometry,
            reference_union=reference_union,
            diff_metric=diff_metric,
            line_stability_tolerance=line_stability_tolerance,
        )
    return diffs
