"""General helpers: process results, observations, deprecation and optional dependencies."""

import hashlib
import uuid
import warnings
from datetime import datetime

from shapely import GeometryCollection
from shapely import make_valid
from shapely import node
from shapely import polygonize
from shapely.geometry.base import BaseGeometry

from brdr.logger import get_logger
from brdr.geometry_utils import buffer_neg
from brdr.geometry_utils import ensure_valid_output
from brdr.geometry_utils import safe_unary_union
from brdr.typings import ProcessResult

log = get_logger(__name__)


def local_timestamp() -> str:
    """Return the current local time as a timezone-aware ISO 8601 timestamp.

    Use this for every date+time value brdr creates itself (e.g. the
    ``result_time`` of the provenance metadata), so the value always carries
    an offset. Date-only values keep using ``brdr.constants.DATE_FORMAT``.

    Returns
    -------
    str
        The current local time of the machine running brdr, with second
        precision and the UTC offset in effect at that moment (daylight
        saving included), e.g. ``"2026-12-18T10:30:00+01:00"``. The value is
        unambiguous on any machine or server, is a valid ``xsd:dateTime`` and
        is readable with ``datetime.fromisoformat``.
    """
    return datetime.now().astimezone().isoformat(timespec="seconds")


class MissingIdError(KeyError, ValueError):
    """The input has no (or not the given) feature identifier.

    A KeyError for backwards compatibility and a ValueError because it is an
    input problem; the message is shown as is (KeyError would quote it).
    """

    def __str__(self) -> str:
        return str(self.args[0]) if self.args else ""


def deep_merge(dict_a, dict_b):
    for key, value in dict_b.items():
        if key in dict_a and isinstance(dict_a[key], dict) and isinstance(value, dict):
            deep_merge(dict_a[key], value)
        else:
            dict_a[key] = value
    return dict_a


def flatten_iter(lst):
    while any(isinstance(i, list) for i in lst):
        lst = [
            item
            for sublist in lst
            for item in (sublist if isinstance(sublist, list) else [sublist])
        ]
    return lst


def polygonize_reference_data(dict_ref):
    """
    Create a new dictionary with non-overlapping polygons based on a reference data dictionary.

    Args:
        dict_ref (dict): Dictionary of reference geometries.

    Returns:
        dict: Dictionary of non-overlapping polygons.
    """
    arr_ref = []
    for key in dict_ref:
        arr_ref.append((make_valid(dict_ref[key])))
    arr_ref = node(GeometryCollection(arr_ref))
    polygonized = polygonize(arr_ref.geoms)
    dict_ref = {}
    i = 0
    for g in polygonized.geoms:
        if str(g.geom_type) in ["Polygon", "MultiPolygon"]:
            i = i + 1
            key = str(i)  # unique keys will be added (reference_id is lost)
            dict_ref[key] = make_valid(g)
        else:
            log.warning("geom excluded: " + str(g))
    return dict_ref


#: Every deprecated API: (deprecated since, removed in). The single place
#: of the removal schedule; a test fails once a removal is due.
DEPRECATIONS = {
    "brdr.aligner._get_metadata_observations_from_process_result()": (
        "0.17.1",
        "0.20.0",
    ),
    "brdr.aligner._reverse_metadata_observations_to_brdr_observation()": (
        "0.17.1",
        "0.20.0",
    ),
    "AlignerFeatureCollection.to_geojson()": ("0.18.0", "0.20.0"),
    "AlignerFeatureCollection.to_geodataframe()": ("0.18.0", "0.20.0"),
    "AlignerResult.get_results_as_geojson()": ("0.18.0", "0.20.0"),
    "AlignerResult.get_results_as_geodataframe()": ("0.18.0", "0.20.0"),
    "AlignerResult.save_results()": ("0.18.0", "0.20.0"),
    "_input=": ("0.18.0", "0.20.0"),
    "reference_candidates/reference_elements_candidates/"
    "reference_union_candidates=": ("0.19.0", "0.20.0"),
}


def _warn_deprecated(old: str, new: str, stacklevel: int = 3) -> None:
    """
    Warn that `old` (a key of `DEPRECATIONS`) is deprecated in favour of
    `new`. `stacklevel` 3 points the warning at the caller of the function
    that calls this one.
    """
    since, removed_in = DEPRECATIONS[old]
    warnings.warn(
        f"{old} is deprecated since brdr {since} and will be removed in brdr "
        f"{removed_in}; use {new} instead.",
        DeprecationWarning,
        stacklevel=stacklevel,
    )


def _require_pyarrow() -> None:
    try:
        import pyarrow  # noqa: F401
    except ImportError as exc:
        raise ImportError(
            "Parquet export requires 'pyarrow'. Install it with: pip install brdr[parquet]"
        ) from exc


def build_reverse_index_wkb(d: dict):
    return {g.wkb: k for k, g in d.items()}


def config_fingerprint(config_obj) -> tuple:
    """
    Create a stable, hashable fingerprint for a config-like object.

    This is used for cache keys where config changes should invalidate cached
    process results.
    """

    def _freeze(value):
        if isinstance(value, dict):
            return tuple(sorted((k, _freeze(v)) for k, v in value.items()))
        if isinstance(value, (list, tuple, set)):
            return tuple(_freeze(v) for v in value)
        return value

    return tuple(sorted((key, _freeze(val)) for key, val in vars(config_obj).items()))


def is_brdr_observation(brdr_observation):
    """
    Check whether a value matches the expected BRDR observation structure.

    Parameters
    ----------
    brdr_observation : Any
        Candidate observation object.

    Returns
    -------
    bool
        `True` if structure is valid, else `False`.
    """
    if brdr_observation is None or not isinstance(brdr_observation, dict):
        return False
    if brdr_observation.keys() >= {
        "alignment_date",
        "brdr_version",
        "reference_source",
        "full",
        "area",
        "reference_features",
        "reference_od",
    }:
        return True
    return False


def union_process_result(process_result: ProcessResult) -> ProcessResult:
    """
    Perform a unary union on all geometries within a ProcessResult object.

    This function iterates through all annotated geometric fields in the
    ProcessResult, attempts to merge overlapping or adjacent geometries
    into a single unified structure using a safe unary union operation,
    and updates the result in place.

    Parameters
    ----------
    process_result : ProcessResult
        A dictionary-like or dataclass object containing geometric data
        (typically resulting from a polygon processing operation).
        The keys correspond to specific geometric categories or layers.

    Returns
    -------
    ProcessResult
        The updated ProcessResult object where each valid, non-empty
        geometry has been replaced by its unioned representation.

    Notes
    -----
    - Empty geometries or those that are not instances of `BaseGeometry`
      are ignored.
    - The function utilizes `safe_unary_union` to handle potential
      topological inconsistencies or invalid geometries that might
      cause a standard union to fail.
    - Fields are accessed based on the type annotations of the
      `ProcessResult` class.

    See Also
    --------
    safe_unary_union : The underlying function used for geometric merging.
    ProcessorConfig : Settings that define how these results are generated.
    """
    for key in ProcessResult.__annotations__:
        if key in ["properties", "metadata", "observations"]:
            process_result[key] = process_result.get(key, {})  # noqa
            continue
        # Only create the (empty) default when the key is missing: creating an
        # empty GeometryCollection parses WKT in Shapely.
        value = (
            process_result[key] if key in process_result else GeometryCollection()
        )  # noqa
        if isinstance(value, BaseGeometry):
            # Real (uncached) validity check: outputs are always valid.
            value = ensure_valid_output(safe_unary_union(value))
        process_result[key] = value  # noqa

    return process_result


def get_relevant_polygons_from_geom(
    geometry: BaseGeometry, buffer_distance: float, mitre_limit
):
    """
    Get only the relevant parts (polygon) from a geometry.
    Points, Lines and Polygons smaller than relevant distance are excluded from the
    result
    """
    if not geometry or geometry.is_empty:
        # If the input geometry is empty or None, do nothing.
        return geometry
    else:
        geometry = safe_unary_union(geometry)
        # Create a GeometryCollection from the input geometry.
        geometry_collection = GeometryCollection(geometry)
        array = []
        for g in geometry_collection.geoms:
            # Ensure each sub-geometry is valid.
            g = make_valid(g)
            if str(g.geom_type) in ["Polygon", "MultiPolygon"]:
                relevant_geom = buffer_neg(
                    g,
                    buffer_distance,
                    mitre_limit=mitre_limit,
                )
                if relevant_geom is not None and not relevant_geom.is_empty:
                    array.append(g)
    return safe_unary_union(array)


def urn_from_geom(geom: BaseGeometry):
    return uuid.UUID(hex=hashlib.sha256(geom.wkb).hexdigest()[::2]).urn
