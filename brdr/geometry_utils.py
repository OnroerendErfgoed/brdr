import contextlib
import contextvars
import functools
import json
import logging
import os
import tempfile
import weakref
from io import BytesIO
from math import pi
from typing import Union, List, Tuple
from urllib.parse import urlencode

import geopandas as gpd
import numpy as np
from math import sqrt
import pyproj
import shapely
import requests
from shapely import GEOSException, get_coordinates
from shapely import STRtree
from shapely import buffer
from shapely import difference
from shapely import equals
from shapely import force_2d
from shapely import from_wkt
from shapely import get_exterior_ring
from shapely import get_interior_ring
from shapely import remove_repeated_points
from shapely import get_num_interior_rings
from shapely import get_parts
from shapely import intersection
from shapely import is_empty
from shapely import make_valid
from shapely import polygons
from shapely import symmetric_difference
from shapely import to_wkt
from shapely import unary_union
from shapely import union
from shapely.geometry import (
    Point,
    LineString,
    Polygon,
    MultiPoint,
    MultiLineString,
    MultiPolygon,
    GeometryCollection,
    base,
    box,
)
from shapely.geometry.base import BaseGeometry
from shapely.lib import line_merge
from shapely.ops import nearest_points
from shapely.ops import substring

from brdr.constants import DEFAULT_ANGLE_THRESHOLD_DEGREES
from brdr.logger import get_logger
from brdr.enums import SnapStrategy
from brdr.logger import LOGGER
from brdr.logger import report

log = get_logger(__name__)

# ---------------------------------------------------------------------------
# Validity cache
# ---------------------------------------------------------------------------
# Shapely geometries are immutable, so the validity of one geometry object never
# changes. `is_valid` is O(n log n) and brdr checks the same objects many times
# (e.g. the input geometry before every overlay), so the outcome is remembered
# per object. Entries disappear together with the geometry (weak reference).
# Results of GEOS overlay operations and of `make_valid` on valid input are valid
# by construction and are registered as valid without a check. Final outputs
# are always checked for real (see `ensure_valid_output`).
_VALIDITY_CACHE: dict = {}


def _forget_validity(key, ref):
    entry = _VALIDITY_CACHE.get(key)
    if entry is not None and entry[0] is ref:
        _VALIDITY_CACHE.pop(key, None)


def _remember_validity(geometry: BaseGeometry, valid: bool) -> None:
    key = id(geometry)
    try:
        ref = weakref.ref(geometry, lambda r, key=key: _forget_validity(key, r))
    except TypeError:
        return
    _VALIDITY_CACHE[key] = (ref, valid)


def is_valid_cached(geometry: BaseGeometry) -> bool:
    """`geometry.is_valid`, computed at most once per geometry object."""
    entry = _VALIDITY_CACHE.get(id(geometry))
    if entry is not None and entry[0]() is geometry:
        return entry[1]
    valid = geometry.is_valid
    _remember_validity(geometry, valid)
    return valid


def _valid_result(geometry):
    """Register the result of an operation on valid input as valid."""
    if geometry is not None:
        _remember_validity(geometry, True)
    return geometry


def ensure_valid(geometry: BaseGeometry) -> BaseGeometry:
    """
    Return `geometry` when it is valid, otherwise a repaired copy (make_valid).

    Cheap replacement for an unconditional ``make_valid(geometry)``, which costs
    a full validity check plus a copy even for valid input.
    """
    if geometry is None or geometry.is_empty or is_valid_cached(geometry):
        return geometry
    return _valid_result(make_valid(geometry))


def ensure_valid_output(geometry: BaseGeometry) -> BaseGeometry:
    """
    Guarantee a valid geometry for final output with a real (uncached) check.

    The cache trusts GEOS for intermediate results; this check makes sure an
    output geometry is valid even if that trust was ever misplaced.
    """
    if geometry is None or geometry.is_empty:
        return geometry
    if geometry.is_valid:
        _remember_validity(geometry, True)
        return geometry
    return _valid_result(make_valid(geometry))


ShapelyGeometry = Union[
    Point,
    LineString,
    Polygon,
    MultiPoint,
    MultiLineString,
    MultiPolygon,
    GeometryCollection,
]


def geodataframe_to_geojson(gdf: gpd.GeoDataFrame) -> dict:
    """Convert a GeoDataFrame to a GeoJSON FeatureCollection ``dict``.

    Unlike ``json.loads(gdf.to_json())`` this also handles date/datetime and
    other non-JSON attribute values, following the rules of
    ``brdr.utils.serialization`` (e.g. ISO 8601 strings, NaN/NaT as ``None``).
    """
    # imported here: brdr.utils imports this module
    from brdr.utils.serialization import dumps_json

    return json.loads(dumps_json(gdf.to_geo_dict(na="null")))


def _geometry_family(geometry: BaseGeometry) -> str | None:
    if isinstance(geometry, (Polygon, MultiPolygon)):
        return "polygon"
    if isinstance(geometry, (LineString, MultiLineString)):
        return "line"
    if isinstance(geometry, (Point, MultiPoint)):
        return "point"
    return None


def _iter_geometry_parts(geometry: BaseGeometry):
    if isinstance(
        geometry,
        (GeometryCollection, MultiPolygon, MultiLineString, MultiPoint),
    ):
        for part in geometry.geoms:
            yield from _iter_geometry_parts(part)
    else:
        yield geometry


def _filter_geometry_families(
    geometry: BaseGeometry, families: set[str]
) -> tuple[BaseGeometry | None, list[str]]:
    family = _geometry_family(geometry)
    if family in families:
        return geometry, []
    if isinstance(geometry, GeometryCollection):
        kept_parts = []
        discarded_types = []
        for part in geometry.geoms:
            kept_part, discarded = _filter_geometry_families(part, families)
            if kept_part is not None:
                kept_parts.append(kept_part)
            discarded_types.extend(discarded)
        return GeometryCollection(kept_parts), discarded_types
    return None, [geometry.geom_type]


def _restore_geometry_family(
    geometry: BaseGeometry, source_geometry: BaseGeometry
) -> tuple[BaseGeometry, list[str]]:
    """Keep repaired components compatible with the source geometry family."""
    source_family = _geometry_family(source_geometry)
    output_parts = list(_iter_geometry_parts(geometry))

    if isinstance(source_geometry, GeometryCollection):
        families = {
            family
            for family in (
                _geometry_family(part) for part in _iter_geometry_parts(source_geometry)
            )
            if family is not None
        }
        filtered_geometry, discarded_types = _filter_geometry_families(
            geometry, families
        )
        if filtered_geometry is None:
            filtered_geometry = GeometryCollection()
        return filtered_geometry, sorted(set(discarded_types))

    if source_family is None:
        return geometry, []

    kept_parts = [
        part for part in output_parts if _geometry_family(part) == source_family
    ]
    discarded_types = sorted(
        {
            part.geom_type
            for part in output_parts
            if _geometry_family(part) != source_family
        }
    )
    if source_family == "polygon":
        if isinstance(source_geometry, MultiPolygon) or len(kept_parts) != 1:
            return MultiPolygon(kept_parts), discarded_types
        return kept_parts[0] if kept_parts else Polygon(), discarded_types
    if source_family == "line":
        if isinstance(source_geometry, MultiLineString) or len(kept_parts) != 1:
            return MultiLineString(kept_parts), discarded_types
        return kept_parts[0] if kept_parts else LineString(), discarded_types
    if isinstance(source_geometry, MultiPoint) or len(kept_parts) != 1:
        return MultiPoint(kept_parts), discarded_types
    return kept_parts[0] if kept_parts else Point(), discarded_types


def _has_z_or_m(geometry):
    """
    Whether a geometry (or each geometry of an array) has Z and/or M values.

    Vectorized: accepts a geometry or a numpy array of geometries (missing
    geometries give False).
    """
    return np.logical_or(shapely.has_z(geometry), shapely.has_m(geometry))


def _warn_zm_dropped(has_z, has_m, *, context: str) -> bool:
    """
    Logs one warning when any geometry has Z and/or M values, which brdr drops.

    Parameters
    ----------
    has_z, has_m : numpy.ndarray of bool
        Per geometry: whether it has Z values, M values.
    context : str
        The operation that drops them, e.g. ``"loading"``.

    Returns
    -------
    bool
        Whether any geometry had Z or M values (and a warning was logged).
    """
    n_z, n_m = int(np.count_nonzero(has_z)), int(np.count_nonzero(has_m))
    if not (n_z or n_m):
        return False
    dropped = " and ".join(name for name, n in (("Z", n_z), ("M", n_m)) if n)
    report(
        LOGGER,
        logging.WARNING,
        "%s values dropped during %s: brdr works in 2D and its output is "
        "always 2D (%d of %d geometries had Z values, %d had M values).",
        dropped,
        context,
        n_z,
        len(has_z),
        n_m,
    )
    return True


# True while an export function runs: the export functions call each other
# (e.g. ``to_gpkg`` -> ``to_gdf``), and only the outermost one checks for Z/M
# values, so that one export logs at most one warning.
_export_running = contextvars.ContextVar("brdr_export_running", default=False)


@contextlib.contextmanager
def _outermost_export():
    """Yields True for the outermost export call, False for nested ones."""
    if _export_running.get():
        yield False
        return
    token = _export_running.set(True)
    try:
        yield True
    finally:
        _export_running.reset(token)


def _check_export_zm(geometries_of, args, kwargs, context):
    try:
        geometries = list(geometries_of(*args, **kwargs))
        array = np.empty(len(geometries), dtype=object)
        array[:] = geometries
        has_z, has_m = shapely.has_z(array), shapely.has_m(array)
    except (TypeError, ValueError, AttributeError, GEOSException):
        # Input the export itself reports on (or rejects): no Z/M check.
        return
    _warn_zm_dropped(has_z, has_m, context=context)


def _warns_zm_dropped(context: str, geometries_of):
    """
    Decorator for an export function: logs one warning per export when the
    geometries it exports have Z and/or M values, which the export drops
    (brdr writes 2D geometries).

    Geometries that went through a brdr loader are 2D already; this catches
    those built or changed by hand. Nested export calls (an export function
    that calls another one) log no second warning.

    Parameters
    ----------
    context : str
        Name of the export in the message, e.g. ``"GeoPackage export"``.
    geometries_of : callable
        Called with the arguments of the decorated function; returns the
        input geometries (an iterable, missing geometries allowed).
    """

    def decorator(func):
        @functools.wraps(func)
        def wrapper(*args, **kwargs):
            with _outermost_export() as outermost:
                if outermost:
                    _check_export_zm(geometries_of, args, kwargs, context)
                return func(*args, **kwargs)

        return wrapper

    return decorator


def normalize_geometry(
    geometry: BaseGeometry,
    *,
    source_geometry: BaseGeometry | None = None,
    feature_id: str | int | None = None,
    context: str = "geometry processing",
) -> BaseGeometry:
    """
    Return a valid 2D geometry, preserving the source geometry family.

    Z and M values are dropped (brdr works in 2D). This happens silently per
    feature; :func:`normalize_geometries` logs one warning per load.
    """
    if geometry is None:
        raise ValueError(f"Feature {feature_id!r} has no geometry during {context}.")

    if (
        (source_geometry is None or source_geometry is geometry)
        and not _has_z_or_m(geometry)
        and is_valid_cached(geometry)
    ):
        # Already valid and 2D: repairing would return an equal geometry of
        # the same type. Geometries loaded or produced by brdr are known to
        # be valid (validity cache), so exporting them costs no GEOS check.
        return geometry
    source_geometry = source_geometry if source_geometry is not None else geometry
    try:
        geometry_2d = force_2d(geometry)
        input_was_invalid = not geometry_2d.is_valid
        repaired = make_valid(geometry_2d) if input_was_invalid else geometry_2d
        normalized, discarded_types = _restore_geometry_family(
            repaired, source_geometry
        )

        if not normalized.is_valid:
            repaired_again = make_valid(normalized)
            normalized, newly_discarded = _restore_geometry_family(
                repaired_again, source_geometry
            )
            discarded_types = sorted(set(discarded_types) | set(newly_discarded))
    except GEOSException as error:
        raise ValueError(
            f"Feature {feature_id!r} could not be repaired during {context}."
        ) from error

    if not normalized.is_valid:
        raise ValueError(
            f"Feature {feature_id!r} remains invalid after geometry repair "
            f"during {context} (type={normalized.geom_type})."
        )

    if input_was_invalid or discarded_types or repaired.geom_type != geometry.geom_type:
        report(
            LOGGER,
            logging.WARNING,
            "Feature %r during %s: repaired %s to valid %s; "
            "discarded nonmatching component types: %s",
            feature_id,
            context,
            geometry.geom_type,
            normalized.geom_type,
            discarded_types or "none",
        )
    _remember_validity(normalized, True)  # checked above
    return normalized


class LocalClipper:
    """
    Local pieces of a large geometry, for cheap overlays with small geometries.

    An overlay of a large geometry with a small one costs time proportional to
    the size of the large geometry. Doing that for every reference feature
    along the boundary of a large thematic geometry makes processing it
    quadratic in its size. This class cuts the large geometry (lazily) into
    pieces per grid cell, each piece clipped to its cell expanded by a margin.

    `local(other)` returns a piece that is identical to the large geometry
    within the bounding box of `other` (the box lies strictly inside the
    expanded cell), so ``intersection(local(other), other)`` equals
    ``intersection(geometry, other)``. For small geometries, or when `other`
    does not fit in one expanded cell, the geometry itself is returned.
    """

    def __init__(
        self,
        geometry: BaseGeometry,
        min_vertices: int = 2000,
        vertices_per_cell: int = 150,
        min_cell_size: float = 100.0,
    ):
        self.geometry = geometry
        self._pieces: dict = {}
        n = 0 if geometry is None else int(shapely.get_num_coordinates(geometry))
        self.enabled = n >= min_vertices and not geometry.is_empty
        if not self.enabled:
            return
        minx, miny, _, _ = geometry.bounds
        # Vertices lie along the boundary: size the cells so that a cell holds
        # about `vertices_per_cell` boundary vertices.
        self._cell = max(min_cell_size, vertices_per_cell * geometry.length / n)
        self._margin = self._cell
        self._origin = (minx, miny)

    def local(self, other: BaseGeometry) -> BaseGeometry:
        if not self.enabled or other is None or other.is_empty:
            return self.geometry
        minx, miny, maxx, maxy = other.bounds
        # `other` fits strictly inside the expanded cell of its centre when
        # its half-size is (well) below the margin.
        if maxx - minx >= self._margin or maxy - miny >= self._margin:
            return self.geometry
        i = int(np.floor(((minx + maxx) / 2 - self._origin[0]) / self._cell))
        j = int(np.floor(((miny + maxy) / 2 - self._origin[1]) / self._cell))
        piece = self._pieces.get((i, j))
        if piece is None:
            x0 = self._origin[0] + i * self._cell - self._margin
            y0 = self._origin[1] + j * self._cell - self._margin
            x1 = self._origin[0] + (i + 1) * self._cell + self._margin
            y1 = self._origin[1] + (j + 1) * self._cell + self._margin
            piece = safe_intersection(self.geometry, box(x0, y0, x1, y1))
            self._pieces[(i, j)] = piece
        return piece


# shapely type ids of the single-family geometry types: Point, LineString,
# Polygon, MultiPoint, MultiLineString, MultiPolygon.
_SINGLE_FAMILY_TYPE_IDS = (0, 1, 3, 4, 5, 6)


def normalize_geometries(
    geometries,
    *,
    feature_ids,
    context: str = "geometry processing",
) -> list:
    """
    Batch version of :func:`normalize_geometry`, with the same result per feature.

    Valid 2D geometries of a single family (the bulk of real data) are checked
    with a few vectorized calls and returned unchanged; only the others
    (invalid, with Z/M values, GeometryCollection, missing) go through the
    per-feature repair of :func:`normalize_geometry`, including its warnings
    and errors.

    Z and M values are dropped: brdr works in 2D. When any geometry has Z
    and/or M values, one warning is logged for the whole batch (not one per
    feature).
    """
    array = np.empty(len(geometries), dtype=object)
    array[:] = list(geometries)
    feature_ids = list(feature_ids)
    fast = np.isin(shapely.get_type_id(array), _SINGLE_FAMILY_TYPE_IDS)
    has_z = shapely.has_z(array)
    has_m = shapely.has_m(array)
    if _warn_zm_dropped(has_z, has_m, context=context):
        fast &= ~(has_z | has_m)
    fast[fast] = shapely.is_valid(array[fast])
    for geometry in array[fast]:
        _remember_validity(geometry, True)
    for i in np.flatnonzero(~fast):
        array[i] = normalize_geometry(
            array[i], feature_id=feature_ids[i], context=context
        )
    return drop_fixed_precision(array, context=context).tolist()


def drop_fixed_precision(geometries, *, context: str = "geometry processing"):
    """
    The geometries with a fixed precision model as floating-precision copies.

    A geometry with a fixed precision model (e.g. from
    ``shapely.set_precision``) belongs to its own GEOS geometry factory, and
    so does every geometry GEOS derives from it. GEOS counts the geometries
    of a factory with a counter that is not thread-safe: creating and
    deleting such geometries in several threads at once (as the worker
    threads of `Aligner.process` do with the shared reference geometries)
    corrupts the counter, which deletes the factory while it is still in use
    (crashes, or ``TopologyException`` from overlays). See issue #407.

    The copies have the same coordinates and use the default (floating
    precision) factory, which is never deleted. Geometries without a fixed
    precision model are returned as is.

    Parameters
    ----------
    geometries : BaseGeometry or array_like of BaseGeometry
        One geometry, or an array of geometries (missing ones allowed).
    context : str, optional
        Description of the operation, used in the log message.

    Returns
    -------
    BaseGeometry or numpy.ndarray
        Same shape as the input.
    """
    if geometries is None:
        return None
    if isinstance(geometries, BaseGeometry):
        if not shapely.get_precision(geometries) > 0:
            return geometries
        return drop_fixed_precision(
            np.array([geometries], dtype=object), context=context
        )[0]
    originals = np.asarray(geometries, dtype=object)
    # nan (missing geometry) > 0 is False
    fixed = np.flatnonzero(shapely.get_precision(originals) > 0)
    if fixed.size == 0:
        return originals
    # WKB keeps the coordinates exactly; the reader uses the default factory
    copies = shapely.from_wkb(shapely.to_wkb(originals[fixed]))
    array = originals.copy()
    array[fixed] = copies
    for original, copy_ in zip(originals[fixed], copies):
        # same coordinates: same validity (the check is skipped when cached)
        _remember_validity(copy_, is_valid_cached(original))
    report(
        LOGGER,
        logging.INFO,
        "%d of %d geometries had a fixed precision model during %s; brdr uses "
        "them with floating precision (same coordinates), as GEOS cannot "
        "share fixed-precision geometries between threads.",
        fixed.size,
        len(array),
        context,
    )
    return array


def buffer_neg_pos(geometry, buffer_value, mitre_limit=5):
    """
    Computes two buffers accordingly: one with a negative buffer value and another with
    a positive buffer value. This function can be used the check where relevant areas
    can be found (areas that will not be removed with the negative buffer), these areas
    will be positive buffered to return to their normal borders, where relevant

    Args:
        geometry (shapely.geometry.base.BaseGeometry): The input geometric object.
        buffer_value (float): The buffer distance (positive or negative).

    Returns:
        shapely.geometry.base.BaseGeometry: The union of the negative and positive
        buffers.

    Notes:
        -   The function uses the Shapely library for geometric operations.
        -   The negative buffer is applied first, followed by the positive buffer.
        -   Parameters like `quad_segs`, `join_style`, and `mitre_limit` are used for
            both buffers.

    Example:
        >>> from shapely import Point
        >>> point = Point(0, 0)
        >>> result = buffer_neg_pos(point, 1.0)
        >>> logging.debug(result)
        POLYGON EMPTY
    """
    # Implementation details
    return buffer(
        buffer(
            geometry,
            -buffer_value,
            # quad_segs=QUAD_SEGMENTS,
            join_style="mitre",
            mitre_limit=mitre_limit,
        ),
        buffer_value,
        # quad_segs=QUAD_SEGMENTS,
        join_style="mitre",
        mitre_limit=mitre_limit,
    )


def buffer_neg(geometry, buffer_value, mitre_limit=5):
    """
    Computes the negative buffer of a given geometric object.

    Args:
        geometry (shapely.geometry.base.BaseGeometry): The input geometric object.
        buffer_value (float): The negative buffer distance.

    Returns:
        shapely.geometry.base.BaseGeometry: The result of applying the negative buffer.

    Notes:
        -   The function uses the Shapely library for geometric operations.
        -   Parameters like `quad_segs`, `join_style`, and `mitre_limit` are used for
            the buffer.

    Example:
        >>> from shapely import Point
        >>> point = Point(0, 0)
        >>> result = buffer_neg(point, 1.0)
        >>> logging.debug(result)
        POLYGON EMPTY
    """
    # Implementation details
    return buffer(
        geometry,
        -buffer_value,
        # quad_segs=QUAD_SEGMENTS,
        join_style="mitre",
        mitre_limit=mitre_limit,
    )


def buffer_pos(geometry, buffer_value, mitre_limit=5):
    """
    Computes the positive buffer of a given geometric object.

    Args:
        geometry (shapely.geometry.base.BaseGeometry): The input geometric object.
        buffer_value (float): The positive buffer distance.

    Returns:
        shapely.geometry.base.BaseGeometry: The result of applying the positive buffer.

    Notes:
        -   The function uses the Shapely library for geometric operations.
        -   Parameters like `quad_segs`, `join_style`, and `mitre_limit` are used for
            the buffer.

    Example:
        >>> from shapely import Point
        >>> point = Point(0, 0)
        >>> result = buffer_pos(point, 1.0)
        >>> logging.debug(result)
        POLYGON ((-1 -1, -1 1, 1 1, 1 -1, -1 -1))
    """
    # Implementation details
    return buffer(
        geometry,
        buffer_value,
        # quad_segs=QUAD_SEGMENTS,
        join_style="mitre",
        mitre_limit=mitre_limit,
    )


def safe_union(geom_a: BaseGeometry, geom_b: BaseGeometry) -> BaseGeometry:
    """
    Safely computes the union of two geometric objects (geom_a and geom_b).

    This function handles exceptional cases where the union operation may fail due to
    non-noded intersections between LINESTRING geometries.

    Args:
        geom_a (shapely.geometry.base.BaseGeometry): The first geometric object.
        geom_b (shapely.geometry.base.BaseGeometry): The second geometric object.

    Returns:
        shapely.geometry.base.BaseGeometry: The union of geom_a and geom_b, or an empty
            Polygon if an error occurs.

    Raises:
        None

    References:
        -   Original issue: https://gis.stackexchange.com/questions/50399
        -   Buffer workaround: If the initial union fails, a small buffer is applied to
            each geometry before retrying.

    Note:
        -   The function uses the Shapely library for geometric operations.
        -   It catches exceptions related to non-noded intersections and attempts a
            buffered union.
        -   If all else fails, an empty Polygon is returned.

    Example:
        >>> from shapely import Point
        >>> point_a = Point(0, 0)
        >>> point_b = Point(1, 1)
        >>> result = safe_union(point_a, point_b)
        >>> logging.debug(result)
        POLYGON EMPTY
    """
    try:
        geom = union(geom_a, geom_b)
    except GEOSException:
        try:

            log.warning("union_error for geoms:" + geom_a.wkt + " and " + geom_b.wkt)
            geom = union(buffer(geom_a, 0.0000001), buffer(geom_b, 0.0000001))
        except Exception:  # noqa
            log.error("error: empty geometry returned")
            geom = Polygon()

    return geom


def safe_equals(geom_a, geom_b):
    """
    Checks equality between two geometries with error handling.

    This function computes the equality between two Shapely geometry objects
    (`geom_a` and `geom_b`). It incorporates error handling to address potential
    exceptions that might arise due to topological inconsistencies in the
    geometries, similar to non-noded intersections between linestrings.

    Args:
        geom_a (BaseGeometry): The first Shapely geometry object.
        geom_b (BaseGeometry): The second Shapely geometry object

    Returns:
        Boolean: The equality between 2 Shapely-geometries

    Logs:
        - If a `GEOSException` occurs:
            - A warning message is logged with the WKT representations of both
                geometries.
            - The function attempts to buffer both geometries by a small value
                (0.0000001) and then perform the equality-operation.
        - If any other exception occurs:
            - An error message is logged indicating that False is returned.
    """
    # function to solve exceptional error: shapely.errors.GEOSException:
    # TopologyException: found non-noded intersection between LINESTRING
    # see: https://gis.stackexchange.com/questions/50399
    try:
        equal = equals(geom_a, geom_b)
    except GEOSException:
        log.debug("equals_error")
        try:
            log.warning("equals_error for geoms:" + geom_a.wkt + " and " + geom_b.wkt)
            equal = equals(buffer(geom_a, 0.0000001), buffer(geom_b, 0.0000001))
        except Exception:  # noqa
            log.error("equals_error: False returned")
            equal = False

    return equal


def safe_intersection(geom_a: BaseGeometry, geom_b: BaseGeometry) -> BaseGeometry:
    """
    Calculates the intersection of two geometries with error handling.

    This function attempts to compute the intersection between two Shapely geometry
    objects (`geom_a` and `geom_b`).
    It incorporates error handling to address potential exceptions that might arise
    due to topological inconsistencies
    in the geometries, such as non-noded intersections between linestrings.

    Args:
        geom_a (BaseGeometry): The first Shapely geometry object.
        geom_b (BaseGeometry): The second Shapely geometry object.

    Returns:
        BaseGeometry: The intersection geometry as a Shapely object. It might be an
        empty Polygon if an error occurs during processing.

    Logs:
        - If a `GEOSException` occurs:
            - A warning message is logged with the WKT representations of both
                geometries.
            - The function attempts to buffer both geometries by a small value
                (0.0000001) and then perform the intersection.
        - If any other exception occurs:
            - An error message is logged indicating that an empty geometry is returned.
    """
    # function to solve exceptional error: shapely.errors.GEOSException:
    # TopologyException: found non-noded intersection between LINESTRING
    # see: https://gis.stackexchange.com/questions/50399
    if geom_a is None or geom_b is None:
        return GeometryCollection()
    if geom_a.is_empty or geom_b.is_empty:
        return GeometryCollection()
    try:
        return _valid_result(intersection(ensure_valid(geom_a), ensure_valid(geom_b)))
    except GEOSException:
        try:
            log.warning(
                "intersection_error for geoms:" + geom_a.wkt + " and " + geom_b.wkt
            )
            geom = intersection(buffer(geom_a, 0.0000001), buffer(geom_b, 0.0000001))
        except Exception:  # noqa
            log.error("error: empty geometry returned")
            geom = Polygon()

    return geom


def safe_intersects(geom_a: BaseGeometry, geom_b: BaseGeometry) -> bool:
    """
    Safely checks whether two geometries intersect.

    Uses validity-aware checks and conservative fallbacks to avoid GEOS
    topology errors on invalid geometries.
    """
    if geom_a is None or geom_b is None:
        return False
    if geom_a.is_empty or geom_b.is_empty:
        return False
    try:
        return bool(ensure_valid(geom_a).intersects(ensure_valid(geom_b)))
    except GEOSException:
        try:
            return bool(buffer(geom_a, 0.0000001).intersects(buffer(geom_b, 0.0000001)))
        except Exception:
            return False


def safe_unary_union(geometries):
    if geometries is None:
        return GeometryCollection()
    if isinstance(geometries, BaseGeometry):
        return ensure_valid(geometries)
    if not isinstance(geometries, (list, tuple)):
        geometries = list(geometries)
    if len(geometries) == 0:
        return GeometryCollection()
    if len(geometries) == 1:
        geom = geometries[0]
        if geom is None:
            return GeometryCollection()
        return ensure_valid(geom)
    try:
        unioned_geom = unary_union(geometries)
        if unioned_geom is None:
            return GeometryCollection()
        # The union of invalid parts can be invalid (or raise): check it.
        unioned_geom = ensure_valid(unioned_geom)
    except Exception:
        cleaned_geometries = [ensure_valid(g) for g in geometries if g is not None]
        if len(cleaned_geometries) == 0:
            return GeometryCollection()
        unioned_geom = unary_union(cleaned_geometries)
        if unioned_geom is None:
            return GeometryCollection()
        unioned_geom = ensure_valid(unioned_geom)

    return unioned_geom


def safe_difference(geom_a, geom_b):
    """
    Calculates the difference between two geometries with error handling.

    This function computes the difference between two Shapely geometry objects
    (`geom_a` and `geom_b`). It incorporates error handling to address potential
    exceptions that might arise due to topological inconsistencies in the
    geometries, similar to non-noded intersections between linestrings.

    Args:
        geom_a (BaseGeometry): The first Shapely geometry object.
        geom_b (BaseGeometry): The second Shapely geometry object to be subtracted from
        the first.

    Returns:
        BaseGeometry: The difference geometry as a Shapely object. It might be an empty
        Polygon if an error occurs during processing.

    Logs:
        - If a `GEOSException` occurs:
            - A warning message is logged with the WKT representations of both
                geometries.
            - The function attempts to buffer both geometries by a small value
                (0.0000001) and then perform the difference operation.
        - If any other exception occurs:
            - An error message is logged indicating that an empty geometry is returned.
    """
    # function to solve exceptional error: shapely.errors.GEOSException:
    # TopologyException: found non-noded intersection between LINESTRING
    # see: https://gis.stackexchange.com/questions/50399
    if geom_a is None:
        return GeometryCollection()
    if geom_a.is_empty:
        return geom_a
    if geom_b is None or geom_b.is_empty:
        return geom_a
    try:
        return _valid_result(difference(ensure_valid(geom_a), ensure_valid(geom_b)))
    except GEOSException:
        log.debug("difference_error")
        try:
            log.warning(
                "difference_error for geoms:" + geom_a.wkt + " and " + geom_b.wkt
            )
            geom = difference(buffer(geom_a, 0.0000001), buffer(geom_b, 0.0000001))
        except Exception:  # noqa
            log.error("error: empty geometry returned")
            geom = Polygon()

    return geom


def safe_symmetric_difference(geom_a, geom_b):
    """
    Calculates the symmetrical difference between two geometries with error handling.

    This function computes the symmetrical difference between two Shapely geometry
    objects (`geom_a` and `geom_b`). It incorporates error handling to address
    potential exceptions that might arise due to topological inconsistencies in
    the geometries, similar to non-noded intersections between linestrings.

    Args:
        geom_a (BaseGeometry): The first Shapely geometry object.
        geom_b (BaseGeometry): The second Shapely geometry object to be subtracted
        from the first.

    Returns:
        BaseGeometry: The symmetrical difference geometry as a Shapely object. It
        might be an empty Polygon if an error occurs during processing.

    Logs:
        - If a `GEOSException` occurs:
            - A warning message is logged with the WKT representations of both
              geometries.
            - The function attempts to buffer both geometries by a small value (
              0.0000001) and then perform the difference operation.
        - If any other exception occurs:
            - An error message is logged indicating that an empty geometry is returned.
    """
    # function to solve exceptional error: shapely.errors.GEOSException:
    # TopologyException: found non-noded intersection between LINESTRING
    # see: https://gis.stackexchange.com/questions/50399
    try:
        geom = symmetric_difference(geom_a, geom_b)
    except GEOSException:
        try:
            log.warning(
                "symmetric_difference_error for geoms:"
                + geom_a.wkt
                + " and "
                + geom_b.wkt
            )
            geom = symmetric_difference(
                buffer(geom_a, 0.0000001), buffer(geom_b, 0.0000001)
            )
        except Exception:  # noqa
            log.error("error: empty geometry returned")
            geom = Polygon()

    return geom


def _grid_bounds(geom: BaseGeometry, delta: float):
    """
    Divides a geometric area (specified by `geom`) into a grid of rectangular
    partitions.

    Args:
        geom (BaseGeometry): The geometric object representing the area to be
            partitioned.
        delta (float): The desired distance between partitions.

    Returns:
        list: A list of Polygon objects representing the divided partitions.
    """
    if geom is None or is_empty(geom):
        return geom
    bounds = geom.bounds
    min_x, min_y, max_x, max_y = bounds
    nx = int((max_x - min_x) / delta)
    ny = int((max_y - min_y) / delta)
    if nx < 2 and ny < 2:
        return [geom.envelope]
    if nx < 2:
        nx = 2
    if ny < 2:
        ny = 2
    gx, gy = np.linspace(min_x, max_x, nx + 1), np.linspace(min_y, max_y, ny + 1)
    grid = []
    for i in range(len(gx) - 1):
        for j in range(len(gy) - 1):
            poly_ij = Polygon(
                [
                    [gx[i], gy[j]],
                    [gx[i], gy[j + 1]],
                    [gx[i + 1], gy[j + 1]],
                    [gx[i + 1], gy[j]],
                ]
            )
            grid.append(poly_ij)
    return grid


def geom_from_wkt(wkt_string):
    """
    Converts a WellKnownText (WKT) into a shapely-geometry
    Args:
        wkt_string:  WellKnownText (WKT)

    Returns: Shapely geometry

    """
    return from_wkt(wkt_string)


def geom_to_wkt(shapely_geometry):
    """
    Converts a shapely-geometry into WellKnownText (WKT) at full precision
    (no rounding of the coordinates, so the WKT reads back to the same
    geometry).
    Args:
        shapely_geometry:

    Returns: WellKnownText (WKT) - string

    """
    return to_wkt(shapely_geometry, rounding_precision=-1)


def snap_geometry_to_reference(
    geometry,
    reference,
    snap_strategy=SnapStrategy.NO_PREFERENCE,
    max_segment_length=-1,
    tolerance=1,
    angle_threshold_degrees=DEFAULT_ANGLE_THRESHOLD_DEGREES,
    correction_distance=0.01,
):
    """
    Snap a geometry to a reference. Interior rings of polygons are snapped like
    the exterior. `correction_distance` is the clean-up tolerance: polygon
    results are cleaned with `buffer_neg_pos`, and repeated vertices of line
    results within this distance are removed.
    """
    if geometry is None or geometry.is_empty or reference is None or reference.is_empty:
        return geometry
    geometry = to_multi(geometry, geomtype=None)
    if geometry.geom_type == "MultiPoint":
        result = _snap_point_to_reference(
            geometry,
            reference=reference,
            snap_strategy=snap_strategy,
            tolerance=tolerance,
            angle_threshold_degrees=angle_threshold_degrees,
        )
    elif geometry.geom_type == "MultiLineString":
        if max_segment_length > 0:
            geometry = _refine_multiline_near_reference_vertices(
                geometry,
                reference=reference,
                tolerance=tolerance,
                max_segment_length=max_segment_length,
            )
        result = _snap_line_to_reference(
            geometry,
            reference=reference,
            snap_strategy=snap_strategy,
            tolerance=tolerance,
            correction_distance=correction_distance,
            angle_threshold_degrees=angle_threshold_degrees,
        )
    elif geometry.geom_type == "MultiPolygon":
        if max_segment_length > 0:
            geometry = _refine_multipolygon_near_reference_vertices(
                geometry,
                reference=reference,
                tolerance=tolerance,
                max_segment_length=max_segment_length,
            )
        result = _snap_polygon_to_reference(
            geometry,
            reference=reference,
            snap_strategy=snap_strategy,
            tolerance=tolerance,
            correction_distance=correction_distance,
            angle_threshold_degrees=angle_threshold_degrees,
        )

    elif geometry.geom_type == "GeometryCollection":
        results = []
        for geom in geometry.geoms:
            result = snap_geometry_to_reference(
                geom,
                reference=reference,
                snap_strategy=snap_strategy,
                max_segment_length=max_segment_length,
                tolerance=tolerance,
                angle_threshold_degrees=angle_threshold_degrees,
                correction_distance=correction_distance,
            )
            results.append(result)
        result = safe_unary_union(results)

    else:
        raise NotImplementedError(
            f"snapping for this type of geometry is not implemented: {str(geometry.geom_type)}"
        )
    return result


def _refine_multiline_near_reference_vertices(
    multiline: MultiLineString,
    reference: BaseGeometry,
    tolerance: float,
    max_segment_length: float,
) -> MultiLineString:
    if multiline is None or multiline.is_empty:
        return multiline
    ref_coords = list(get_coordinates(reference))
    if len(ref_coords) == 0:
        return multiline

    ref_vertex_points = list(shapely.points(np.asarray(ref_coords, dtype=float)))
    ref_vertex_tree = STRtree(ref_vertex_points) if ref_vertex_points else None

    refined_lines = []
    for line in multiline.geoms:
        refined_lines.append(
            _refine_line_near_reference_vertices(
                line,
                ref_vertex_points=ref_vertex_points,
                ref_vertex_tree=ref_vertex_tree,
                tolerance=tolerance,
                max_segment_length=max_segment_length,
            )
        )
    return MultiLineString(refined_lines)


def _refine_multipolygon_near_reference_vertices(
    multipolygon: MultiPolygon,
    reference: BaseGeometry,
    tolerance: float,
    max_segment_length: float,
) -> MultiPolygon:
    if multipolygon is None or multipolygon.is_empty:
        return multipolygon
    ref_coords = list(get_coordinates(reference))
    if len(ref_coords) == 0:
        return multipolygon

    ref_vertex_points = list(shapely.points(np.asarray(ref_coords, dtype=float)))
    ref_vertex_tree = STRtree(ref_vertex_points) if ref_vertex_points else None

    refined_polygons = []
    for polygon in multipolygon.geoms:
        # exterior
        exterior_line = LineString(polygon.exterior.coords)
        exterior_refined = _refine_line_near_reference_vertices(
            exterior_line,
            ref_vertex_points=ref_vertex_points,
            ref_vertex_tree=ref_vertex_tree,
            tolerance=tolerance,
            max_segment_length=max_segment_length,
        )
        exterior_coords = list(exterior_refined.coords)
        if exterior_coords[0] != exterior_coords[-1]:
            exterior_coords.append(exterior_coords[0])

        # interiors
        interior_rings = []
        for interior in polygon.interiors:
            interior_line = LineString(interior.coords)
            interior_refined = _refine_line_near_reference_vertices(
                interior_line,
                ref_vertex_points=ref_vertex_points,
                ref_vertex_tree=ref_vertex_tree,
                tolerance=tolerance,
                max_segment_length=max_segment_length,
            )
            interior_coords = list(interior_refined.coords)
            if interior_coords[0] != interior_coords[-1]:
                interior_coords.append(interior_coords[0])
            interior_rings.append(interior_coords)

        refined_polygon = make_valid(Polygon(exterior_coords, interior_rings))
        if refined_polygon is None or refined_polygon.is_empty:
            refined_polygon = polygon
        refined_polygons.append(refined_polygon)
    return to_multi(safe_unary_union(refined_polygons), geomtype="Polygon")


def _refine_line_near_reference_vertices(
    line: LineString,
    ref_vertex_points: List[Point],
    ref_vertex_tree: STRtree,
    tolerance: float,
    max_segment_length: float,
) -> LineString:
    if line is None or line.is_empty or line.length == 0:
        return line

    nearby_ref_points = []
    if ref_vertex_tree is not None:
        try:
            hits = ref_vertex_tree.query(line, predicate="dwithin", distance=tolerance)
            for h in hits:
                if isinstance(h, (int, np.integer)):
                    nearby_ref_points.append(ref_vertex_points[int(h)])
                else:
                    nearby_ref_points.append(h)
        except Exception:
            nearby_ref_points = [
                p for p in ref_vertex_points if line.distance(p) <= tolerance
            ]
    if not nearby_ref_points:
        return line

    # Keep original vertices and only add local refinement around projected ref
    # vertices. Projections and interpolations in bulk (the same GEOS calls
    # as line.project / line.interpolate).
    line_length = line.length
    sample_distances = [0.0, line_length]
    inner = get_coordinates(line)[1:-1]
    if len(inner):
        sample_distances.extend(
            shapely.line_locate_point(line, shapely.points(inner)).tolist()
        )

    half_step = max_segment_length / 2.0
    for d in shapely.line_locate_point(line, nearby_ref_points).tolist():
        sample_distances.extend(
            [
                max(0.0, d - half_step),
                d,
                min(line_length, d + half_step),
            ]
        )

    sample_distances = sorted(set(round(float(d), 9) for d in sample_distances))
    interpolated = get_coordinates(
        shapely.line_interpolate_point(line, sample_distances)
    ).tolist()
    new_coords = []
    for x, y in interpolated:
        coord = (x, y)
        if not new_coords or coord != new_coords[-1]:
            new_coords.append(coord)

    if len(new_coords) < 2:
        return line
    return LineString(new_coords)


def _snap_point_to_reference(
    geometry,
    reference,
    snap_strategy=SnapStrategy.NO_PREFERENCE,
    tolerance=1,
    angle_threshold_degrees=DEFAULT_ANGLE_THRESHOLD_DEGREES,
):
    if geometry is None or geometry.is_empty or reference is None or reference.is_empty:
        return geometry

    if geometry.geom_type == "Point":
        geometry = MultiPoint([geometry])

    ref_border, ref_borders, ref_coords = _get_ref_objects(reference)
    ref_vertices_objs = (
        list(shapely.points(np.asarray(ref_coords, dtype=float)))
        if len(ref_coords)
        else []
    )
    tree = STRtree(ref_vertices_objs) if ref_vertices_objs else None
    end_vertices, angle_vertices = _get_reference_vertex_priority_sets(
        ref_borders, angle_threshold_degrees=angle_threshold_degrees
    )

    if len(ref_coords) == 0:
        snap_strategy = SnapStrategy.NO_PREFERENCE

    points = []
    for geom in geometry.geoms:
        coords = list(geom.coords)
        coordinates = []
        for idx, _coord in enumerate(coords):
            p = Point(coords[idx])
            p_snapped, bool_snapped, ref_vertices = _get_snapped_point(
                p,
                ref_border,
                tree,
                ref_vertices_objs,
                snap_strategy,
                tolerance,
                end_vertices=end_vertices,
                angle_vertices=angle_vertices,
            )
            coordinates.append(p_snapped.coords[0])

        # convert coordinates back to a point
        point = make_valid(Point(coordinates))
        points.append(point)
    result = safe_unary_union(points)
    return result


def _snap_line_to_reference(
    geometry,
    reference,
    snap_strategy=SnapStrategy.NO_PREFERENCE,
    tolerance=1,
    angle_threshold_degrees=DEFAULT_ANGLE_THRESHOLD_DEGREES,
    correction_distance=0.01,
):
    from brdr.graph_utils import longest_linestring_from_multilinestring

    # return snap(geometry,reference,tolerance)
    if geometry is None or geometry.is_empty or reference is None or reference.is_empty:
        return geometry

    if geometry.geom_type == "LineString":
        geometry = MultiLineString([geometry])

    ref_border, ref_borders, ref_coords = _get_ref_objects(reference)
    if len(ref_coords) == 0:
        snap_strategy = SnapStrategy.NO_PREFERENCE

    lines = []
    for geom in geometry.geoms:
        coords = list(geom.coords)
        coordinates = _get_snapped_coordinates(
            coords,
            ref_border,
            ref_borders,
            ref_coords,
            snap_strategy,
            tolerance,
            angle_threshold_degrees=angle_threshold_degrees,
        )

        # convert coordinates back to a line
        linestring = make_valid(LineString(coordinates))
        lines.append(linestring)
    result = safe_unary_union(lines)

    result = longest_linestring_from_multilinestring(
        result
    )  # Solves overshoots in multilinestrings to return a linestring
    # Snapping several vertices onto one reference vertex leaves repeated
    # (numerically equal) vertices; remove them as the polygon path does.
    return remove_repeated_points(result, correction_distance)


def _snap_polygon_to_reference(
    geometry,
    reference,
    snap_strategy=SnapStrategy.PREFER_VERTICES,
    tolerance=1,
    correction_distance=0.01,
    angle_threshold_degrees=DEFAULT_ANGLE_THRESHOLD_DEGREES,
):
    if geometry is None or geometry.is_empty or reference is None or reference.is_empty:
        return geometry
    geometry = to_multi(geometry, geomtype="Polygon")

    ref_border, ref_borders, ref_coords = _get_ref_objects(reference)
    if len(ref_coords) == 0:
        snap_strategy = SnapStrategy.NO_PREFERENCE
    polygons = []
    for geom in geometry.geoms:
        rings = []
        for ring in [geom.exterior, *geom.interiors]:
            rings.append(
                _get_snapped_coordinates(
                    list(ring.coords),
                    ref_border,
                    ref_borders,
                    ref_coords,
                    snap_strategy,
                    tolerance,
                    angle_threshold_degrees=angle_threshold_degrees,
                )
            )
        # convert coordinates back to a polygon; a snapped hole that collapses
        # or leaves the exterior is dropped by make_valid
        polygon = make_valid(Polygon(rings[0], rings[1:]))
        polygons.append(polygon)
    return buffer_neg_pos(safe_unary_union(polygons), correction_distance)


def _get_ref_objects(reference):
    # reference = safe_intersection(
    #     reference, buffer_pos(geometry, tolerance * BUFFER_MULTIPLICATION_FACTOR)
    # )
    ref_coords = list(get_coordinates(reference))
    reference_list = []
    if reference.geom_type == "GeometryCollection":
        for r in reference.geoms:
            reference_list.append(to_multi(r, geomtype=None))
    else:
        reference_list.append(to_multi(reference, geomtype=None))
    ref_borders = []
    for r in reference_list:
        for g in r.geoms:
            if g.geom_type == "Polygon":
                ref_borders.append(g.exterior)
                ref_borders.extend([interior for interior in g.interiors])
            elif g.geom_type == "LineString":
                ref_borders.append(g)
            elif g.geom_type == "Point":
                ref_borders.append(g)  # point
    ref_border = safe_unary_union(ref_borders)
    return ref_border, ref_borders, ref_coords


# mitre_limit of buffer_pos as used for the snap buffers
_SNAP_BUFFER_MITRE_LIMIT = 5
# Extra tolerance (m) for snapping a point constructed on the edge of the
# tolerance zone, so that it always snaps (0.01 mm).
_SNAP_EDGE_MARGIN = 1e-5


def _buffer_parts_near(line, parts, tree, tolerance, reach):
    """
    Buffer (as `buffer_pos`) the parts of a reference that lie within `reach`
    of `line`.

    The buffer of a collection is the union of the buffers of its parts, and
    the buffer of a part can only reach `line` when the part lies within
    `reach` of it (the buffer distance, or the mitre-limit distance for
    lines). Intersected with `line`, the result therefore equals that of
    buffering the complete reference, at a cost that depends only on the
    parts near the line.
    """
    if tree is None or len(parts) == 0:
        return Polygon()
    # small margin against floating-point noise in the distance test
    idx = tree.query(line, predicate="dwithin", distance=reach * 1.01 + 1e-9)
    if len(idx) == 0:
        return Polygon()
    near = [parts[int(i)] for i in np.sort(idx)]
    if all(g.geom_type == "Point" for g in near):
        geom = MultiPoint(near)
    elif all(g.geom_type == "LineString" for g in near):
        geom = MultiLineString(near)
    else:
        geom = GeometryCollection(near)
    return buffer_pos(geom, tolerance, _SNAP_BUFFER_MITRE_LIMIT)


def _get_snapped_coordinates(
    coords: List[Tuple[float, float]],
    ref_border: LineString,
    ref_borders: List[LineString],
    ref_coords: List[Tuple[float, float]],
    snap_strategy: str,
    tolerance: float,
    angle_threshold_degrees: float = DEFAULT_ANGLE_THRESHOLD_DEGREES,
) -> List[Tuple[float, float]]:
    """
    Snaps a sequence of coordinates to reference geometries using optimized spatial lookups.

    This function iterates through vertices of a polyline and snaps them to a
    reference border or specific vertices. It optimizes performance by using an
    STRtree for nearest-neighbor lookups and pre-calculating buffers to avoid
    redundant geometric operations within the loop.

    Parameters
    ----------
    coords : list of tuple of float
        The input coordinates (vertices) to be snapped.
    ref_border : LineString
        The primary reference line used for snapping.
    ref_borders : list of LineString
        A collection of reference borders used for sub-linestring interpolation.
    ref_coords : list of tuple of float
        A list of (x, y) coordinates representing reference vertices.
    snap_strategy : str
        The snapping strategy to employ (e.g., 'PREFER_VERTICES').
    tolerance : float
        The maximum distance allowed for a coordinate to be snapped.

    Returns
    -------
    list of tuple of float
        A list of snapped coordinates, including interpolated vertices where
        snapping to a reference path was successful.
    """
    if not coords:
        return []

    coordinates = []

    # 1. Lazy spatial index on the parts of the reference border, for the
    # mixed case (only built when needed)
    border_parts = None
    border_parts_tree = None

    # Initialize Spatial Index (STRtree) for log(N) vertex lookups
    ref_vertices_objs = (
        list(shapely.points(np.asarray(ref_coords, dtype=float)))
        if len(ref_coords)
        else []
    )
    tree = STRtree(ref_vertices_objs) if ref_vertices_objs else None
    nearest_on_border = _NearestOnLines(ref_border) if not ref_border.is_empty else None
    if nearest_on_border is not None:
        nearest_on_border.prime(coords)
    end_vertices, angle_vertices = _get_reference_vertex_priority_sets(
        ref_borders, angle_threshold_degrees=angle_threshold_degrees
    )
    # Spatial index for nearest reference border lookup
    ref_lines_tree = STRtree(ref_borders) if ref_borders else None

    # 2. Cache the snapped start point for the first iteration
    p_start = Point(coords[0])
    p_start_snapped, bool_start_snapped, ref_vertices_start = _get_snapped_point(
        p_start,
        ref_border,
        tree,
        ref_vertices_objs,
        snap_strategy,
        tolerance,
        end_vertices=end_vertices,
        angle_vertices=angle_vertices,
        nearest_on_line=nearest_on_border,
    )

    for idx in range(1, len(coords)):
        p_end = Point(coords[idx])

        # Only snap the end point (the start point is carried over from the previous iteration)
        p_end_snapped, bool_end_snapped, ref_vertices_end = _get_snapped_point(
            p_end,
            ref_border,
            tree,
            ref_vertices_objs,
            snap_strategy,
            tolerance,
            end_vertices=end_vertices,
            angle_vertices=angle_vertices,
            nearest_on_line=nearest_on_border,
        )

        coordinates.append(p_start_snapped.coords[0])

        if not bool_start_snapped and not bool_end_snapped:
            # No snapping required for either point, proceed normally
            coordinates.append(p_end_snapped.coords[0])

        elif bool_start_snapped and bool_end_snapped:
            # Both points snapped: retrieve the path along the reference borders
            coordinates.extend(
                _get_sublinestring_coordinates(
                    p_end,
                    p_end_snapped,
                    p_start,
                    p_start_snapped,
                    ref_borders,
                    ref_lines_tree,
                    tolerance,
                )
            )
            coordinates.append(p_end_snapped.coords[0])

        else:
            # Mixed scenario: one point is snapped, the other is not
            line = LineString([p_start, p_end])

            # Buffer only the reference parts near this segment: identical
            # to buffering the whole reference where it meets the segment,
            # but independent of the size of the reference.
            if ref_vertices_start or ref_vertices_end:
                curr_ref_buffered = _buffer_parts_near(
                    line, ref_vertices_objs, tree, tolerance, tolerance
                )
            else:
                if border_parts is None:
                    border_parts = get_parts(ref_border)
                    border_parts_tree = STRtree(border_parts)
                curr_ref_buffered = _buffer_parts_near(
                    line,
                    border_parts,
                    border_parts_tree,
                    tolerance,
                    # a mitre join reaches up to mitre_limit x the distance
                    _SNAP_BUFFER_MITRE_LIMIT * tolerance,
                )
            intersected_line = safe_intersection(line, curr_ref_buffered)

            if (
                not intersected_line.is_empty
                and intersected_line.geom_type == "LineString"
            ):
                boundary = intersected_line.boundary.geoms
                first, last = boundary[0], boundary[-1]

                # Efficiently determine the midpoint for snapping
                p_mid = last if first == p_start else first if last == p_end else None

                if p_mid:
                    # p_mid lies on the edge of the tolerance zone, at
                    # exactly `tolerance` from the reference: without a
                    # margin, floating-point noise decides whether it snaps.
                    p_mid_snapped, _, _ = _get_snapped_point(
                        p_mid,
                        ref_border,
                        tree,
                        ref_vertices_objs,
                        snap_strategy,
                        tolerance + _SNAP_EDGE_MARGIN,
                        end_vertices=end_vertices,
                        angle_vertices=angle_vertices,
                        nearest_on_line=nearest_on_border,
                    )

                    if first == p_start:
                        coordinates.extend(
                            _get_sublinestring_coordinates(
                                p_mid,
                                p_mid_snapped,
                                p_start,
                                p_start_snapped,
                                ref_borders,
                                ref_lines_tree,
                                tolerance,
                            )
                        )
                        coordinates.append(p_mid_snapped.coords[0])
                    else:
                        coordinates.append(p_mid_snapped.coords[0])
                        coordinates.extend(
                            _get_sublinestring_coordinates(
                                p_end,
                                p_end_snapped,
                                p_mid,
                                p_mid_snapped,
                                ref_borders,
                                ref_lines_tree,
                                tolerance,
                            )
                        )

            coordinates.append(p_end_snapped.coords[0])

        # 3. Prepare for next iteration: current 'end' becomes next 'start'
        p_start = p_end
        p_start_snapped = p_end_snapped
        bool_start_snapped = bool_end_snapped
        ref_vertices_start = ref_vertices_end

    return coordinates


def _point_distance(x0, y0, x1, y1):
    """Distance between two points, computed like GEOS does for two Points
    (sqrt(dx * dx + dy * dy)), without creating shapely objects."""
    dx = x0 - x1
    dy = y0 - y1
    return sqrt(dx * dx + dy * dy)


class _NearestOnLines:
    """
    ``nearest_points(geometry, point)[0]`` for a large MultiLineString, via a
    spatial index on its parts.

    GEOS goes through the parts in order and keeps the first part with the
    smallest distance; the nearest point on that part is the same as on the
    whole geometry. With an index only the nearest parts are measured: the
    first one (lowest index) of the parts at the smallest distance is used.
    """

    def __init__(self, geometry: BaseGeometry):
        self.geometry = geometry
        self.parts = None
        self.tree = None
        if geometry.geom_type == "MultiLineString":
            parts = get_parts(geometry)
            if len(parts) > 1:
                self.parts = parts
                self.tree = STRtree(parts)

        self._known = {}

    def prime(self, coords) -> None:
        """Compute the nearest point for all ``coords`` at once (the same
        GEOS shortest-line calculation as ``point``, in bulk)."""
        xy = np.asarray(coords, dtype=float).reshape(-1, 2)
        if len(xy) == 0:
            return
        points = shapely.points(xy)
        if self.tree is None:
            targets = np.full(len(points), self.geometry, dtype=object)
        else:
            input_idx, tree_idx = self.tree.query_nearest(points, all_matches=True)
            if len(input_idx) == 0:
                return
            first = np.full(len(points), -1, dtype=np.int64)
            # lowest part index per input point (as in ``point``)
            order = np.lexsort((tree_idx, input_idx))
            input_sorted, tree_sorted = input_idx[order], tree_idx[order]
            starts = np.r_[0, np.flatnonzero(np.diff(input_sorted)) + 1]
            first[input_sorted[starts]] = tree_sorted[starts]
            found = first >= 0
            points, xy = points[found], xy[found]
            targets = self.parts[first[found]]
        nearest = shapely.get_point(shapely.shortest_line(targets, points), 0)
        for (x, y), p in zip(xy.tolist(), nearest):
            self._known[(x, y)] = p

    def point(self, point: Point) -> Point:
        known = self._known.get((point.x, point.y))
        if known is not None:
            return known
        if self.tree is None:
            return nearest_points(self.geometry, point)[0]
        hits = self.tree.query_nearest(point, all_matches=True)
        if len(hits) == 0:
            return nearest_points(self.geometry, point)[0]
        return nearest_points(self.parts[int(np.min(hits))], point)[0]


def _as_coord_tuple(point: Point) -> Tuple[float, float]:
    return (float(point.x), float(point.y))


def _angle_between_vectors_degrees(vec_a: np.ndarray, vec_b: np.ndarray) -> float:
    """
    Compute the unsigned angle in degrees between two vectors.
    Returns 180.0 for degenerate vectors.
    """
    norm_a = float(np.linalg.norm(vec_a))
    norm_b = float(np.linalg.norm(vec_b))
    if norm_a == 0.0 or norm_b == 0.0:
        return 180.0
    cos_theta = float(np.dot(vec_a, vec_b) / (norm_a * norm_b))
    cos_theta = float(np.clip(cos_theta, -1.0, 1.0))
    return float(np.degrees(np.arccos(cos_theta)))


def _vertex_angle_degrees(a, b, c) -> float:
    ab = np.array([a[0] - b[0], a[1] - b[1]], dtype=float)
    cb = np.array([c[0] - b[0], c[1] - b[1]], dtype=float)
    return _angle_between_vectors_degrees(ab, cb)


def _get_reference_vertex_priority_sets(
    ref_borders: List[LineString], angle_threshold_degrees: float
) -> Tuple[set, set]:
    """
    Build coordinate sets for prioritized reference vertices:
    1) end vertices of open lines
    2) angle vertices with interior angle <= threshold
    """
    end_vertices = set()
    angle_vertices = set()

    for border in ref_borders:
        if border is None or border.is_empty or border.geom_type == "Point":
            continue
        coords = get_coordinates(border)
        if len(coords) < 2:
            continue

        is_closed = bool(np.all(coords[0] == coords[-1]))
        unique_coords = coords[:-1] if is_closed else coords
        n = len(unique_coords)
        if n < 2:
            continue

        coord_list = unique_coords.tolist()
        if not is_closed:
            end_vertices.add(tuple(coord_list[0]))
            end_vertices.add(tuple(coord_list[-1]))

        if n < 3:
            continue

        # The angle at every vertex at once (vectors to the previous and the
        # next vertex); angles within 1e-6 degrees of the threshold are
        # computed again one by one, so that rounding never decides.
        indices = np.arange(n) if is_closed else np.arange(1, n - 1)
        here = unique_coords[indices]
        ab = unique_coords[(indices - 1) % n] - here
        cb = unique_coords[(indices + 1) % n] - here
        norm_a = np.sqrt(ab[:, 0] * ab[:, 0] + ab[:, 1] * ab[:, 1])
        norm_b = np.sqrt(cb[:, 0] * cb[:, 0] + cb[:, 1] * cb[:, 1])
        degenerate = (norm_a == 0.0) | (norm_b == 0.0)
        with np.errstate(divide="ignore", invalid="ignore"):
            cos_theta = (ab[:, 0] * cb[:, 0] + ab[:, 1] * cb[:, 1]) / (norm_a * norm_b)
        angles = np.degrees(np.arccos(np.clip(cos_theta, -1.0, 1.0)))
        angles[degenerate] = 180.0
        near = np.abs(angles - angle_threshold_degrees) <= 1e-6
        for k in np.flatnonzero(near):
            i = int(indices[k])
            angles[k] = _vertex_angle_degrees(
                coord_list[(i - 1) % n], coord_list[i], coord_list[(i + 1) % n]
            )
        for k in np.flatnonzero(angles <= angle_threshold_degrees):
            angle_vertices.add(tuple(coord_list[int(indices[k])]))

    return end_vertices, angle_vertices


def _get_sublinestring_coordinates(
    p_end,
    p_end_snapped,
    p_start,
    p_start_snapped,
    ref_borders,
    ref_lines_tree,
    tolerance,
):
    coordinates = []
    if p_start_snapped == p_end_snapped:
        return coordinates
    reference_border, distance = _closest_line_fast(ref_borders, ref_lines_tree, p_end)
    if reference_border is None or reference_border.is_empty:
        return coordinates
    distance_start_end = p_start.distance(p_end)
    line_substring = _get_line_substring(
        reference_border, p_start_snapped, p_end_snapped, distance_start_end
    )
    if line_substring is None or line_substring.is_empty:
        return coordinates
    (sx, sy), (ex, ey) = p_start.coords[0], p_end.coords[0]
    for line in list(to_multi(line_substring).geoms):
        for p in line.coords:
            # (distance to p_start + distance to p_end) / 2, as Point.distance
            if (
                _point_distance(p[0], p[1], sx, sy)
                + _point_distance(p[0], p[1], ex, ey)
            ) / 2 <= tolerance:
                coordinates.append(p)
    return coordinates


def _closest_line_fast(lines, lines_tree, point):
    if not lines:
        return None, -1
    if lines_tree is None:
        return closest_line(lines, point)
    nearest = lines_tree.nearest(point)
    if nearest is None:
        return None, -1
    if isinstance(nearest, (int, np.integer)):
        line = lines[int(nearest)]
    else:
        line = nearest
    return line, line.distance(point)


def geometric_equality(geom_a, geom_b, correction_distance, mitre_limit):
    return buffer_neg(
        safe_symmetric_difference(geom_a, geom_b),
        correction_distance,
        mitre_limit=mitre_limit,
    ).is_empty


def _get_line_substring(
    reference_border, p_start_snapped, p_end_snapped, distance_start_end
):
    if (
        reference_border is None
        or reference_border.is_empty
        or reference_border.geom_type
        not in ["LinearRing", "LineString", "MultiLineString"]
    ):
        return reference_border
    start_fraction = reference_border.project(p_start_snapped, normalized=True)
    end_fraction = reference_border.project(p_end_snapped, normalized=True)
    line_substring = substring(
        reference_border,
        start_dist=start_fraction,
        end_dist=end_fraction,
        normalized=True,
    )
    if line_substring.length > 1.5 * distance_start_end:

        if start_fraction < end_fraction:
            subline_a = substring(
                reference_border, start_dist=start_fraction, end_dist=0, normalized=True
            )
            subline_b = substring(
                reference_border, start_dist=100, end_dist=end_fraction, normalized=True
            )
        else:
            subline_a = substring(
                reference_border,
                start_dist=start_fraction,
                end_dist=100,
                normalized=True,
            )
            subline_b = substring(
                reference_border, start_dist=0, end_dist=end_fraction, normalized=True
            )

        sublines = [s for s in [subline_a, subline_b] if s.geom_type == "LineString"]
        line_substring_2 = line_merge(MultiLineString(sublines))
        if (
            line_substring_2.length < line_substring.length
            and line_substring_2.geom_type == "LineString"
        ):
            line_substring = line_substring_2
        if line_substring.length > 3 * distance_start_end:
            line_substring = LineString([p_start_snapped, p_end_snapped])
    return line_substring


def closest_line(lines, point):
    # get distances
    distance_list = [line.distance(point) for line in lines]
    if len(distance_list) == 0:
        return None, -1
    shortest_distance = min(distance_list)  # find the line closest to the point
    return (
        lines[distance_list.index(shortest_distance)],  # return the closest line
        shortest_distance,
    )  # return the distance to that line


def create_donut(geometry, distance):
    if distance == 0:
        return geometry
    inner_geometry = buffer_neg(geometry, distance)
    return safe_difference(geometry, inner_geometry)


def features_by_geometric_operation(
    list_input_geometries, list_input_ids, list_geometries, predicate="intersects"
):
    tree = STRtree(list_input_geometries)
    id_items = np.array(list_input_ids)
    arr_indices = tree.query(list_geometries, predicate=predicate)
    resulting_id_items = list(set(id_items.take(arr_indices[1])))
    # resulting_id_items = [str(element) for element in resulting_id_items]
    return resulting_id_items


def get_partitions(geom, delta):
    """
    Filters a computed grid of partitions (generated by `_grid_bounds`) based on
    intersection with a geometric object (`geom`).

    Args:
        geom (BaseGeometry): The geometric object to check for intersection
            with partitions.
        delta (float): The distance between partitions (same value used in
            `_grid_bounds`).

    Returns:
        list: A filtered list of Polygon objects representing the partitions
            overlapping the original geometric object.
    """
    ##259 Research around optimization of partitioning
    partitions = _grid_bounds(geom, delta)
    if not partitions:
        return []
    # Not prep(geom): that prepares the (possibly shared) geometry in place.
    hits = STRtree(partitions).query(geom, predicate="intersects")
    return [partitions[i] for i in sorted(hits)]


def get_shape_index(area, perimeter):
    if area > 0 and perimeter > 0:
        return 4 * pi * (area / (perimeter**2))
    else:
        return -1


def fill_and_remove_gaps(input_geometry, buffer_value):
    """
    Fill the holes and remove the narrow parts of a (multi)polygon.

    Every hole that is narrower than ``buffer_value`` (it vanishes under a negative
    buffer of that size) is filled. Every part whose exterior is narrower than
    ``buffer_value`` is removed, whatever its position in the multipolygon: the
    result does not depend on the order of the parts.

    Exception: when every part is narrower than ``buffer_value`` (f.e. a single
    narrow polygon), no part is removed, so the geometry is never emptied.

    Parameters
    ----------
    input_geometry : shapely.geometry.base.BaseGeometry
        Polygon or MultiPolygon.
    buffer_value : float
        Width limit (in CRS units): holes and parts narrower than this are cleaned.

    Returns
    -------
    shapely.geometry.base.BaseGeometry
        The cleaned geometry.
    """
    cleaned_geometry = input_geometry
    parts = list(get_parts(input_geometry))
    exteriors = [polygons([get_exterior_ring(part)])[0] for part in parts]
    is_narrow = [
        not exterior.is_empty and buffer_neg(exterior, buffer_value).is_empty
        for exterior in exteriors
    ]
    remove_narrow_parts = not all(is_narrow)
    for part, exterior_polygon, narrow in zip(parts, exteriors, is_narrow):
        if remove_narrow_parts and narrow:
            cleaned_geometry = safe_difference(cleaned_geometry, exterior_polygon)
            # Its holes are gone with it: do not add them back as islands.
            continue
        num_interior_rings = get_num_interior_rings(part)
        if num_interior_rings > 0:
            ix = 0
            while ix < num_interior_rings:
                interior_ring = get_interior_ring(part, ix)
                interior_polygon = polygons([interior_ring])[0]

                empty_buffered_interior_ring = buffer_neg(
                    interior_polygon, buffer_value
                ).is_empty
                if empty_buffered_interior_ring:
                    cleaned_geometry = safe_union(cleaned_geometry, interior_polygon)
                ix = ix + 1
    return cleaned_geometry


def get_bbox(geometry):
    """
    Get the BBOX (string) of a shapely geometry
    """
    return str(geometry.bounds).strip("()").replace(" ", "")


def geojson_to_multi(geojson):
    """
    Transforms a geojson: Checks if there are single-geometry-features and transforms them into Multi-geometries, so all objects are of type 'Multi' (or null-geometry).
    It is important that geometry-type is consitent (f.e. in QGIS) to show and style the geojson-layer
    """

    if geojson is None or "features" not in geojson or geojson["features"] is None:
        return geojson
    for f in geojson["features"]:
        if f["geometry"] is None:
            continue
        if f["geometry"]["type"] == "Polygon":
            f["geometry"] = {
                "type": "MultiPolygon",
                "coordinates": [f["geometry"]["coordinates"]],
            }
        elif f["geometry"]["type"] == "LineString":
            f["geometry"] = {
                "type": "MultiLineString",
                "coordinates": [f["geometry"]["coordinates"]],
            }
        elif f["geometry"]["type"] == "Point":
            f["geometry"] = {
                "type": "MultiPoint",
                "coordinates": [f["geometry"]["coordinates"]],
            }
    return geojson


def _iter_collection_members(geometry):
    """Yield the members of a ``GeometryCollection``, flattening nested collections.

    Multi-part members (``MultiPoint``, ``MultiLineString``, ``MultiPolygon``)
    are yielded as-is; only (nested) ``GeometryCollection`` members are
    descended into.
    """
    for geom in geometry.geoms:
        if type(geom) is GeometryCollection:
            yield from _iter_collection_members(geom)
        else:
            yield geom


_TO_MULTI_TYPES = {
    "Point": (Point, MultiPoint),
    "MultiPoint": (Point, MultiPoint),
    "LineString": (LineString, MultiLineString),
    "MultiLineString": (LineString, MultiLineString),
    "Polygon": (Polygon, MultiPolygon),
    "MultiPolygon": (Polygon, MultiPolygon),
}


def to_multi(geometry, geomtype=None):
    """
    Converts a Shapely geometry to its corresponding multi-variant.

    Parameters
    ----------
    geometry : shapely.geometry.base.BaseGeometry or None
        The input geometry to be converted.
    geomtype : str, optional
        The type of geometry to extract and convert: 'Point', 'LineString',
        'Polygon' (or their 'Multi...' names). If None (default), the geometry
        is converted to its own multi-variant.

    Returns
    -------
    shapely.geometry.base.BaseGeometry or None
        The converted multi-geometry; None if `geometry` is None.

    Notes
    -----
    Behaviour for mixed-type input (a ``GeometryCollection``):

    - Nested ``GeometryCollection`` members are flattened recursively, so no
      member is lost because of nesting.
    - With a `geomtype`, only the members of that type are kept (single and
      multi-part members alike, e.g. both ``LineString`` and
      ``MultiLineString`` for 'LineString'); all other members are dropped.
      The result is a (possibly empty) multi-geometry of that type. A
      non-collection geometry of another type also gives an empty
      multi-geometry of the requested type.
    - With `geomtype` None, the result is a flat ``GeometryCollection`` in
      which every point, line and polygon member is replaced by its
      multi-variant; member order is kept.

    Raises
    ------
    TypeError
        If `geomtype` is None and the geometry type is not supported, or if
        `geomtype` is not one of the supported names.

    Examples
    --------
    >>> from shapely.geometry import Point, LineString, Polygon, GeometryCollection
    >>> point = Point(1, 1)
    >>> line = LineString([(0, 0), (1, 1)])
    >>> polygon = Polygon([(0, 0), (1, 1), (1, 0)])
    >>> collection = GeometryCollection([point, line, polygon])
    >>> to_multi(point, 'Point').geom_type
    'MultiPoint'
    >>> to_multi(line, 'LineString').geom_type
    'MultiLineString'
    >>> to_multi(polygon, 'Polygon').geom_type
    'MultiPolygon'
    >>> to_multi(collection, 'Point').geom_type
    'MultiPoint'
    >>> nested = GeometryCollection([point, GeometryCollection([line])])
    >>> len(to_multi(nested, 'LineString').geoms)
    1
    >>> to_multi(collection).geom_type
    'GeometryCollection'
    """
    if geometry is None:
        return geometry
    if geomtype is not None:
        if geomtype not in _TO_MULTI_TYPES:
            raise TypeError("Geometry type not supported: {}".format(geomtype))
        single_cls, multi_cls = _TO_MULTI_TYPES[geomtype]
        if isinstance(geometry, single_cls):
            return multi_cls([geometry])
        if isinstance(geometry, multi_cls):
            return geometry
        if isinstance(geometry, GeometryCollection):
            parts = []
            for geom in _iter_collection_members(geometry):
                if isinstance(geom, single_cls):
                    parts.append(geom)
                elif isinstance(geom, multi_cls):
                    parts.extend(geom.geoms)
            return multi_cls(parts)
        return multi_cls()

    if isinstance(geometry, Point):
        return MultiPoint([geometry]) if not geometry.is_empty else MultiPoint()
    if isinstance(geometry, LineString):
        return (
            MultiLineString([geometry]) if not geometry.is_empty else MultiLineString()
        )
    if isinstance(geometry, Polygon):
        return MultiPolygon([geometry]) if not geometry.is_empty else MultiPolygon()
    if isinstance(geometry, (MultiPoint, MultiLineString, MultiPolygon)):
        return geometry  # Already a multi-variant
    if isinstance(geometry, GeometryCollection):
        multi_geoms = []
        for geom in _iter_collection_members(geometry):
            if isinstance(geom, Point):
                multi_geoms.append(MultiPoint([geom]))
            elif isinstance(geom, LineString):
                multi_geoms.append(MultiLineString([geom]))
            elif isinstance(geom, Polygon):
                multi_geoms.append(MultiPolygon([geom]))
            elif isinstance(geom, (MultiPoint, MultiLineString, MultiPolygon)):
                multi_geoms.append(geom)
        return GeometryCollection(multi_geoms)
    raise TypeError("Geometry type not supported: {}".format(type(geometry)))


def _get_snapped_point(
    point: Point,
    ref_line: LineString,
    ref_coords_tree: STRtree,
    ref_vertices_objs: List[Point],
    snap_strategy: str,
    tolerance: float,
    end_vertices: set = None,
    angle_vertices: set = None,
    nearest_on_line: "_NearestOnLines" = None,
) -> Tuple[Point, bool, bool]:
    """
    Determines the nearest point to the input from a reference line or spatial tree.

    This function optimizes the snapping process by using a pre-computed STRtree
    for vertex lookups and compares distances between the nearest point on a
    line versus the nearest vertex to determine the best snapping candidate.

    Parameters
    ----------
    point : Point
        The source point to be snapped.
    ref_line : LineString
        The reference line geometry to snap onto.
    ref_coords_tree : STRtree
        A spatial index tree containing the reference vertices for fast lookup.
    ref_vertices_objs : list of Point
        The original list of Point objects used to build the STRtree,
        required for index-based lookups in certain Shapely versions.
    snap_strategy : str
        The snapping logic to apply (e.g., 'PREFER_VERTICES', 'ONLY_VERTICES').
    tolerance : float
        The maximum distance allowed for a successful snap.

    Returns
    -------
    p_snapped : Point
        The resulting point (either the original, or the snapped location).
    snapped : bool
        True if the point was moved/snapped within the tolerance.
    is_vertex : bool
        True if the point was snapped specifically to a vertex.
    """
    p_nearest_line = None
    p_nearest_vertex = None
    dist_line = float("inf")
    dist_vertex = float("inf")

    # 1. Check proximity to the reference line
    if not ref_line.is_empty:
        # p_on_line is the projection of the point onto the line
        if nearest_on_line is not None:
            p_on_line = nearest_on_line.point(point)
        else:
            p_on_line, _ = nearest_points(ref_line, point)
        dist_line = p_on_line.distance(point)
        p_nearest_line = p_on_line

    # 2. Check proximity to vertices using the STRtree index
    if ref_coords_tree is not None:
        if snap_strategy == SnapStrategy.PREFER_ENDS_AND_ANGLES:
            candidate_vertices = []
            try:
                hits = ref_coords_tree.query(
                    point, predicate="dwithin", distance=tolerance
                )
                for h in hits:
                    if isinstance(h, (int, np.integer)):
                        candidate_vertices.append(ref_vertices_objs[int(h)])
                    else:
                        candidate_vertices.append(h)
            except Exception:
                pass

            if candidate_vertices:
                end_vertices = end_vertices or set()
                angle_vertices = angle_vertices or set()

                def _priority(candidate: Point):
                    coord = _as_coord_tuple(candidate)
                    if coord in end_vertices:
                        rank = 0
                    elif coord in angle_vertices:
                        rank = 1
                    else:
                        rank = 2
                    return rank, float(candidate.distance(point))

                p_nearest_vertex = min(candidate_vertices, key=_priority)
                dist_vertex = p_nearest_vertex.distance(point)
            else:
                result = ref_coords_tree.nearest(point)
                if isinstance(result, (int, np.integer)):
                    p_nearest_vertex = ref_vertices_objs[result]
                else:
                    p_nearest_vertex = result
                dist_vertex = p_nearest_vertex.distance(point)
        else:
            result = ref_coords_tree.nearest(point)

            # Handle index-based return (Shapely < 2.0 or specific configurations)
            # vs object-based return (Shapely 2.0+)
            if isinstance(result, (int, np.integer)):
                p_nearest_vertex = ref_vertices_objs[result]
            else:
                p_nearest_vertex = result

            dist_vertex = p_nearest_vertex.distance(point)

    # 3. Determine the closest candidate across both features
    # Start with the line as the candidate, override if vertex is closer
    p_final_nearest = p_nearest_line
    if dist_vertex < dist_line:
        p_final_nearest = p_nearest_vertex

    # 4. Apply the snapping strategy rules
    return _snapped_point_by_snapstrategy(
        point, p_final_nearest, p_nearest_vertex, snap_strategy, tolerance
    )


def _snapped_point_by_snapstrategy(
    p, p_nearest, p_nearest_vertices, snap_strategy, tolerance
):
    p_snapped = p
    snapped = False
    ref_vertices = False
    if p_nearest is None:
        return p_snapped, snapped, ref_vertices
    if snap_strategy == SnapStrategy.NO_PREFERENCE:
        if p.distance(p_nearest) <= tolerance:
            p_snapped = p_nearest
            snapped = True
        else:
            p_snapped = p
    elif snap_strategy == SnapStrategy.ONLY_VERTICES:
        if (
            p_nearest_vertices is not None
            and p.distance(p_nearest_vertices) <= tolerance
        ):
            p_snapped = p_nearest_vertices
            snapped = True
            ref_vertices = True
        else:
            p_snapped = p
    elif snap_strategy == SnapStrategy.PREFER_VERTICES:
        if (
            p_nearest_vertices is not None
            and p.distance(p_nearest_vertices) <= tolerance
        ):
            p_snapped = p_nearest_vertices
            snapped = True
            ref_vertices = True
        elif p.distance(p_nearest) <= tolerance:
            p_snapped = p_nearest
            snapped = True
        else:
            p_snapped = p
    elif snap_strategy == SnapStrategy.PREFER_ENDS_AND_ANGLES:
        if (
            p_nearest_vertices is not None
            and p.distance(p_nearest_vertices) <= tolerance
        ):
            p_snapped = p_nearest_vertices
            snapped = True
            ref_vertices = True
        elif p.distance(p_nearest) <= tolerance:
            p_snapped = p_nearest
            snapped = True
        else:
            p_snapped = p
    return p_snapped, snapped, ref_vertices


def extract_points_lines_from_geometry(geometry: ShapelyGeometry) -> GeometryCollection:
    """
    Recursively extracts all Points and LineStrings from a Shapely geometry object.

    Polygons are converted to their exterior and interior rings as LineStrings.
    Multi-geometries and GeometryCollections are traversed completely.

    Args:
        geometry: A Shapely geometry object (e.g., Point, Polygon, GeometryCollection).

    Returns:
        A GeometryCollection containing all extracted Point and LineString objects.
        Returns an empty GeometryCollection if the input geometry is empty.
    """
    extracted_geometries: List[base.BaseGeometry] = []

    if geometry.is_empty:
        # Return an empty GeometryCollection for an empty input
        return GeometryCollection()

    if isinstance(geometry, Polygon):
        # Convert Polygon to its exterior and interior rings (LineStrings)
        extracted_geometries.append(LineString(geometry.exterior.coords))
        for interior in geometry.interiors:
            extracted_geometries.append(LineString(interior.coords))

    elif isinstance(geometry, LineString):
        # LineString is returned as is
        extracted_geometries.append(geometry)

    elif isinstance(
        geometry, (MultiPoint, MultiPolygon, MultiLineString, GeometryCollection)
    ):
        # Recursively process components of collections/multi-geometries
        for geom in geometry.geoms:
            # We use .geoms to flatten the result from the recursive call
            extracted_geometries.extend(extract_points_lines_from_geometry(geom).geoms)

    elif isinstance(geometry, Point):
        # Point is returned as is
        extracted_geometries.append(geometry)

    # Return the collected geometries as a single GeometryCollection
    return GeometryCollection(extracted_geometries)


def require_crs(crs):
    """
    Check that a CRS was given explicitly and return it unchanged.

    brdr has no default CRS: the user always chooses the CRS of the data
    (e.g. "EPSG:3812" for Belgian Lambert 2008 or "EPSG:31370" for Belgian
    Lambert72). brdr never reprojects.

    Raises
    ------
    ValueError
        If `crs` is None or empty.
    """
    if crs is None or (isinstance(crs, str) and not crs.strip()):
        raise ValueError(
            "A CRS is required: pass the CRS of your data explicitly, e.g. "
            "crs='EPSG:3812' (Belgian Lambert 2008) or crs='EPSG:31370' "
            "(Belgian Lambert72). brdr does not reproject."
        )
    return crs


def to_crs(crs_input):
    """
    Converts a CRS input in any common format to a pyproj CRS

    Parameters:
        crs_input (int | str): A CRS code or name in any format, such as an integer (e.g., 4326),
                               a string like "EPSG:31370", "urn:ogc:def:crs:EPSG::3857", or "WGS 84".

    Returns:
        pyproj CRS object
    """
    try:
        crs = pyproj.CRS.from_user_input(crs_input)
        return crs
    except Exception as e:
        raise ValueError(f"Error interpreting CRS: {e}") from e


def from_crs(crs, format="uri"):
    """
    Converts a pyproj.CRS object to a specific representation.

    Parameters:
        crs (pyproj.CRS): A CRS object from pyproj.
        format (str): The desired output format. Options:
            - "uri": Returns the OGC http URI, e.g.
              "http://www.opengis.net/def/crs/EPSG/0/3812".
            - "id": Returns the EPSG integer code if available.
            - "epsg": Returns the authority string in the format "EPSG:xxxx".

    Returns:
        str | int | None:
            - str for "uri" or "epsg"
            - int for "id"
            - None if the requested representation is not available.

    Raises:
        ValueError: If conversion fails.
    """

    try:
        if format == "uri":
            auth = crs.to_authority()
            # return f"urn:ogc:def:crs:{auth[0]}::{auth[1]}"
            return f"http://www.opengis.net/def/crs/{auth[0]}/0/{auth[1]}"
        elif format == "id":
            return crs.to_epsg()
        elif format == "epsg":
            auth = crs.to_authority()
            return str(auth[0]) + ":" + str(auth[1])
    except Exception as e:
        raise ValueError(f"Error converting CRS: {e}") from e


def multilinestring_multipoint_from_reference_intersection(reference_intersection):
    """
    Split a reference intersection into its linear and its point parts.

    Parameters
    ----------
    reference_intersection : shapely.geometry.base.BaseGeometry
        Intersection of the reference with the (buffered) thematic geometry.
        Polygonal parts contribute their boundary. Members of a
        ``GeometryCollection`` are handled recursively, so nested (and empty)
        collections are supported.

    Returns
    -------
    tuple[shapely.geometry.base.BaseGeometry, shapely.geometry.base.BaseGeometry]
        The linear part (multi-variant) and the point part (multi-variant).

    Raises
    ------
    TypeError
        If the geometry (or a member of a collection) is of a type that is not
        a point, line, polygon or collection.
    """
    if isinstance(reference_intersection, (LineString, MultiLineString)):
        return to_multi(reference_intersection), MultiPoint()
    if isinstance(reference_intersection, (Point, MultiPoint)):
        return MultiLineString(), to_multi(reference_intersection)
    if isinstance(reference_intersection, (Polygon, MultiPolygon)):
        return to_multi(reference_intersection.boundary), MultiPoint()
    if isinstance(reference_intersection, GeometryCollection):
        lines = []
        points = []
        for geom in reference_intersection.geoms:
            if isinstance(geom, GeometryCollection):
                # Nested collection (e.g. a GeometryCollection passed in
                # directly): flatten it instead of dropping its parts.
                geom_lines, geom_points = (
                    multilinestring_multipoint_from_reference_intersection(geom)
                )
                lines.append(geom_lines)
                points.append(geom_points)
            elif isinstance(geom, (Point, MultiPoint)):
                points.append(geom)
            elif isinstance(geom, (LineString, MultiLineString)):
                lines.append(geom)
            elif isinstance(geom, (Polygon, MultiPolygon)):
                lines.append(geom.boundary)
            else:
                raise TypeError(
                    f"Geometry type {geom.geom_type} not valid in a reference "
                    "intersection"
                )
        return to_multi(safe_unary_union(lines)), to_multi(safe_unary_union(points))

    raise TypeError("Reference could not be interpreted")


def gml_response_to_geojson(url, params, timeout=60):
    """
    Fetches a GML (Geography Markup Language) response from a URL,
    reads it using GeoPandas, and converts the result to
    GeoJSON format (as a Python dictionary).

    Args:
        url (str): The URL to fetch the GML data from (e.g., a WFS endpoint).
        params (dict): The parameters to be sent with the GET request
                       (e.g., service, version, request, typeName).

    Returns:
        dict: The geographical data in GeoJSON format.

    Raises:
        requests.exceptions.HTTPError: If the HTTP request fails.
        fiona.errors.DriverError: If the GML data cannot be read correctly.
    """
    # Fetch the GML response
    response = requests.get(url, params, timeout=timeout)
    response.raise_for_status()
    content = response.content

    read_attempts = [
        {"driver": "GML"},
        {"driver": "GML", "engine": "fiona"},
        {},
    ]

    last_exc = None

    # 1) Try reading directly from bytes
    for kwargs in read_attempts:
        try:
            gdf = gpd.read_file(BytesIO(content), **kwargs)
            return geodataframe_to_geojson(gdf)
        except Exception as exc:
            last_exc = exc

    # 2) Fallback: write bytes to temporary .gml file and read explicitly
    tmp_path = None
    try:
        with tempfile.NamedTemporaryFile(delete=False, suffix=".gml") as tmp:
            tmp.write(content)
            tmp_path = tmp.name

        for kwargs in read_attempts:
            try:
                gdf = gpd.read_file(tmp_path, **kwargs)
                return geodataframe_to_geojson(gdf)
            except Exception as exc:
                last_exc = exc
    finally:
        if tmp_path and os.path.exists(tmp_path):
            os.remove(tmp_path)

    # 3) Fallback: let GDAL WFS driver fetch/parse the source directly
    try:
        query = urlencode(params or {}, doseq=True)
        full_url = f"{url}{'&' if '?' in url else '?'}{query}" if query else url

        wfs_read_attempts = [
            {"path": f"WFS:{full_url}", "kwargs": {"driver": "WFS"}},
            {"path": full_url, "kwargs": {"driver": "WFS"}},
            {"path": f"WFS:{full_url}", "kwargs": {"driver": "WFS", "engine": "fiona"}},
            {"path": full_url, "kwargs": {"driver": "WFS", "engine": "fiona"}},
            {"path": full_url, "kwargs": {}},
        ]

        for attempt in wfs_read_attempts:
            try:
                gdf = gpd.read_file(attempt["path"], **attempt["kwargs"])
                return geodataframe_to_geojson(gdf)
            except Exception as exc:
                last_exc = exc
    except Exception as exc:
        last_exc = exc

    # All attempts failed
    raise last_exc


def total_vertex_distance(geom1, geom2, bidirectional=True) -> float:
    """
    Mean distance of the vertices of ``geom1`` to ``geom2`` (and, when
    ``bidirectional``, of the vertices of ``geom2`` to ``geom1``).

    The distances of all vertices are computed in one vectorised call; they
    are added one by one, in vertex order, so the result is the same float as
    with a distance call per vertex.
    """
    vertices1 = get_coordinates(geom1)
    total_distance = _sum_in_order(shapely.distance(shapely.points(vertices1), geom2))
    len_vertices = len(vertices1)

    if bidirectional:
        vertices2 = get_coordinates(geom2)
        total_distance = total_distance + _sum_in_order(
            shapely.distance(shapely.points(vertices2), geom1)
        )
        len_vertices = len_vertices + len(vertices2)

    return total_distance / len_vertices


def _sum_in_order(values) -> float:
    # Left-to-right float addition from 0.0 (not numpy's pairwise sum).
    total = 0.0
    for value in values.tolist():
        total += value
    return total
