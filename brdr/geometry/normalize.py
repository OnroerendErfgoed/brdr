"""Input normalisation: geometry families, Z/M handling, fixed precision, `LocalClipper`."""

import contextlib
import contextvars
import functools
import logging

import numpy as np
import shapely
from shapely import GEOSException
from shapely import force_2d
from shapely import make_valid
from shapely.geometry import (
    Point,
    LineString,
    Polygon,
    MultiPoint,
    MultiLineString,
    MultiPolygon,
    GeometryCollection,
    box,
)
from shapely.geometry.base import BaseGeometry

from brdr.logger import get_logger
from brdr.logger import LOGGER
from brdr.logger import report
from brdr.geometry.validity import _remember_validity, is_valid_cached
from brdr.geometry.operations import safe_intersection

log = get_logger(__name__)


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
