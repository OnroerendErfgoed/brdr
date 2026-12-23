"""Module-level helpers shared by the processors (buffering, equality cache, context)."""

import hashlib
import threading
from collections import OrderedDict

import numpy as np
from shapely import LinearRing
from shapely import STRtree
from shapely import buffer as shapely_buffer
from shapely import get_parts
from shapely.geometry.linestring import LineString

from brdr.geometry.operations import buffer_pos
from brdr.geometry.shapes import geometric_equality
from brdr.geometry.operations import safe_difference
from brdr.geometry.operations import safe_unary_union
from brdr.geometry.convert import to_multi
from brdr.typings import NO_REFERENCE_CONTEXT
from brdr.typings import ReferenceContext


def _ring_as_line(geom):
    """
    Return a ``LinearRing`` as an (equivalent, closed) ``LineString``.

    Processors can return a ``LinearRing`` for a closed line (e.g. the network
    processor for a closed TopoJSON arc). Shapely reports it with geom_type
    'LinearRing', so post-processing must see it as a ``LineString`` to take
    the line branch instead of the polygon branch (#402). Other geometries
    are returned unchanged.
    """
    if isinstance(geom, LinearRing):
        return LineString(geom.coords)
    return geom


def _to_multi_network_fast(geom):
    """
    Network helper: avoid expensive union/validation when geometry is already
    a simple point/line multi-variant. Keeps behavior equivalent for common cases.
    """
    if geom is None:
        return to_multi(geom)
    if geom.is_empty:
        return to_multi(geom)
    if geom.geom_type in {
        "Point",
        "MultiPoint",
        "LineString",
        "LinearRing",
        "MultiLineString",
        "GeometryCollection",
        "Polygon",
        "MultiPolygon",
    }:
        return to_multi(geom)
    return to_multi(safe_unary_union(geom))


def _buffer_parts(geom, distance, mitre_limit=5):
    """
    `buffer_pos` of a multi-part geometry, computed per part and then merged.

    The buffer of a collection is the union of the buffers of its parts, so
    the result is the same; for many small parts (the noded reference lines
    of the network processor) this is several times faster than one buffer.
    """
    parts = get_parts(geom)
    if len(parts) <= 1:
        return buffer_pos(geom, distance, mitre_limit)
    return safe_unary_union(
        list(
            shapely_buffer(parts, distance, join_style="mitre", mitre_limit=mitre_limit)
        )
    )


class _EqualityCache:
    """
    Bounded, thread-safe cache of `geometric_equality` answers.

    `predict`/`evaluate` compute many relevant distances per feature and
    often get the same preliminary result for consecutive distances; the
    check against the original geometry was then computed again each time.
    The answer depends only on both geometries and the parameters, so a
    cached answer is the same answer. The key is a digest of the WKB of
    both geometries (exact coordinates) plus the parameters.
    """

    def __init__(self, maxsize=2048):
        self._maxsize = maxsize
        self._data = OrderedDict()
        self._lock = threading.Lock()

    @staticmethod
    def _digest(geom):
        return hashlib.blake2b(geom.wkb, digest_size=20).digest()

    def equal(self, geom_a, geom_b, correction_distance, mitre_limit):
        key = (
            self._digest(geom_a),
            self._digest(geom_b),
            correction_distance,
            mitre_limit,
        )
        with self._lock:
            answer = self._data.get(key)
            if answer is not None:
                self._data.move_to_end(key)
                return answer
        answer = geometric_equality(
            geom_a,
            geom_b,
            correction_distance=correction_distance,
            mitre_limit=mitre_limit,
        )
        with self._lock:
            self._data[key] = answer
            if len(self._data) > self._maxsize:
                self._data.popitem(last=False)
        return answer


_EQUALITY_CACHE = _EqualityCache()


def _difference_with_part_buffers(geom, parts_geom, distance, mitre_limit=5):
    """
    ``geom`` minus the `buffer_pos` of ``parts_geom``, without merging the
    buffers: the buffer of every part that meets ``geom`` is subtracted in
    turn.

    The result is the same set as subtracting the merged buffer
    (`_buffer_parts`), and much faster for many parts (the network processor:
    the noded reference lines near a feature), but not always bit-identical:
    where the line crosses a buffer edge the coordinates can differ in the
    last bits (measured: at most a few nanometres).
    """
    parts = get_parts(parts_geom)
    if len(parts) <= 1:
        return safe_difference(geom, buffer_pos(parts_geom, distance, mitre_limit))
    buffers = shapely_buffer(
        parts, distance, join_style="mitre", mitre_limit=mitre_limit
    )
    result = geom
    for index in np.sort(STRtree(buffers).query(geom, predicate="intersects")):
        result = safe_difference(result, buffers[index])
        if result.is_empty:
            break
    return result


# The result fields that depend on the relevant distance itself, also when
# the result is the same (see `BaseProcessor.derive_process_result`).
RELEVANT_RESULT_KEYS = ("result_relevant_intersection", "result_relevant_diff")


def _context(kwargs: dict) -> ReferenceContext:
    """The `ReferenceContext` in the keyword arguments of `_process_core`."""
    return kwargs.get("reference_context") or NO_REFERENCE_CONTEXT
