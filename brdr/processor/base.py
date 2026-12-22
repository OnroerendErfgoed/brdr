"""Shared helpers and the processor base class."""

import hashlib
import threading
from abc import ABC
from collections import OrderedDict
from typing import List
from typing import Any

import numpy as np
from shapely import GeometryCollection
from shapely import LinearRing
from shapely import STRtree
from shapely import MultiLineString
from shapely import MultiPolygon
from shapely import Point
from shapely import Polygon
from shapely import buffer as shapely_buffer
from shapely import get_dimensions
from shapely import get_parts
from shapely import line_merge
from shapely import normalize
from shapely import remove_repeated_points
from shapely.geometry.base import BaseGeometry
from shapely.geometry.linestring import LineString

from brdr.configs import ProcessorConfig
from brdr.constants import REMARK_FIELD_NAME
from brdr.enums import OpenDomainStrategy
from brdr.enums import ProcessRemark
from brdr.feature_data import AlignerFeatureCollection
from brdr.geometry_utils import buffer_neg
from brdr.geometry_utils import buffer_neg_pos
from brdr.geometry_utils import buffer_pos
from brdr.geometry_utils import ensure_valid
from brdr.geometry_utils import extract_points_lines_from_geometry
from brdr.geometry_utils import fill_and_remove_gaps
from brdr.geometry_utils import geometric_equality
from brdr.geometry_utils import get_shape_index
from brdr.geometry_utils import safe_difference
from brdr.geometry_utils import safe_intersection
from brdr.geometry_utils import safe_intersects
from brdr.geometry_utils import safe_symmetric_difference
from brdr.geometry_utils import safe_unary_union
from brdr.geometry_utils import safe_union
from brdr.geometry_utils import to_multi
from brdr.graph_utils import _build_reference_segment_index
from brdr.logger import Logger
from brdr.typings import NO_REFERENCE_CONTEXT
from brdr.typings import ProcessResult
from brdr.typings import ReferenceContext
from brdr.utils.common import _warn_deprecated
from brdr.utils.common import union_process_result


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

_LEGACY_CONTEXT_KWARGS = {
    "reference_candidates": "candidates",
    "reference_elements_candidates": "elements",
    "reference_union_candidates": "union",
}


def _context(kwargs: dict) -> ReferenceContext:
    """The `ReferenceContext` in the keyword arguments of `_process_core`."""
    return kwargs.get("reference_context") or NO_REFERENCE_CONTEXT


def _reference_context_from_kwargs(kwargs: dict) -> ReferenceContext:
    """
    Take the reference preselection out of the keyword arguments of
    `BaseProcessor.process`: ``reference_context``, or the separate
    arguments of brdr <= 0.18 (deprecated).
    """
    context = kwargs.pop("reference_context", None)
    legacy = {
        field: kwargs.pop(name)
        for name, field in _LEGACY_CONTEXT_KWARGS.items()
        if name in kwargs
    }
    if any(value is not None for value in legacy.values()):
        # stacklevel 4: the caller of BaseProcessor.process
        _warn_deprecated(
            "reference_candidates/reference_elements_candidates/"
            "reference_union_candidates=",
            "reference_context=ReferenceContext(...)",
            stacklevel=4,
        )
        if context is None:
            context = ReferenceContext(**legacy)
    return context if context is not None else NO_REFERENCE_CONTEXT


class BaseProcessor(ABC):
    """
    Abstract base class for geometric alignment processors.

    The processor is responsible for the core alignment logic between thematic
    geometries and reference data. It provides a standardized pipeline for
    processing, cleaning, and validating resulting geometries.

    Attributes
    ----------
    config : ProcessorConfig
        Configuration object containing thresholds and strategy settings.
    feedback : Any, optional
        Feedback mechanism for reporting progress or logs.
    logger : Logger
        Internal logger for debugging and user feedback.
    """

    def __init__(self, config: ProcessorConfig, feedback: Any = None):
        """
        Initializes the BaseProcessor.

        Parameters
        ----------
        config : ProcessorConfig
            Configuration settings for the alignment engine.
        feedback : Any, optional
            Optional feedback handler for the processing status.
        """
        self.feedback = feedback
        self.logger = Logger(feedback)
        self.config = config
        self._polygonal_reference_union_cache = None
        self._delegates = {}

    def _delegate(self, processor_class):
        """
        A reused instance of a processor this one delegates to, so that its
        caches survive between calls. Recreated when this processor's config
        or feedback was replaced.
        """
        delegates = self.__dict__.setdefault("_delegates", {})
        delegate = delegates.get(processor_class)
        if (
            delegate is None
            or delegate.config is not self.config
            or delegate.feedback is not self.feedback
        ):
            delegate = processor_class(self.config, self.feedback)
            delegates[processor_class] = delegate
        return delegate

    def process(
        self,
        *,
        correction_distance: float,
        reference_data: AlignerFeatureCollection,
        input_geometry: BaseGeometry,
        mitre_limit: float,
        relevant_distance: float,
        **kwargs: Any,
    ) -> ProcessResult:
        """
        Align a single geometry to the reference layer.

        Handles what is common to all processors (validating the input and
        scoping to an optional ``processing_area``) and delegates the
        alignment itself to `_process_core`, which subclasses implement.

        Parameters
        ----------
        correction_distance : float
            Small buffer distance used to filter out geometric noise.
        reference_data : AlignerFeatureCollection
            The collection of reference geometries (the 'target').
        input_geometry : BaseGeometry
            The thematic geometry to be aligned.
        mitre_limit : float
            The mitre limit used for buffering operations.
        relevant_distance : float
            The maximum distance within which alignment should occur.
        **kwargs
            Passed on to `_process_core`, e.g. ``thematic_data``,
            ``thematic_id`` and ``perf_collector``.
            ``reference_context`` is the `ReferenceContext` preselected by
            the Aligner (see `build_reference_context`); processors query the
            reference data themselves for what it does not hold.
            ``processing_area`` limits the alignment to that area; the rest
            of the geometry is kept unchanged.

        Returns
        -------
        ProcessResult
            A dictionary containing the resulting geometry and difference metrics.
        """
        self._validate_input(input_geometry)
        processing_area = self._normalize_processing_area(
            kwargs.pop("processing_area", None)
        )
        # Set by processors of brdr <= 0.18 when calling themselves; ignored.
        kwargs.pop("_processing_area_applied", None)
        kwargs["reference_context"] = _reference_context_from_kwargs(kwargs)

        def core(geometry: BaseGeometry) -> ProcessResult:
            return self._process_core(
                correction_distance=correction_distance,
                reference_data=reference_data,
                input_geometry=geometry,
                mitre_limit=mitre_limit,
                relevant_distance=relevant_distance,
                **kwargs,
            )

        if processing_area is None:
            return core(input_geometry)
        return self._process_with_processing_area(
            input_geometry=input_geometry,
            processing_area=processing_area,
            reference_data=reference_data,
            relevant_distance=relevant_distance,
            mitre_limit=mitre_limit,
            correction_distance=correction_distance,
            scoped_processor=core,
        )

    def _process_core(
        self,
        *,
        correction_distance: float,
        reference_data: AlignerFeatureCollection,
        input_geometry: BaseGeometry,
        mitre_limit: float,
        relevant_distance: float,
        **kwargs: Any,
    ) -> ProcessResult:
        """
        The alignment of one geometry (already scoped to the processing
        area, if any). Subclasses implement this; see `process` for the
        parameters.
        """
        raise NotImplementedError(
            f"{type(self).__name__} must implement _process_core (or process)"
        )

    def _validate_input(self, input_geometry: BaseGeometry) -> None:
        """Hook to reject unsupported input before any processing."""

    def plan_distance_groups(
        self,
        *,
        input_geometry: BaseGeometry,
        reference_data: AlignerFeatureCollection,
        relevant_distances: list[float],
        mitre_limit: float,
        correction_distance: float,
    ) -> list[list[float]] | None:
        """
        Optional hook: groups of consecutive relevant distances (sorted, as
        given) that give the same result for `input_geometry`. The Aligner
        processes the first distance of each group and derives the others
        with `derive_process_result`. None (the default): every distance is
        processed.
        """
        return None

    def derive_process_result(
        self,
        base_result: ProcessResult,
        *,
        input_geometry: BaseGeometry,
        reference_data: AlignerFeatureCollection,
        relevant_distance: float,
        mitre_limit: float,
        correction_distance: float,
        **kwargs: Any,
    ) -> ProcessResult:
        """
        The result for `relevant_distance` from `base_result`, the result of
        the first distance of its group (see `plan_distance_groups`).
        """
        raise NotImplementedError(
            f"{type(self).__name__} plans distance groups but does not "
            "implement derive_process_result"
        )

    def build_reference_context(
        self,
        reference_data,
        geometry: BaseGeometry,
        max_relevant_distance: float,
        correction_distance: float,
        mitre_limit: float,
    ) -> ReferenceContext:
        """
        Preselect the reference features near `geometry` once, for the largest
        relevant distance, so that `process` can reuse them for every
        relevant distance (passed as ``reference_context``).

        Processors tune what is preselected with `uses_reference_elements`
        and `preselect_reference_union`.
        """
        if geometry is None or geometry.is_empty:
            return NO_REFERENCE_CONTEXT
        factor = getattr(self.config, "buffer_multiplication_factor", 1.01)
        outer_buffer = getattr(self.config, "max_outer_buffer", 0)
        search_geom = buffer_pos(
            geometry,
            max_relevant_distance * factor + outer_buffer,
            mitre_limit,
        )
        candidates = reference_data.items.take(
            reference_data.tree.query(search_geom)
        ).tolist()
        elements = None
        # Only the linear/point elements of the candidates, and only when the
        # processor uses them.
        if self.uses_reference_elements(geometry):
            elements = safe_unary_union(
                safe_intersection(
                    self.reference_elements_for_ids(reference_data, candidates),
                    search_geom,
                )
            )
        union = self.preselect_reference_union(
            reference_data, geometry, max_relevant_distance, correction_distance
        )
        return ReferenceContext(candidates=candidates, elements=elements, union=union)

    @staticmethod
    def _candidate_ids(
        reference_context: ReferenceContext, reference_data, search_geom
    ) -> list:
        """The preselected candidates, or the reference ids near `search_geom`."""
        if reference_context.candidates is not None:
            return reference_context.candidates
        return reference_data.items.take(
            reference_data.tree.query(search_geom)
        ).tolist()

    def _directed_reference_index(self, reference_data, reference_ids):
        """
        Feature records and the direction lookup (one-way segments) of the
        given reference features, for directed network processing. The lookup
        is cached per set of reference ids (bounded).
        """
        records = []
        ids = []
        for key_ref in reference_ids:
            feat = reference_data.features.get(key_ref)
            if feat is None:
                continue
            feat_geom = feat.geometry
            if feat_geom is None or feat_geom.is_empty:
                continue
            ids.append(key_ref)
            records.append(
                {
                    "id": key_ref,
                    "geometry": feat_geom,
                    "properties": feat.properties or {},
                }
            )
        cache_key = (
            id(reference_data.features),
            tuple(ids),
            self.config.network_oneway_field,
            tuple(self.config.network_oneway_forward_values),
            tuple(self.config.network_oneway_reverse_values),
        )
        cache = self.__dict__.setdefault("_directed_ref_index_cache", {})
        index = cache.get(cache_key)
        if index is None:
            index = _build_reference_segment_index(
                reference_feature_records=records,
                oneway_field=self.config.network_oneway_field,
                oneway_forward_values=self.config.network_oneway_forward_values,
                oneway_reverse_values=self.config.network_oneway_reverse_values,
            )
            # One entry per set of reference candidates (per feature when
            # preselected): keep the cache bounded.
            if len(cache) >= 256:
                cache.clear()
            cache[cache_key] = index
        return records, index

    def check_area_limit(self, input_geometry: BaseGeometry):
        if self.config.area_limit and input_geometry.area > self.config.area_limit:
            message = f"The input polygon is too large to process: input area {str(input_geometry.area)} m², limit area: {str(self.config.area_limit)} m²."
            raise ValueError(message)

    @staticmethod
    def _get_polygonal_reference_union(reference_union: BaseGeometry) -> BaseGeometry:
        if reference_union is None or reference_union.is_empty:
            return GeometryCollection()
        if reference_union.geom_type in {"Polygon", "MultiPolygon"}:
            return reference_union
        polygons = []
        for part in get_parts(reference_union):
            if part is None or part.is_empty:
                continue
            if part.geom_type in {"Polygon", "MultiPolygon"}:
                polygons.append(part)
        if not polygons:
            return GeometryCollection()
        return safe_unary_union(polygons)

    def _get_polygonal_reference_union_cached(
        self, reference_union: BaseGeometry
    ) -> BaseGeometry:
        # Cache on object identity (not id(), which can be reused once a
        # temporary local union is garbage collected). One tuple assignment
        # keeps the cache consistent when threads share this processor.
        cached = self._polygonal_reference_union_cache
        if cached is not None and cached[0] is reference_union:
            return cached[1]
        polygonal_union = self._get_polygonal_reference_union(reference_union)
        self._polygonal_reference_union_cache = (reference_union, polygonal_union)
        return polygonal_union

    @staticmethod
    def _nearby_reference_ids(
        reference_data,
        geometry: BaseGeometry,
        relevant_distance: float,
        correction_distance: float,
        buffer_multiplication_factor: float,
        predicate: str | None = None,
    ):
        search = buffer_pos(
            geometry,
            relevant_distance * buffer_multiplication_factor
            + correction_distance
            + 1.0,
        )
        return reference_data.items.take(
            reference_data.tree.query(search, predicate=predicate)
        )

    @staticmethod
    def _outside_polygon_sentinel(reference_data, geometry: BaseGeometry):
        """
        Reference polygon to use when no reference lies near `geometry`.

        The nearest reference polygon lies outside the search area, so results
        are unchanged, while checks like "does the reference layer have
        polygons" keep their meaning without building the union of the complete
        reference layer. None when the reference layer has no polygons.
        """
        if not reference_data.has_polygons:
            return None
        nearest = reference_data.tree.nearest(geometry)
        if nearest is not None:
            geom = reference_data[reference_data.items[nearest]].geometry
            if isinstance(geom, (Polygon, MultiPolygon)):
                return geom
        # Mixed layer whose nearest feature is not polygonal (rare).
        return BaseProcessor._get_polygonal_reference_union(reference_data.union)

    @staticmethod
    def local_reference_union(
        reference_data,
        geometry: BaseGeometry,
        relevant_distance: float,
        correction_distance: float,
        buffer_multiplication_factor: float = 1.01,
        predicate: str | None = None,
    ) -> BaseGeometry:
        """
        Union of only the reference features near `geometry`.

        Within ``relevant_distance * buffer_multiplication_factor +
        correction_distance`` of the geometry this equals the union of the whole
        reference layer, which is all the processors look at. With
        ``predicate="intersects"`` features that only share the bounding box of
        that search area are skipped too (useful for ring-shaped geometries).
        """
        ids = BaseProcessor._nearby_reference_ids(
            reference_data,
            geometry,
            relevant_distance,
            correction_distance,
            buffer_multiplication_factor,
            predicate=predicate,
        )
        if len(ids) == 0:
            sentinel = BaseProcessor._outside_polygon_sentinel(reference_data, geometry)
            return sentinel if sentinel is not None else GeometryCollection()
        return safe_unary_union([reference_data[k].geometry for k in ids])

    @staticmethod
    def local_polygonal_reference_union(
        reference_data,
        geometry: BaseGeometry,
        relevant_distance: float,
        correction_distance: float,
        buffer_multiplication_factor: float = 1.01,
        reference_union: BaseGeometry | None = None,
    ) -> BaseGeometry:
        """
        Polygonal part of the reference union near `geometry`.

        Local equivalent of ``_get_polygonal_reference_union(reference_data.union)``.
        `reference_union` is a precomputed local union (e.g. by the Aligner for
        all relevant distances); without it only nearby polygons are unioned.
        """
        if reference_union is not None:
            polygonal = BaseProcessor._get_polygonal_reference_union(reference_union)
        else:
            ids = BaseProcessor._nearby_reference_ids(
                reference_data,
                geometry,
                relevant_distance,
                correction_distance,
                buffer_multiplication_factor,
            )
            polygons = [
                reference_data[k].geometry
                for k in ids
                if isinstance(reference_data[k].geometry, (Polygon, MultiPolygon))
            ]
            polygonal = (
                BaseProcessor._get_polygonal_reference_union(safe_unary_union(polygons))
                if polygons
                else GeometryCollection()
            )
        if polygonal.is_empty:
            sentinel = BaseProcessor._outside_polygon_sentinel(reference_data, geometry)
            if sentinel is not None:
                return sentinel
        return polygonal

    @staticmethod
    def reference_elements_for_ids(reference_data, ids) -> BaseGeometry:
        """Points/lines (polygon rings as lines) of the given reference features."""
        return extract_points_lines_from_geometry(
            GeometryCollection([reference_data[k].geometry for k in ids])
        )

    def uses_reference_elements(self, geometry: BaseGeometry) -> bool:
        """
        Whether processing `geometry` needs the linear/point reference elements.

        The Aligner only preselects these elements when this returns True.
        Conservative default: True.
        """
        return True

    def preselect_reference_union(
        self,
        reference_data,
        geometry: BaseGeometry,
        max_relevant_distance: float,
        correction_distance: float,
    ) -> BaseGeometry | None:
        """
        Local reference union for `geometry`, computed once by the Aligner and
        reused for all relevant distances (as the union of the
        `ReferenceContext`). None: the processor has no use for it.
        """
        return None

    @staticmethod
    def _normalize_processing_area(
        processing_area: BaseGeometry | None,
    ) -> BaseGeometry | None:
        if processing_area is None:
            return None
        processing_area_valid = ensure_valid(processing_area)
        if processing_area_valid is None or processing_area_valid.is_empty:
            return None
        return processing_area_valid

    @staticmethod
    def _valid_geometry_or_empty(geometry: BaseGeometry | None) -> BaseGeometry:
        if geometry is None:
            return GeometryCollection()
        geometry = ensure_valid(geometry)
        if geometry is None:
            return GeometryCollection()
        return geometry

    @staticmethod
    def _parts_like(geometry: BaseGeometry, input_geometry: BaseGeometry):
        """
        Only the parts of ``geometry`` with the dimension of ``input_geometry``.

        Cutting a very narrow part of a polygon (a spike) or a line at the
        edge of the processing area can collapse it into a lower-dimensional
        leftover (a line, a point). Those are no part of the result: they
        made the part to process a GeometryCollection (which the processors
        refuse: no result) or stayed behind as loose lines or points. A
        degenerate part (a line of length 0, a polygon of area 0) is no part
        of the result either.
        """
        dimension = get_dimensions(input_geometry)
        parts = list(get_parts(geometry))
        kept = [
            part
            for part in parts
            if not part.is_empty
            and get_dimensions(part) == dimension
            and (
                dimension == 0
                or (dimension == 1 and part.length > 0)
                or (dimension == 2 and part.area > 0)
            )
        ]
        if len(kept) == len(parts):
            return geometry
        if not kept:
            return GeometryCollection()
        return safe_unary_union(kept)

    def _area_with_edge_lines(
        self,
        processing_area: BaseGeometry,
        input_geometry: BaseGeometry,
        context_distance: float,
        edge_tolerance: float,
    ) -> BaseGeometry:
        """
        The processing area, extended around the parts of a line that run
        along its boundary.

        A line that follows the area boundary (the area drawn along the same
        parcel border) is neither clearly inside nor outside: the aligned
        part was cut off as soon as it moved just outside the area, and the
        original part was dropped as lying on the area: a gap. Such parts are
        processed too: the area is extended around them by the context
        distance (the farthest the line can move).
        """
        band = buffer_pos(processing_area.boundary, edge_tolerance)
        along = [
            part
            for part in get_parts(safe_intersection(input_geometry, band))
            if isinstance(part, LineString)
            and part.length > 2 * edge_tolerance + context_distance
        ]
        if not along:
            return processing_area
        extension = shapely_buffer(
            MultiLineString(along), context_distance, cap_style="flat"
        )
        return self._valid_geometry_or_empty(
            safe_unary_union([processing_area, extension])
        )

    def _processing_context_distance(
        self, relevant_distance: float, correction_distance: float
    ) -> float:
        try:
            return max(0.0, float(relevant_distance)) * float(
                self.config.buffer_multiplication_factor
            ) + max(0.0, float(correction_distance))
        except (TypeError, ValueError):
            return 0.0

    def _processing_work_area(
        self,
        processing_area: BaseGeometry,
        relevant_distance: float,
        correction_distance: float,
        mitre_limit: float,
        reference_data=None,
    ) -> BaseGeometry:
        """
        The part of the thematic geometry that is processed for a processing area.

        The processing area plus a context band. The geometry is cut at the edge
        of the work area, so that edge must not influence the result inside the
        processing area. A reference polygon crossing the cut would get a
        different overlap (and so possibly another keep/drop decision for the
        whole polygon, also deep inside the processing area). Therefore the
        work area also contains the complete reference polygons that touch the
        processing area (plus context band), with a context band around them.
        """
        context_distance = self._processing_context_distance(
            relevant_distance, correction_distance
        )
        if context_distance <= 0:
            return processing_area
        work_area = self._valid_geometry_or_empty(
            buffer_pos(
                processing_area,
                context_distance,
                mitre_limit=mitre_limit,
            )
        )
        if work_area.is_empty:
            return processing_area
        if reference_data is not None and len(reference_data.features) > 0:
            near_ids = reference_data.items.take(
                reference_data.tree.query(work_area, predicate="intersects")
            )
            near_polygons = [
                reference_data[k].geometry
                for k in near_ids
                if isinstance(reference_data[k].geometry, (Polygon, MultiPolygon))
            ]
            if near_polygons:
                extended = self._valid_geometry_or_empty(
                    buffer_pos(
                        safe_unary_union([work_area] + near_polygons),
                        context_distance,
                        mitre_limit=mitre_limit,
                    )
                )
                if not extended.is_empty:
                    work_area = extended
        return work_area

    @staticmethod
    def _connect_line_seams(
        committed_in: BaseGeometry,
        scoped_out: BaseGeometry,
        processing_area: BaseGeometry,
        correction_distance: float,
        max_gap: float,
    ) -> BaseGeometry:
        """
        Join the aligned part inside a processing area to the unchanged part
        outside it.

        The aligned part is cut where the *aligned* line crosses the area
        boundary, the unchanged part where the *original* line crosses it, so
        the pieces do not share their end points. Each end point of the
        unchanged part on the area boundary is paired with the nearest end point
        of the aligned part on the boundary (closest pairs first): within
        `correction_distance` the aligned end point is moved onto it, otherwise
        (up to `max_gap`) a connecting segment is added. The unchanged part is
        never modified.
        """
        boundary = processing_area.boundary
        on_edge = max(correction_distance, 1e-6)

        def merged_lines(geometry):
            # Only the linear parts (an intersection can add touching points).
            lines = [
                g
                for g in get_parts(geometry)
                if isinstance(g, LineString) and not g.is_empty
            ]
            return list(get_parts(line_merge(MultiLineString(lines)))) if lines else []

        inside = [list(g.coords) for g in merged_lines(committed_in)]
        outside = merged_lines(scoped_out)
        if not inside or not outside:
            return safe_unary_union([committed_in, scoped_out])

        def edge_ends(parts_coords):
            ends = []
            for i, coords in enumerate(parts_coords):
                for pos in (0, -1):
                    pt = Point(coords[pos])
                    if pt.distance(boundary) <= on_edge:
                        ends.append((i, pos, pt))
            return ends

        in_ends = edge_ends(inside)
        out_ends = edge_ends([list(g.coords) for g in outside])
        # Pair end points globally, closest pairs first, each end point once
        # (a line can cross the area boundary several times close together).
        pairs = sorted(
            (in_end[2].distance(out_end[2]), a, b)
            for a, in_end in enumerate(in_ends)
            for b, out_end in enumerate(out_ends)
        )
        connectors = []
        used_in, used_out = set(), set()
        for gap, a, b in pairs:
            if gap > max_gap:
                break
            if a in used_in or b in used_out:
                continue
            i, pos, p = in_ends[a]
            q = out_ends[b][2]
            if gap <= correction_distance:
                inside[i][pos] = (q.x, q.y)
            else:
                connectors.append(LineString([(p.x, p.y), (q.x, q.y)]))
            used_in.add(a)
            used_out.add(b)

        # An unchanged piece that ends on the boundary where the aligned line
        # stops just before it (e.g. the original end point lies just outside
        # the area): connect it to the nearest free end of the aligned line.
        free_ends = []
        for i, coords in enumerate(inside):
            for pos in (0, -1):
                pt = Point(coords[pos])
                if pt.distance(boundary) > on_edge:
                    free_ends.append((i, pos, pt))
        used_free = set()
        pairs = sorted(
            (free_end[2].distance(out_ends[b][2]), a, b)
            for a, free_end in enumerate(free_ends)
            for b in range(len(out_ends))
            if b not in used_out
        )
        for gap, a, b in pairs:
            if gap > max_gap:
                break
            if a in used_free or b in used_out:
                continue
            p, q = free_ends[a][2], out_ends[b][2]
            connectors.append(LineString([(p.x, p.y), (q.x, q.y)]))
            used_free.add(a)
            used_out.add(b)

        # Aligned fragments that run from area boundary to area boundary but
        # connect to nothing outside (the aligned line poking into the area
        # where the original does not run) are dropped.
        connected = {in_ends[a][0] for a in used_in} | {
            free_ends[a][0] for a in used_free
        }
        kept_inside = [
            LineString(c)
            for i, c in enumerate(inside)
            if i in connected or len(edge_ends([c])) < 2
        ]
        lines = kept_inside + outside + connectors
        return line_merge(safe_unary_union(lines))

    def _process_with_processing_area(
        self,
        *,
        input_geometry: BaseGeometry,
        processing_area: BaseGeometry | None,
        relevant_distance: float,
        mitre_limit: float,
        correction_distance: float,
        scoped_processor,
        reference_data=None,
    ) -> ProcessResult:
        """
        Processes only the part of `input_geometry` inside `processing_area`.

        The geometry is clipped to a work area (the processing area plus a
        context band and the whole reference polygons touching it), processed
        with `scoped_processor`, and the result is clipped back to the
        processing area. Outside the area the input is kept unchanged; lines
        are reconnected at the area boundary (see `_connect_line_seams`).
        """
        processing_area_valid = self._normalize_processing_area(processing_area)
        if processing_area_valid is None:
            return union_process_result(scoped_processor(input_geometry))

        if not safe_intersects(input_geometry, processing_area_valid):
            process_result = ProcessResult()
            process_result["result"] = input_geometry
            process_result["properties"] = {
                REMARK_FIELD_NAME: [ProcessRemark.RESULT_UNCHANGED]
            }
            return union_process_result(process_result)

        is_polygonal = isinstance(input_geometry, (Polygon, MultiPolygon))
        is_lineal = isinstance(input_geometry, (LineString, MultiLineString))
        if is_lineal:
            context_distance = self._processing_context_distance(
                relevant_distance, correction_distance
            )
            processing_area_valid = self._area_with_edge_lines(
                processing_area_valid,
                input_geometry,
                context_distance,
                # The line is not aligned yet: it can lie beside the parcel
                # border the area follows. Measured on GRB parcels:
                # half the relevant distance removes the gaps, a smaller
                # tolerance leaves most of them.
                edge_tolerance=max(
                    0.5 * float(relevant_distance), correction_distance, 1e-6
                ),
            )
        work_area = self._processing_work_area(
            processing_area_valid,
            relevant_distance,
            correction_distance,
            mitre_limit,
            reference_data=reference_data,
        )
        scoped_in = self._valid_geometry_or_empty(
            safe_intersection(input_geometry, work_area)
        )
        scoped_out = self._valid_geometry_or_empty(
            safe_difference(input_geometry, processing_area_valid)
        )
        if is_polygonal or is_lineal:
            scoped_in = self._parts_like(scoped_in, input_geometry)
            scoped_out = self._parts_like(scoped_out, input_geometry)
        scoped_result = None

        if scoped_in.is_empty:
            merged_result = input_geometry
        else:
            scoped_result = scoped_processor(scoped_in)
            aligned_in = self._valid_geometry_or_empty(
                (scoped_result or {}).get("result")
            )
            committed_in = self._valid_geometry_or_empty(
                safe_intersection(aligned_in, processing_area_valid)
            )
            if is_polygonal or is_lineal:
                committed_in = self._parts_like(committed_in, input_geometry)
            if is_lineal and not committed_in.is_empty and not scoped_out.is_empty:
                merged_result = self._valid_geometry_or_empty(
                    self._connect_line_seams(
                        committed_in,
                        scoped_out,
                        processing_area_valid,
                        correction_distance,
                        max_gap=5
                        * self._processing_context_distance(
                            relevant_distance, correction_distance
                        ),
                    )
                )
            else:
                merged_result = self._valid_geometry_or_empty(
                    safe_unary_union([committed_in, scoped_out])
                )
                if is_polygonal:
                    # The inside and outside parts are cut at the area
                    # boundary in two separate overlays, so their common
                    # edge does not coincide exactly: hairline holes and
                    # slivers along the seam. Clean them like the
                    # post-processing does (`_smooth_geom`): positive,
                    # negative and positive buffer with correction_distance.
                    merged_result = self._valid_geometry_or_empty(
                        buffer_pos(
                            buffer_neg(
                                buffer_pos(
                                    self._parts_like(merged_result, input_geometry),
                                    correction_distance,
                                    mitre_limit=mitre_limit,
                                ),
                                2 * correction_distance,
                                mitre_limit=mitre_limit,
                            ),
                            correction_distance,
                            mitre_limit=mitre_limit,
                        )
                    )
                    # The smoothing may remove narrow parts outside the area
                    # (spikes, slivers of the original): add the original
                    # part outside the area back, so nothing outside it is
                    # lost. The union with the smoothed result (one piece)
                    # adds no new seam along the area boundary.
                    if not scoped_out.is_empty:
                        merged_result = self._valid_geometry_or_empty(
                            safe_unary_union([merged_result, scoped_out])
                        )

        if is_lineal and not merged_result.is_empty:
            merged_result = self._parts_like(merged_result, input_geometry)
            # Pieces shorter than correction_distance are noise of the
            # clipped processing (e.g. a stub at a vertex), as slivers
            # narrower than correction_distance are for polygons.
            pieces = list(get_parts(merged_result))
            long_pieces = [p for p in pieces if p.length >= correction_distance]
            if long_pieces and len(long_pieces) < len(pieces):
                merged_result = line_merge(safe_unary_union(long_pieces))

        if merged_result.is_empty:
            process_result = ProcessResult()
            process_result["result"] = merged_result
            process_result["properties"] = {
                REMARK_FIELD_NAME: [ProcessRemark.INVALID_EMPTY_RETURNED]
            }
            return union_process_result(process_result)

        scoped_remarks = ((scoped_result or {}).get("properties") or {}).get(
            REMARK_FIELD_NAME, []
        )
        result_diff_plus = self._valid_geometry_or_empty(
            safe_difference(merged_result, input_geometry)
        )
        result_diff_min = self._valid_geometry_or_empty(
            safe_difference(input_geometry, merged_result)
        )
        result_diff = self._valid_geometry_or_empty(
            safe_unary_union([result_diff_plus, result_diff_min])
        )
        process_result = ProcessResult()
        process_result["result"] = merged_result
        process_result["result_diff"] = result_diff
        process_result["result_diff_plus"] = result_diff_plus
        process_result["result_diff_min"] = result_diff_min
        process_result["result_relevant_intersection"] = GeometryCollection()
        process_result["result_relevant_diff"] = GeometryCollection()
        process_result["properties"] = {REMARK_FIELD_NAME: list(scoped_remarks)}
        return union_process_result(process_result)

    def _postprocess_preresult(
        self,
        geom_preresult: BaseGeometry,
        geom_thematic: BaseGeometry,
        relevant_intersection: BaseGeometry,
        relevant_diff: BaseGeometry,
        relevant_distance: float,
        reference_union: BaseGeometry,
        mitre_limit: float,
        correction_distance: float,
    ) -> ProcessResult:
        """
        Refines the initial alignment result through a cleaning pipeline.

        This method applies a series of geometric corrections to ensure the output
        is valid, free of slivers, and respects the specified tolerances.

        Parameters
        ----------
        geom_preresult : BaseGeometry
            The raw geometry result from the alignment engine.
        geom_thematic : BaseGeometry
            The original input geometry.
        relevant_intersection : BaseGeometry
            The intersection part relevant to the alignment.
        relevant_diff : BaseGeometry
            The difference part relevant to the alignment.
        relevant_distance : float
            The maximum search distance used.
        reference_union : BaseGeometry
            The (local) union of the reference features near the geometry,
            for clipping/context.
        mitre_limit : float
            Limit for sharp corners in buffering.
        correction_distance : float
            Small distance for noise reduction.

        Returns
        -------
        ProcessResult
            A dictionary containing the cleaned 'result' and its differences
            compared to the original input.

        Notes
        -----
        The post-processing pipeline performs the following steps:
        1. **Empty Check**: Returns empty collection if result is null.
        2. **Type Validation**: Ensures geometry type remains consistent.
        3. **Stability Checks**: Reverts to original if it's a circle or unchanged.
        4. **Smoothing**: Removes spikes and slivers thinner than
           `2 * correction_distance` (grow, shrink, grow by `correction_distance`).
        5. **Undo wide changes**: Additions and removals that survive a negative
           then positive buffer of `relevant_distance / 2` (those wider than the
           relevant distance) are reverted; only narrower changes remain.
        6. **Hole Filling**: Fills holes and drops extra parts whose width is
           below `relevant_distance` (`fill_and_remove_gaps` with
           `relevant_distance / 2`), then smooths again and makes the geometry valid.
        7. **Diff Calculation**: Generates `result_diff`, `result_diff_plus` and
           `result_diff_min`, denoised by `correction_distance`.

        Points and lines skip steps 3-6: only the differences are calculated.



        ```{mermaid}
        graph TD
            Pre[Pre-result] --> Valid{Is Valid?}
            Valid -- No --> Empty[Return Empty]
            Valid -- Yes --> Circle{Is Circle?}
            Circle -- Yes --> Orig[Return Original]
            Circle -- No --> Same{Unchanged?}
            Same -- Yes --> Orig
            Same -- No --> Clean[Smooth]
            Clean --> Wide[Undo changes wider than rd]
            Wide --> Holes[Fill holes, drop narrow parts]
            Holes --> Diff[Calculate Differences]
            Diff --> Final[ProcessResult]
        ```
        """
        remarks = []
        # Local memoization for expensive repeated cleanup chains inside one call.
        _smooth_cache: dict[tuple[int, float, float], BaseGeometry] = {}
        _denoise_cache: dict[tuple[int, float, float], BaseGeometry] = {}

        def _geom_cache_key(
            geom: BaseGeometry, dist: float
        ) -> tuple[bytes, float, float]:
            # Use geometry content (WKB) instead of object identity to avoid
            # accidental cache hits when Python reuses object ids.
            return (geom.wkb, float(dist), float(mitre_limit))

        def _smooth_geom(geom: BaseGeometry, dist: float) -> BaseGeometry:
            key = _geom_cache_key(geom, dist)
            cached = _smooth_cache.get(key)
            if cached is not None:
                return cached
            out = buffer_pos(
                buffer_neg(
                    buffer_pos(geom, dist, mitre_limit=mitre_limit),
                    2 * dist,
                    mitre_limit=mitre_limit,
                ),
                dist,
                mitre_limit=mitre_limit,
            )
            _smooth_cache[key] = out
            return out

        def _denoise_geom(geom: BaseGeometry, dist: float) -> BaseGeometry:
            key = _geom_cache_key(geom, dist)
            cached = _denoise_cache.get(key)
            if cached is not None:
                return cached
            out = buffer_pos(
                buffer_neg(
                    geom,
                    dist,
                    mitre_limit=mitre_limit,
                ),
                dist,
                mitre_limit=mitre_limit,
            )
            _denoise_cache[key] = out
            return out

        geom_preresult = _ring_as_line(geom_preresult)
        geom_thematic = ensure_valid(_ring_as_line(geom_thematic))
        if geom_preresult is None or geom_preresult.is_empty:
            # Strict fallback rule: invalid pre-results return empty geometry.
            geom_preresult = GeometryCollection()
            remark = ProcessRemark.INVALID_EMPTY_RETURNED
            remarks.append(remark)
            self.logger.feedback_warning(remark)

        elif to_multi(geom_preresult).geom_type != to_multi(geom_thematic).geom_type:
            # Strict fallback rule: type-mismatch pre-results return empty geometry.
            geom_preresult = GeometryCollection()
            remark = ProcessRemark.INVALID_EMPTY_RETURNED
            remarks.append(remark)
            self.logger.feedback_warning(remark)

        if geom_preresult.geom_type in [
            "Point",
            "MultiPoint",
            "LineString",
            "MultiLineString",
            "GeometryCollection",
        ]:
            geom_thematic_for_diff = geom_thematic
            geom_preresult_for_diff = geom_preresult
            polygonal_reference_union = self._get_polygonal_reference_union_cached(
                reference_union
            )
            if (
                self.config.od_strategy == OpenDomainStrategy.EXCLUDE
                and not polygonal_reference_union.is_empty
            ):
                geom_thematic_for_diff = safe_intersection(
                    geom_thematic_for_diff, polygonal_reference_union
                )
                geom_preresult_for_diff = safe_intersection(
                    geom_preresult_for_diff, polygonal_reference_union
                )
                if geom_thematic_for_diff is None:
                    geom_thematic_for_diff = GeometryCollection()
                if geom_preresult_for_diff is None:
                    geom_preresult_for_diff = GeometryCollection()
            result_diff_plus = safe_difference(
                geom_preresult_for_diff,
                buffer_pos(geom_thematic_for_diff, correction_distance),
            )
            result_diff_min = safe_difference(
                geom_thematic_for_diff,
                buffer_pos(geom_preresult_for_diff, correction_distance),
            )
            result_diff = safe_unary_union([result_diff_plus, result_diff_min])
            return union_process_result(
                {
                    "result": geom_preresult_for_diff,
                    "result_diff": result_diff,
                    "result_diff_plus": result_diff_plus,
                    "result_diff_min": result_diff_min,
                    "result_relevant_intersection": relevant_intersection,
                    "result_relevant_diff": relevant_diff,
                    "properties": {REMARK_FIELD_NAME: remarks},
                }
            )

        buffer_distance = relevant_distance / 2
        result = []
        geom_thematic_for_add_delete = geom_thematic
        polygonal_reference_union = self._get_polygonal_reference_union_cached(
            reference_union
        )

        if (
            self.config.od_strategy == OpenDomainStrategy.EXCLUDE
            and not polygonal_reference_union.is_empty
        ):
            geom_thematic_for_add_delete = safe_intersection(
                geom_thematic_for_add_delete, polygonal_reference_union
            )
            geom_preresult = safe_intersection(
                geom_preresult, polygonal_reference_union
            )

        if not (geom_thematic is None or geom_thematic.is_empty):
            if (
                get_shape_index(geom_thematic.area, geom_thematic.length)
                > self.config.threshold_circle_ratio
            ):
                remark = ProcessRemark.INPUT_CIRCLE
                remarks.append(remark)
                self.logger.feedback_debug(remark)
                return union_process_result(
                    {
                        "result": geom_thematic,
                        "properties": {REMARK_FIELD_NAME: remarks},
                    }
                )

            if _EQUALITY_CACHE.equal(
                geom_preresult,
                geom_thematic,
                correction_distance=correction_distance,
                mitre_limit=mitre_limit,
            ):
                remark = ProcessRemark.RESULT_UNCHANGED
                remarks.append(remark)
                self.logger.feedback_debug(remark)
                return union_process_result(
                    {
                        "result": geom_thematic,
                        "properties": {REMARK_FIELD_NAME: remarks},
                    }
                )

        geom_thematic_dissolved = _smooth_geom(geom_preresult, correction_distance)

        geom_diff_add = safe_difference(
            geom_thematic_for_add_delete, geom_thematic_dissolved
        )
        geom_diff_delete = safe_difference(
            geom_thematic_dissolved, geom_thematic_for_add_delete
        )

        geom_diff_removed = safe_difference(
            geom_thematic_dissolved,
            safe_intersection(
                geom_diff_delete,
                buffer_neg_pos(
                    geom_diff_delete, buffer_distance, mitre_limit=mitre_limit
                ),
            ),
        )
        geom_diff_removed_added = safe_union(
            geom_diff_removed,
            safe_intersection(
                geom_diff_add,
                buffer_neg_pos(geom_diff_add, buffer_distance, mitre_limit=mitre_limit),
            ),
        )

        geom_thematic_preresult = _smooth_geom(
            geom_diff_removed_added, correction_distance
        )

        geom_thematic_cleaned_holes = fill_and_remove_gaps(
            geom_thematic_preresult, buffer_distance
        )

        geom_thematic_result = _smooth_geom(
            geom_thematic_cleaned_holes, correction_distance
        )
        geom_thematic_result = ensure_valid(
            remove_repeated_points(geom_thematic_result)
        )

        if geom_thematic_result is None or geom_thematic_result.is_empty:
            # Strict fallback rule: cleanup collapse returns empty geometry.
            geom_thematic_result = GeometryCollection()
            remark = ProcessRemark.INVALID_EMPTY_RETURNED
            remarks.append(remark)
            self.logger.feedback_warning(remark)

        result.append(geom_thematic_result)
        # Fast path: in this scope we only append one geometry.
        if len(result) == 1:
            geom_thematic_result = result[0]
        else:
            geom_thematic_result = safe_unary_union(result)

        geom_result_diff = _denoise_geom(
            safe_symmetric_difference(geom_thematic_result, geom_thematic),
            correction_distance,
        )
        geom_result_diff_plus = _denoise_geom(
            safe_difference(geom_thematic_result, geom_thematic),
            correction_distance,
        )
        geom_result_diff_min = _denoise_geom(
            safe_difference(geom_thematic, geom_thematic_result),
            correction_distance,
        )

        return union_process_result(
            {
                "result": geom_thematic_result,
                "result_diff": geom_result_diff,
                "result_diff_plus": geom_result_diff_plus,
                "result_diff_min": geom_result_diff_min,
                "result_relevant_intersection": relevant_intersection,
                "result_relevant_diff": relevant_diff,
                "properties": {REMARK_FIELD_NAME: remarks},
            }
        )

    def _postprocess_returns_input(
        self,
        geom_preresult: BaseGeometry,
        geom_thematic: BaseGeometry,
        reference_union: BaseGeometry,
        mitre_limit: float,
        correction_distance: float,
    ) -> bool:
        """
        Whether `_postprocess_preresult` returns the input itself (a circle,
        or a pre-result equal to the input), without relevant geometries.
        Mirrors its checks; used to derive results without post-processing.
        """
        geom_preresult = _ring_as_line(geom_preresult)
        geom_thematic = ensure_valid(_ring_as_line(geom_thematic))
        if geom_thematic is None or geom_thematic.is_empty:
            return False
        if (
            geom_preresult is None
            or geom_preresult.is_empty
            or to_multi(geom_preresult).geom_type != to_multi(geom_thematic).geom_type
            or geom_preresult.geom_type
            in (
                "Point",
                "MultiPoint",
                "LineString",
                "MultiLineString",
                "GeometryCollection",
            )
        ):
            return False
        polygonal_reference_union = self._get_polygonal_reference_union_cached(
            reference_union
        )
        if (
            self.config.od_strategy == OpenDomainStrategy.EXCLUDE
            and not polygonal_reference_union.is_empty
        ):
            geom_preresult = safe_intersection(
                geom_preresult, polygonal_reference_union
            )
        if (
            get_shape_index(geom_thematic.area, geom_thematic.length)
            > self.config.threshold_circle_ratio
        ):
            return True
        return _EQUALITY_CACHE.equal(
            geom_preresult,
            geom_thematic,
            correction_distance=correction_distance,
            mitre_limit=mitre_limit,
        )

    def _create_virtual_reference(
        self,
        geometry: BaseGeometry,
        relevant_distance: float,
        reference_union: BaseGeometry,
        correction_distance: float,
        mitre_limit: float,
        use_outer_boundary: bool = False,
    ) -> BaseGeometry:
        """
        Creates a 'virtual reference polygon' for areas not covered by reference data.

        Useful for 'Onbekend Terrein' (Open Domain) strategies.

        Parameters
        ----------
        geometry : BaseGeometry
            The thematic geometry.
        relevant_distance : float
            Maximum alignment distance.
        reference_union : BaseGeometry
            The (local) union of the reference features near the geometry.
        correction_distance : float
            Small buffer for noise reduction.
        mitre_limit : float
            Mitre limit for buffering.
        use_outer_boundary : bool, optional
            If True, considers the outer boundary for the virtual polygon.

        Returns
        -------
        BaseGeometry
            The generated virtual reference geometry.
        """
        buffer_distance = relevant_distance / 2
        geom_thematic_buffered = ensure_valid(
            buffer_pos(
                geometry,
                (self.config.buffer_multiplication_factor * relevant_distance)
                + correction_distance,
                mitre_limit,
            )
        )
        clip_ref_thematic_buffered = safe_intersection(
            reference_union, geom_thematic_buffered
        )
        virtual_reference = safe_difference(
            geom_thematic_buffered, clip_ref_thematic_buffered
        )

        if use_outer_boundary:
            geom_1 = safe_difference(geometry, virtual_reference)
            geom_2 = buffer_neg_pos(geom_1, buffer_distance)
            geom_3 = safe_intersection(geom_2, geometry)
            virtual_reference = safe_unary_union([geom_3, virtual_reference])

        # Canonical part/vertex order (as in _od_snap): equidistant snap
        # candidates are then chosen independently of how the reference union
        # was composed (local vs. complete layer, GEOS version/platform).
        return normalize(virtual_reference)

    @staticmethod
    def _add_multi_polygons_from_geom_to_array(
        geom: BaseGeometry, array: List[BaseGeometry]
    ) -> List[BaseGeometry]:
        """
        Extracts polygons from a geometry and appends them to an array.

        Parameters
        ----------
        geom : BaseGeometry
            Input geometry (could be a GeometryCollection).
        array : List[BaseGeometry]
            Target list to append polygons to.

        Returns
        -------
        List[BaseGeometry]
            The updated list containing extracted polygons.
        """
        if geom is None or geom.is_empty:
            return array
        for g in get_parts(geom):
            if g is None or g.is_empty:
                continue
            g = ensure_valid(g)
            if str(g.geom_type) in ["Polygon", "MultiPolygon"]:
                array.append(g)
        return array

    @staticmethod
    def _calculate_inner_outer(
        input_geometry: BaseGeometry, relevant_distance: float, max_outer_buffer: int
    ) -> tuple:
        """
        Splits a polygon into inner and outer zones for optimized processing.

        Parameters
        ----------
        input_geometry : BaseGeometry
            The geometry to split.
        relevant_distance : float
            The distance used to define the 'outer' shell.
        max_outer_buffer : int
            Buffer size used to define the outer processing band around thematic geometry.

        Returns
        -------
        tuple
            A tuple of (inner_geometry, outer_geometry).
        """
        input_geometry = safe_unary_union(get_parts(input_geometry))
        input_geometry_inner = buffer_neg(input_geometry, relevant_distance)
        input_geometry_double_inner = buffer_neg(
            input_geometry, 2 * relevant_distance + max_outer_buffer
        )
        input_geometry_outer = safe_difference(
            input_geometry, input_geometry_double_inner
        )
        return input_geometry_inner, input_geometry_outer
