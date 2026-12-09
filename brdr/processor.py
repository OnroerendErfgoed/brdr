import threading
import time
from abc import ABC
from abc import abstractmethod
from collections import OrderedDict
from dataclasses import replace
from typing import List, Any

from shapely import GeometryCollection, MultiPoint
from shapely import MultiLineString
from shapely import MultiPolygon
from shapely import Point
from shapely import Polygon
from shapely import buffer as shapely_buffer
from shapely import get_parts
from shapely import line_merge
from shapely import normalize
from shapely import remove_repeated_points
from shapely.geometry.base import BaseGeometry
from shapely.geometry.linestring import LineString
from shapely.ops import nearest_points
from shapely.prepared import prep

from brdr.configs import ProcessorConfig
from brdr.constants import REMARK_FIELD_NAME
from brdr.enums import OpenDomainStrategy
from brdr.enums import ProcessRemark
from brdr.enums import ProcessorID
from brdr.enums import SnapStrategy
from brdr.feature_data import AlignerFeatureCollection
from brdr.geometry_utils import (
    _angle_between_vectors_degrees,
    buffer_neg,
)
from brdr.geometry_utils import buffer_neg_pos
from brdr.geometry_utils import LocalClipper
from brdr.geometry_utils import ensure_valid
from brdr.geometry_utils import buffer_pos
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
from brdr.geometry_utils import snap_geometry_to_reference
from brdr.geometry_utils import to_multi
from brdr.graph_backend import Graph, NoPath, NodeNotFound, new_graph, shortest_path
from brdr.graph_utils import (
    _add_reference_edge,
    _build_reference_segment_index,
    _select_network_node_by_snap_strategy,
    build_custom_network,
    find_best_path_in_network,
    get_non_pseudo_coords,
    nearest_node,
)
from brdr.errors import BrdrConfigError
from brdr.logger import Logger
from brdr.topo_utils import _dissolve_topo, _generate_topo, _topojson_id_to_arcs
from brdr.typings import ProcessResult, InputId
from brdr.utils import (
    config_fingerprint,
    get_relevant_polygons_from_geom,
    build_reverse_index_wkb,
    flatten_iter,
)
from brdr.utils import union_process_result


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


# key of the prepared outer geometry in a reference overlay cache
_PREPARED_OUTER = object()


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

    @abstractmethod
    def process(
        self,
        *,
        correction_distance: float,
        reference_data: AlignerFeatureCollection,
        input_geometry: BaseGeometry,
        mitre_limit: float,
        relevant_distance: float,
        thematic_data: AlignerFeatureCollection,
        id_thematic: InputId,
    ) -> ProcessResult:
        """
        Abstract method to align a single geometry to the reference layer.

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
        thematic_data : AlignerFeatureCollection
            The full thematic collection for context.
        id_thematic : Any
            The unique identifier of the feature being processed.

        Returns
        -------
        ProcessResult
            A dictionary containing the resulting geometry and difference metrics.
        """
        pass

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
        reused for all relevant distances (passed as
        ``reference_union_candidates``). None: the processor has no use for it.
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
            if (
                isinstance(input_geometry, (LineString, MultiLineString))
                and not committed_in.is_empty
                and not scoped_out.is_empty
            ):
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
        4. **Noise Filtering**: Removes slivers and gaps smaller than `correction_distance`.
        5. **Hole Filling**: Cleans up internal 'donuts' within the geometry.
        6. **Diff Calculation**: Generates `result_diff_plus` and `result_diff_min`.



        ```{mermaid}
        graph TD
            Pre[Pre-result] --> Valid{Is Valid?}
            Valid -- No --> Empty[Return Empty]
            Valid -- Yes --> Circle{Is Circle?}
            Circle -- Yes --> Orig[Return Original]
            Circle -- No --> Clean[Sliver & Gap Removal]
            Clean --> Diff[Calculate Differences]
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

        geom_thematic = ensure_valid(geom_thematic)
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

            if geometric_equality(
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


class SnapGeometryProcessor(BaseProcessor):
    """
    Processor that aligns geometries by snapping them to the reference data.

    This processor uses the snapping algorithm to pull the vertices of the
    thematic geometry towards the nearest components of the reference data
    within a specified distance.

    Attributes
    ----------
    processor_id : ProcessorID
        The unique identifier for this processor (ProcessorID.SNAP).
    """

    processor_id = ProcessorID.SNAP

    def uses_reference_elements(self, geometry: BaseGeometry) -> bool:
        return False

    def preselect_reference_union(
        self, reference_data, geometry, max_relevant_distance, correction_distance
    ):
        return self.local_polygonal_reference_union(
            reference_data,
            geometry,
            max_relevant_distance,
            correction_distance,
            self.config.buffer_multiplication_factor,
        )

    def process(
        self,
        *,
        correction_distance: float,
        reference_data: AlignerFeatureCollection,
        input_geometry: BaseGeometry,
        mitre_limit: float,
        relevant_distance: float,
        reference_candidates: list[InputId] | None = None,
        **kwargs: Any,
    ) -> ProcessResult:
        """
        Aligns the input geometry by snapping its vertices to the reference geometries.

        The process considers the Open Domain (OD) strategy to determine how
        areas not covered by reference features should be handled (e.g.,
        ignored, kept as-is, or used as a virtual snapping target).
        Open-domain strategy effects are applied when polygonal reference
        coverage is present.

        Parameters
        ----------
        correction_distance : float
            Distance used for cleaning geometric noise.
        reference_data : AlignerFeatureCollection
            The collection of reference geometries.
        input_geometry : BaseGeometry
            The thematic geometry to be snapped.
        mitre_limit : float
            Mitre limit for buffering operations.
        relevant_distance : float
            The maximum distance within which snapping occurs.
        reference_candidates : list, optional
            Not used: the snap targets are always queried for this relevant
            distance, because the result depends on the set of targets and may
            not depend on the other distances in the same run (the
            preselection is made for the largest one).
        **kwargs : Any
            Additional arguments passed to the processor.

        Returns
        -------
        ProcessResult
            A dictionary containing the snapped result and difference metrics.

        Notes
        -----
        The snapping logic is influenced by the `od_strategy` (Open Domain):



        ```{mermaid}
        graph TD
            In[Input Geometry] --> OD{OD Strategy?}
            OD --> Poly{Polygonal ref coverage?}
            Poly -- No --> Snap[Snap to Real Refs]
            Poly -- Yes --> OD2{OD Strategy?}
            OD2 -- EXCLUDE --> Snap
            OD2 -- AS_IS --> Keep[Keep OD part as-is]
            OD2 -- OTHER --> Virtual[Create Virtual Ref]
            Virtual --> SnapAll[Snap to Real + Virtual Refs]
            Keep --> Merge[Merge snapped & as-is parts]
            Snap --> Post[Post-process Result]
            SnapAll --> Post
            Merge --> Post
        ```
        """
        perf_collector = kwargs.get("perf_collector")
        t_total = time.perf_counter()
        processing_area = self._normalize_processing_area(kwargs.get("processing_area"))
        if processing_area is not None and not kwargs.get(
            "_processing_area_applied", False
        ):
            scoped_kwargs = dict(kwargs)
            scoped_kwargs["processing_area"] = None
            scoped_kwargs["_processing_area_applied"] = True
            return self._process_with_processing_area(
                input_geometry=input_geometry,
                processing_area=processing_area,
                reference_data=reference_data,
                relevant_distance=relevant_distance,
                mitre_limit=mitre_limit,
                correction_distance=correction_distance,
                scoped_processor=lambda scoped_geom: self.process(
                    correction_distance=correction_distance,
                    reference_data=reference_data,
                    input_geometry=scoped_geom,
                    mitre_limit=mitre_limit,
                    relevant_distance=relevant_distance,
                    reference_candidates=reference_candidates,
                    **scoped_kwargs,
                ),
            )
        self.check_area_limit(input_geometry)
        snapped = []
        virtual_reference = Polygon()
        snap_strategy = self.config.snap_strategy
        # Local equivalent of the polygonal union of the complete reference layer.
        polygonal_reference_union = self.local_polygonal_reference_union(
            reference_data,
            input_geometry,
            relevant_distance,
            correction_distance,
            self.config.buffer_multiplication_factor,
            reference_union=kwargs.get("reference_union_candidates"),
        )
        has_polygonal_od = not polygonal_reference_union.is_empty

        # CALCULATE INNER and OUTER INPUT GEOMETRY for performance optimization on big geometries
        # combine all parts of the input geometry to one polygon
        input_geometry_inner, input_geometry_outer = self._calculate_inner_outer(
            input_geometry, relevant_distance, self.config.max_outer_buffer
        )
        # get a list of all ref_ids that are intersecting the thematic geometry; we take it bigger because we want to check if there are also reference geometries on a relevant distance.
        input_geometry_outer_buffered = buffer_pos(
            input_geometry_outer,
            relevant_distance * self.config.buffer_multiplication_factor,
        )
        t_query = time.perf_counter()
        # Deliberately not `reference_candidates`, see the docstring.
        ref_intersections = reference_data.items.take(
            reference_data.tree.query(input_geometry_outer_buffered)
        ).tolist()
        if perf_collector is not None:
            perf_collector.add(
                "processor.snap.reference_query",
                time.perf_counter() - t_query,
            )

        ref_intersections_geoms = []
        for key_ref in ref_intersections:
            ref_geom = reference_data[key_ref].geometry
            ref_intersections_geoms.append(ref_geom)

        # Handle Open Domain (OD)logic
        if has_polygonal_od and self.config.od_strategy != OpenDomainStrategy.EXCLUDE:
            virtual_reference = self._create_virtual_reference(
                input_geometry,
                relevant_distance,
                polygonal_reference_union,
                correction_distance,
                mitre_limit,
                False,
            )

        if (
            self.config.od_strategy == OpenDomainStrategy.EXCLUDE
            or not has_polygonal_od
        ):
            pass
        elif self.config.od_strategy == OpenDomainStrategy.AS_IS:
            # Intersection with virtual reference is kept as original (no snapping)
            geom_od = safe_intersection(input_geometry, virtual_reference)
            snapped.append(geom_od)
        else:
            # Virtual reference is added to the list of snap targets
            ref_intersections_geoms.append(virtual_reference)

        # Execute the core snapping algorithm
        t_snap = time.perf_counter()
        ref_geometrycollection = GeometryCollection(ref_intersections_geoms)
        snapped_geom = snap_geometry_to_reference(
            input_geometry,
            ref_geometrycollection,
            snap_strategy=snap_strategy,
            max_segment_length=self.config.snap_max_segment_length,
            tolerance=relevant_distance,
            angle_threshold_degrees=self.config.angle_threshold_degrees,
        )
        snapped.append(snapped_geom)
        if perf_collector is not None:
            perf_collector.add("processor.snap.core", time.perf_counter() - t_snap)

        # Merge parts and clean the result
        geom_preresult = safe_unary_union(snapped)

        t_post = time.perf_counter()
        result_dict = self._postprocess_preresult(
            geom_preresult,
            input_geometry,
            GeometryCollection(),  # Relevant intersection is handled internally by snap
            GeometryCollection(),  # Relevant diff is handled internally by snap
            relevant_distance,
            polygonal_reference_union,
            mitre_limit,
            correction_distance,
        )
        if perf_collector is not None:
            perf_collector.add(
                "processor.snap.postprocess", time.perf_counter() - t_post
            )
            perf_collector.add("processor.snap.total", time.perf_counter() - t_total)

        return result_dict


class DieussaertGeometryProcessor(BaseProcessor):
    """
    Processor implementing the Dieussaert area-based alignment algorithm.

    Unlike vertex snapping, this processor evaluates the overlap between thematic
    geometries and reference polygons. It decides per reference feature whether
    to include it fully, partially, or exclude it based on area-based thresholds.

    Attributes
    ----------
    processor_id : ProcessorID
        The unique identifier for this processor (ProcessorID.DIEUSSAERT).
    """

    processor_id = ProcessorID.DIEUSSAERT

    # number of outer geometries (about: features being processed at the same
    # time) whose reference overlays are kept
    _OVERLAY_CACHE_SIZE = 64

    def _reference_overlay_cache(self, input_geometry_outer) -> dict:
        """
        The cache of reference overlays for this exact outer geometry: maps
        a reference id to [reference geometry, intersection, difference].
        Keyed on the WKB so that the same geometry, recomputed for another
        relevant distance, finds the entries again; bounded to the most
        recently used geometries.
        """
        key = input_geometry_outer.wkb
        with self._overlay_cache_lock:
            caches = self._overlay_caches
            cache = caches.get(key)
            if cache is None:
                cache = {}
                caches[key] = cache
                while len(caches) > self._OVERLAY_CACHE_SIZE:
                    caches.popitem(last=False)
            else:
                caches.move_to_end(key)
        return cache

    def __init__(self, config: ProcessorConfig, feedback: Any = None):
        super().__init__(config=config, feedback=feedback)
        self._overlay_caches = OrderedDict()
        self._overlay_cache_lock = threading.Lock()

    def __getstate__(self):
        # locks cannot be pickled or copied; the cache is rebuilt on demand
        state = self.__dict__.copy()
        state.pop("_overlay_cache_lock", None)
        state["_overlay_caches"] = OrderedDict()
        return state

    def __setstate__(self, state):
        self.__dict__.update(state)
        self._overlay_cache_lock = threading.Lock()

    def uses_reference_elements(self, geometry: BaseGeometry) -> bool:
        return False

    def _splits_into_parts(self, geometry: BaseGeometry) -> bool:
        """True when `process` handles the parts of `geometry` one by one."""
        return (
            self.config.multi_as_single_modus
            and geometry is not None
            and not geometry.is_empty
            and len(to_multi(geometry).geoms) > 1
        )

    def _reference_work_zone(
        self, geometry: BaseGeometry, relevant_distance: float
    ) -> BaseGeometry:
        """
        The part of `geometry` where the reference union is used.

        The inner part of a geometry is kept as is, so apart from EXCLUDE (which
        also removes open domain inside the geometry) the reference union only
        matters near the outer band (see `_calculate_inner_outer`). For large
        geometries this keeps the local union small: only the reference
        features along the boundary instead of all features inside.
        """
        if self.config.od_strategy == OpenDomainStrategy.EXCLUDE:
            return geometry
        _, outer = self._calculate_inner_outer(
            geometry, relevant_distance, self.config.max_outer_buffer
        )
        return outer

    def preselect_reference_union(
        self, reference_data, geometry, max_relevant_distance, correction_distance
    ):
        if self._splits_into_parts(geometry):
            # Each part gets its own (small) local union in `process`.
            return None
        # The outer band for the largest relevant distance contains the band
        # of every smaller relevant distance.
        return self.local_reference_union(
            reference_data,
            self._reference_work_zone(geometry, max_relevant_distance),
            max_relevant_distance,
            correction_distance,
            self.config.buffer_multiplication_factor,
            predicate="intersects",
        )

    def process(
        self,
        *,
        input_geometry: BaseGeometry,
        reference_data: AlignerFeatureCollection,
        relevant_distance: float,
        mitre_limit: float,
        correction_distance: float,
        reference_candidates: list[InputId] | None = None,
        **kwargs: Any,
    ) -> ProcessResult:
        """
        Coordinates the alignment process for single or multi-geometries.

        If `multi_as_single_modus` is enabled (default), MultiPolygons are
        processed part by part and merged afterward.

        Parameters
        ----------
        input_geometry : BaseGeometry
            The thematic geometry to align.
        reference_data : AlignerFeatureCollection
            The reference (target) dataset.
        relevant_distance : float
            The distance threshold for alignment decisions.
        mitre_limit : float
            Mitre limit for buffering operations.
        correction_distance : float
            Distance used for noise and sliver removal.
        **kwargs : Any
            Additional processor arguments.

        Returns
        -------
        ProcessResult
            The merged or single result of the alignment process.

        Notes
        -----
        The algorithm optimizes performance by splitting the input into an
        'inner' and 'outer' zone. Only the 'outer' zone (near the boundaries)
        is evaluated against reference data.



        ```{mermaid}
        graph TD
            Start[Input Geometry] --> Split[Split: Inner vs Outer]
            Split --> Query[Spatial Query Reference Data]
            Query --> OD[Process Open Domain]
            Query --> Ref[Process Intersecting Refs]
            OD --> Combine[Combine Results]
            Ref --> Combine
            Combine --> Post[Post-processing]
            Post --> End[ProcessResult]
        ```
        """
        if not isinstance(input_geometry, (Polygon, MultiPolygon)):
            raise ValueError(
                "Dieussaert algorithm can only be used when input geometry is polygon or multipolygon."
            )
        processing_area = self._normalize_processing_area(kwargs.get("processing_area"))
        if processing_area is not None and not kwargs.get(
            "_processing_area_applied", False
        ):
            scoped_kwargs = dict(kwargs)
            scoped_kwargs["processing_area"] = None
            scoped_kwargs["_processing_area_applied"] = True
            return self._process_with_processing_area(
                input_geometry=input_geometry,
                processing_area=processing_area,
                reference_data=reference_data,
                relevant_distance=relevant_distance,
                mitre_limit=mitre_limit,
                correction_distance=correction_distance,
                scoped_processor=lambda scoped_geom: self.process(
                    input_geometry=scoped_geom,
                    reference_data=reference_data,
                    relevant_distance=relevant_distance,
                    mitre_limit=mitre_limit,
                    correction_distance=correction_distance,
                    reference_candidates=reference_candidates,
                    **scoped_kwargs,
                ),
            )
        self.check_area_limit(input_geometry)
        perf_collector = kwargs.get("perf_collector")
        reference_union_candidates = kwargs.get("reference_union_candidates")
        if (
            not self.config.multi_as_single_modus
            or input_geometry is None
            or input_geometry.is_empty
            or len(to_multi(input_geometry).geoms) == 1
        ):
            return self._process(
                input_geometry=input_geometry,
                relevant_distance=relevant_distance,
                mitre_limit=mitre_limit,
                reference_data=reference_data,
                correction_distance=correction_distance,
                reference_candidates=reference_candidates,
                reference_union_candidates=reference_union_candidates,
                perf_collector=perf_collector,
            )
        else:
            input_geometry = to_multi(input_geometry)
            allowed = (
                None if reference_candidates is None else set(reference_candidates)
            )
            list_with_process_results = []
            for input_geom_single in input_geometry.geoms:
                # Per part only the references near that part: the candidates
                # and the union of the whole geometry would make every part pay
                # for the size of the whole geometry.
                part_candidates = self._nearby_reference_ids(
                    reference_data,
                    input_geom_single,
                    relevant_distance,
                    correction_distance,
                    self.config.buffer_multiplication_factor,
                ).tolist()
                if allowed is not None:
                    part_candidates = [k for k in part_candidates if k in allowed]
                process_result = self._process(
                    input_geometry=input_geom_single,
                    relevant_distance=relevant_distance,
                    mitre_limit=mitre_limit,
                    reference_data=reference_data,
                    correction_distance=correction_distance,
                    reference_candidates=part_candidates,
                    reference_union_candidates=None,
                    perf_collector=perf_collector,
                )
                list_with_process_results.append(process_result)
            return self._merge_process_results(list_with_process_results)

    def _merge_process_results(
        self, list_process_results: list[ProcessResult]
    ) -> ProcessResult:
        """
        Merges multiple ProcessResult objects into a single result.

        This is used when a MultiPolygon is processed as individual components.
        It performs a unary union on all geometric keys and aggregates remarks.

        Parameters
        ----------
        list_process_results : list[ProcessResult]
            List of individual results to merge.

        Returns
        -------
        ProcessResult
            A single aggregated ProcessResult.
        """
        if len(list_process_results) == 1:
            return list_process_results[0]

        merged_process_result = ProcessResult()
        geometries_by_key: dict[str, list[BaseGeometry]] = {}
        for process_result in list_process_results:
            for key in process_result:
                value = process_result[key]
                if key in ["metadata", "observations"]:
                    # This will add the needed keys to the processResult. The values are filled afterwards
                    if key in merged_process_result:
                        continue
                    else:
                        merged_process_result[key] = {}
                    continue
                if key == "properties":
                    if key in merged_process_result:
                        existing_remarks = merged_process_result[key][REMARK_FIELD_NAME]
                    else:
                        merged_process_result[key] = {}
                        existing_remarks = []

                    existing_remarks.extend(value[REMARK_FIELD_NAME])
                    merged_process_result[key][REMARK_FIELD_NAME] = existing_remarks
                    continue
                if isinstance(value, BaseGeometry):
                    geom = value
                    if geom is None:
                        geom = GeometryCollection()
                    geometries_by_key.setdefault(key, []).append(geom)
                else:
                    raise ValueError(
                        f"Invalid element with key {str(key)} for ProcessResult"
                    )

        for key, geoms in geometries_by_key.items():
            if len(geoms) == 0:
                merged_process_result[key] = GeometryCollection()
            elif len(geoms) == 1:
                merged_process_result[key] = geoms[0]
            else:
                merged_process_result[key] = safe_unary_union(geoms)

        return merged_process_result

    def _process(
        self,
        *,
        input_geometry: BaseGeometry,
        reference_data: AlignerFeatureCollection,
        relevant_distance: float,
        mitre_limit: float,
        correction_distance: float,
        reference_candidates: list[InputId] | None = None,
        reference_union_candidates: BaseGeometry | None = None,
        perf_collector=None,
    ) -> ProcessResult:
        """
        Internal core logic for the Dieussaert algorithm on a single geometry.
        """
        t_total = time.perf_counter()

        # CALCULATE INNER and OUTER INPUT GEOMETRY for performance optimization on big geometries
        # combine all parts of the input geometry to one polygon
        input_geometry_inner, input_geometry_outer = self._calculate_inner_outer(
            input_geometry, relevant_distance, self.config.max_outer_buffer
        )
        # get a list of all ref_ids that are intersecting the thematic geometry; we take it bigger because we want to check if there are also reference geometries on a relevant distance.
        input_geometry_outer_buffered = buffer_pos(
            input_geometry_outer,
            relevant_distance * self.config.buffer_multiplication_factor,
        )
        t_query = time.perf_counter()
        if reference_candidates is None:
            ref_intersections = reference_data.items.take(
                reference_data.tree.query(input_geometry_outer_buffered)
            ).tolist()
        else:
            ref_intersections = reference_candidates
        if perf_collector is not None:
            perf_collector.add(
                "processor.dieussaert.reference_query",
                time.perf_counter() - t_query,
            )
        # Overlays of the outer geometry with each reference do not depend on
        # the relevant distance when the outer geometry is the same (usually
        # the case): reuse them between the calls for one feature.
        overlay_cache = self._reference_overlay_cache(input_geometry_outer)
        prepared_input_outer = overlay_cache.get(_PREPARED_OUTER)
        if prepared_input_outer is None:
            prepared_input_outer = prep(ensure_valid(input_geometry_outer))
            overlay_cache[_PREPARED_OUTER] = prepared_input_outer
        # Only the reference features near this geometry matter: a local union is
        # equivalent within the search area and much cheaper than operating on
        # the union of the complete reference layer.
        if reference_union_candidates is not None:
            reference_union = reference_union_candidates
        else:
            reference_union = self.local_reference_union(
                reference_data,
                (
                    input_geometry
                    if self.config.od_strategy == OpenDomainStrategy.EXCLUDE
                    else input_geometry_outer
                ),
                relevant_distance,
                correction_distance,
                self.config.buffer_multiplication_factor,
                predicate="intersects",
            )

        buffer_distance = relevant_distance / 2
        (
            preresult,
            relevant_intersection_array,
            relevant_diff_array,
        ) = self._calculate_intersection_between_geometry_and_od(
            input_geometry_outer,
            input_geometry_inner,
            relevant_distance,
            reference_union,
            mitre_limit,
            correction_distance,
        )

        t_intersections = time.perf_counter()
        # Large geometries: overlay each reference with the local piece of the
        # outer/inner geometry instead of the whole (identical result), which
        # keeps the loop linear instead of quadratic in the geometry size.
        outer_clipper = LocalClipper(input_geometry_outer)
        inner_clipper = LocalClipper(input_geometry_inner)
        for key_ref in ref_intersections:
            geom_reference = reference_data[key_ref].geometry
            if not isinstance(geom_reference, (Polygon, MultiPolygon)):
                raise BrdrConfigError(
                    "Dieussaert algorithm can only be used when all reference "
                    "geometries are polygons or multipolygons (reference "
                    f"{key_ref!r} is a {geom_reference.geom_type}). Use the "
                    "AlignerGeometryProcessor or NetworkGeometryProcessor for "
                    "linear or point references."
                )
            overlay = overlay_cache.get(key_ref)
            if overlay is None or overlay[0] is not geom_reference:
                overlay = [geom_reference, None, None]
                # Cheap boolean pre-check before expensive intersection construction
                try:
                    intersects = prepared_input_outer.intersects(geom_reference)
                except Exception:
                    # Fallback for topology/runtime issues: robust but slightly slower.
                    intersects = safe_intersects(input_geometry_outer, geom_reference)
                if intersects:
                    overlay[1] = safe_intersection(
                        outer_clipper.local(geom_reference), geom_reference
                    )
                overlay_cache[key_ref] = overlay
            geom_intersection = overlay[1]
            if geom_intersection is None or geom_intersection.is_empty:
                continue

            def _geom_difference(overlay=overlay):
                if overlay[2] is None:
                    overlay[2] = safe_difference(overlay[0], overlay[1])
                return overlay[2]

            (
                geom,
                relevant_intersection,
                relevant_diff,
            ) = self._calculate_geom_by_intersection_and_reference(
                geom_intersection=geom_intersection,
                geom_reference=geom_reference,
                input_geometry_inner=inner_clipper.local(geom_reference),
                is_open_domain=False,
                buffer_distance=buffer_distance,
                mitre_limit=mitre_limit,
                get_geom_difference=_geom_difference,
            )
            self._add_multi_polygons_from_geom_to_array(geom, preresult)
            self._add_multi_polygons_from_geom_to_array(
                relevant_intersection, relevant_intersection_array
            )
            self._add_multi_polygons_from_geom_to_array(
                relevant_diff, relevant_diff_array
            )
        if perf_collector is not None:
            perf_collector.add(
                "processor.dieussaert.reference_loop",
                time.perf_counter() - t_intersections,
            )

        if len(relevant_intersection_array) == 0:
            relevant_intersection = Polygon()
        elif len(relevant_intersection_array) == 1:
            relevant_intersection = relevant_intersection_array[0]
        else:
            relevant_intersection = safe_unary_union(relevant_intersection_array)

        if len(relevant_diff_array) == 0:
            relevant_diff = Polygon()
        elif len(relevant_diff_array) == 1:
            relevant_diff = relevant_diff_array[0]
        else:
            relevant_diff = safe_unary_union(relevant_diff_array)

        preresult.append(input_geometry_inner)
        if len(preresult) == 1:
            geom_preresult = preresult[0]
        else:
            geom_preresult = safe_unary_union(preresult)
        t_post = time.perf_counter()
        process_result = self._postprocess_preresult(
            geom_preresult,
            input_geometry,
            relevant_intersection,
            relevant_diff,
            relevant_distance,
            reference_union,
            mitre_limit,
            correction_distance,
        )
        if perf_collector is not None:
            perf_collector.add(
                "processor.dieussaert.postprocess",
                time.perf_counter() - t_post,
            )
            perf_collector.add(
                "processor.dieussaert.total", time.perf_counter() - t_total
            )
        return process_result

    def _od_snap(
        self, geometry, relevant_distance, snap_strategy, mitre_limit, reference_union
    ):
        # all OD-parts wil be added AS IS
        geom_thematic_od = safe_difference(geometry, reference_union)
        if geom_thematic_od is None or geom_thematic_od.is_empty:
            return geom_thematic_od
        geom_thematic_od = to_multi(geom_thematic_od, geomtype="Polygon")
        out = []
        for p in geom_thematic_od.geoms:
            reference = safe_intersection(
                reference_union,
                ensure_valid(
                    buffer_pos(
                        p,
                        self.config.buffer_multiplication_factor * relevant_distance,
                        mitre_limit=mitre_limit,
                    )
                ),
            )
            # Canonical part/vertex order: equidistant snap candidates are then
            # chosen independently of how the reference union was composed.
            reference = normalize(reference)
            p_snapped = snap_geometry_to_reference(
                p,
                reference,
                max_segment_length=self.config.partial_snap_max_segment_length,
                snap_strategy=snap_strategy,
                tolerance=relevant_distance,
                angle_threshold_degrees=self.config.angle_threshold_degrees,
            )
            out.append(p_snapped)
        return safe_unary_union(out)

    @staticmethod
    def _od_full_area(geometry, relevant_distance, reference_union, mitre_limit):
        buffer_distance = relevant_distance / 2
        geom_theme_od = safe_difference(geometry, reference_union)
        geom_theme_min_buffered = buffer_neg(
            buffer_pos(
                buffer_neg(
                    geometry,
                    relevant_distance,
                    mitre_limit=mitre_limit,
                ),
                buffer_distance,
                mitre_limit=mitre_limit,
            ),
            buffer_distance,
            mitre_limit=mitre_limit,
        )
        geom_theme_od_clipped_min_buffered = safe_intersection(
            geom_theme_min_buffered, geom_theme_od
        )
        geom_theme_od_min_clipped_plus_buffered = buffer_pos(
            geom_theme_od_clipped_min_buffered,
            relevant_distance,
            mitre_limit=mitre_limit,
        )
        geom_theme_od_min_clipped_plus_buffered_clipped = safe_intersection(
            geom_theme_od_min_clipped_plus_buffered, geom_theme_od
        )
        geom_thematic_od = geom_theme_od_min_clipped_plus_buffered_clipped
        return geom_thematic_od

    def _od_snap_all_side(
        self,
        geometry,
        input_geometry_inner,
        relevant_distance,
        correction_distance,
        mitre_limit,
        reference_union,
        outer=False,
    ):
        """
        Calculate open-domain geometry by snapping to a virtual reference on all sides.

        Parameters
        ----------
        geometry : BaseGeometry
            Input thematic geometry.
        input_geometry_inner : BaseGeometry
            Inner geometry used to constrain open-domain relevance.
        relevant_distance : float
            Maximum distance used for open-domain snapping logic.
        correction_distance : float
            Technical cleanup tolerance.
        mitre_limit : float
            Mitre limit used in buffer operations.
        reference_union : BaseGeometry
            Union of reference geometries.
        outer : bool, optional
            If True, include outer boundary behavior when building virtual reference.

        Returns
        -------
        tuple
            `(geom_thematic_od, relevant_difference_array, relevant_intersection_array)`.
        """
        buffer_distance = relevant_distance / 2
        relevant_difference_array = []
        relevant_intersection_array = []
        geom_reference = self._create_virtual_reference(
            geometry,
            relevant_distance,
            reference_union,
            correction_distance,
            mitre_limit,
            outer,
        )

        geom_thematic = geometry
        if geom_reference.is_empty or geom_reference is None:
            geom_thematic_od = geom_reference
        else:
            geom_intersection = safe_intersection(geom_reference, geom_thematic)
            # geom_intersection = safe_unary_union([geom_intersection])

            # calculate the geometry for the 'virtual' OD parcel
            (
                geom_thematic_od,
                geom_relevant_intersection,
                geom_relevant_diff,
            ) = self._calculate_geom_by_intersection_and_reference(
                geom_intersection=geom_intersection,
                geom_reference=geom_reference,
                input_geometry_inner=input_geometry_inner,
                is_open_domain=True,
                buffer_distance=buffer_distance,
                mitre_limit=mitre_limit,
            )

            relevant_intersection_array = self._add_multi_polygons_from_geom_to_array(
                geom_relevant_intersection, []
            )
            relevant_difference_array = self._add_multi_polygons_from_geom_to_array(
                geom_relevant_diff, []
            )
            # geom_thematic_od = safe_unary_union(geom_thematic_od_array)
        return geom_thematic_od, relevant_difference_array, relevant_intersection_array

    def _calculate_intersection_between_geometry_and_od(
        self,
        input_geometry,
        input_geometry_inner,
        relevant_distance,
        reference_union,
        mitre_limit,
        correction_distance,
    ):
        """
        Calculate intersections between thematic geometry and open-domain area.

        Parameters
        ----------
        input_geometry : BaseGeometry
            Input thematic geometry.
        input_geometry_inner : BaseGeometry
            Inner part of the thematic geometry.
        relevant_distance : float
            Maximum distance used for open-domain processing.
        reference_union : BaseGeometry
            Union of reference geometries.
        mitre_limit : float
            Mitre limit for buffer operations.
        correction_distance : float
            Technical cleanup tolerance.

        Returns
        -------
        tuple
            `(geom_thematic_od, relevant_difference_array, relevant_intersection_array)`.
        """
        # Calculate the intersection between thematic and Open Domain
        # buffer_distance = relevant_distance / 2
        relevant_intersection_array = []
        relevant_difference_array = []
        geom_thematic_od = Polygon()

        if self.config.od_strategy == OpenDomainStrategy.AS_IS:
            # All parts that are not covered by the reference layer are added to the
            #         resulting geometry AS IS
            self.logger.feedback_debug("OD-strategy AS IS")
            # all OD-parts wil be added AS IS
            geom_thematic_od = safe_difference(input_geometry, reference_union)

        elif (
            self.config.od_strategy == OpenDomainStrategy.SNAP_INNER_SIDE
            or self.config.od_strategy == OpenDomainStrategy.EXCLUDE
        ):
            # integrates the entire inner area of the input geometry,
            # so Open Domain of the inner area is included in the result
            self.logger.feedback_debug("OD-strategy OD_SNAP_INNER_SIDE or EXCLUDE")
            geom_thematic_od = self._od_full_area(
                input_geometry, relevant_distance, reference_union, mitre_limit
            )

        elif self.config.od_strategy == OpenDomainStrategy.SNAP_ALL_SIDE:
            #  Inner & Outer-reference-boundaries are used.
            # integrates the entire inner area of the input geometry,
            self.logger.feedback_debug("OD-strategy OD-SNAP_ALL_SIDE")
            (
                geom_thematic_od,
                relevant_difference_array,
                relevant_intersection_array,
            ) = self._od_snap_all_side(
                input_geometry,
                input_geometry_inner,
                relevant_distance,
                correction_distance,
                mitre_limit,
                reference_union,
                outer=False,
            )
            # This part calculates the full area
            geom_theme_od_min_clipped_plus_buffered_clipped = self._od_full_area(
                geometry=input_geometry,
                relevant_distance=relevant_distance,
                reference_union=reference_union,
                mitre_limit=mitre_limit,
            )
            # UNION of both elements
            geom_thematic_od = safe_union(
                geom_theme_od_min_clipped_plus_buffered_clipped, geom_thematic_od
            )
        elif self.config.od_strategy == OpenDomainStrategy.SNAP_PREFER_VERTICES:
            self.logger.feedback_debug("OD-strategy SNAP_PREFER_VERTICES")
            geom_thematic_od = self._od_snap(
                geometry=input_geometry,
                relevant_distance=relevant_distance,
                snap_strategy=SnapStrategy.PREFER_VERTICES,
                mitre_limit=mitre_limit,
                reference_union=reference_union,
            )
        elif self.config.od_strategy == OpenDomainStrategy.SNAP_PREFER_ENDS_AND_ANGLES:
            self.logger.feedback_debug("OD-strategy SNAP_PREFER_ENDS_AND_ANGLES")
            geom_thematic_od = self._od_snap(
                geometry=input_geometry,
                relevant_distance=relevant_distance,
                snap_strategy=SnapStrategy.PREFER_ENDS_AND_ANGLES,
                mitre_limit=mitre_limit,
                reference_union=reference_union,
            )

        elif self.config.od_strategy == OpenDomainStrategy.SNAP_NO_PREFERENCE:
            self.logger.feedback_debug("OD-strategy SNAP_NO_PREFERENCE")
            geom_thematic_od = self._od_snap(
                geometry=input_geometry,
                relevant_distance=relevant_distance,
                snap_strategy=SnapStrategy.NO_PREFERENCE,
                mitre_limit=mitre_limit,
                reference_union=reference_union,
            )

        elif self.config.od_strategy == OpenDomainStrategy.SNAP_ONLY_VERTICES:
            self.logger.feedback_debug("OD-strategy SNAP_ONLY_VERTICES")
            geom_thematic_od = self._od_snap(
                geometry=input_geometry,
                relevant_distance=relevant_distance,
                snap_strategy=SnapStrategy.ONLY_VERTICES,
                mitre_limit=mitre_limit,
                reference_union=reference_union,
            )

        # ADD THEMATIC_OD
        preresult = self._add_multi_polygons_from_geom_to_array(geom_thematic_od, [])
        return (
            preresult,
            relevant_intersection_array,
            relevant_difference_array,
        )

    def _calculate_geom_by_intersection_and_reference(
        self,
        *,
        geom_intersection: BaseGeometry,
        geom_reference: BaseGeometry,
        input_geometry_inner: BaseGeometry,
        is_open_domain: bool,
        buffer_distance: float,
        mitre_limit: float,
        get_geom_difference=None,
    ) -> tuple[BaseGeometry, BaseGeometry, BaseGeometry]:
        """
        Decides the resulting geometry for a specific intersection area.

        This is the heart of the area-based decision logic. It calculates the
        percentage of overlap and applies thresholds for inclusion/exclusion.

        Parameters
        ----------
        geom_intersection : BaseGeometry
            The intersection between input and reference.
        geom_reference : BaseGeometry
            The specific reference feature being evaluated.
        input_geometry_inner : BaseGeometry
            The protected inner part of the input.
        is_open_domain : bool
            Whether this calculation is for an area without reference features.
        buffer_distance : float
            Buffer used to define "relevance".
        mitre_limit : float
            Mitre limit for buffering.
        get_geom_difference : callable, optional
            Returns ``geom_reference - geom_intersection`` (possibly cached);
            computed here when not given.

        Returns
        -------
        tuple
            A tuple containing (result_geometry, relevant_intersection, relevant_difference).

        Notes
        -----
        Overlap criteria:
        -   **Full Inclusion**: Overlap >= `threshold_inclusion_percentage`.
        -   **Full Exclusion**: Overlap < `threshold_exclusion_percentage`.
        -   **Partial Alignment**: Calculated via negative/positive buffering
            when overlap falls between thresholds.


        """

        def _empty_polygon() -> Polygon:
            # Keep return type stable for downstream union/array logic.
            return Polygon()

        buffer_distance_x2 = 2 * buffer_distance
        is_open_domain_reference = geom_reference.area == 0
        if is_open_domain_reference:
            overlap = float("inf")
        else:
            overlap = geom_intersection.area * 100 / geom_reference.area

        if (
            overlap < self.config.threshold_exclusion_percentage
            or geom_intersection.area < self.config.threshold_exclusion_area
        ):
            empty = _empty_polygon()
            return empty, empty, empty

        if (
            overlap >= self.config.threshold_inclusion_percentage
            and not is_open_domain_reference
        ):
            return geom_reference, geom_reference, _empty_polygon()

        if get_geom_difference is not None:
            geom_difference = get_geom_difference()
        else:
            geom_difference = safe_difference(geom_reference, geom_intersection)
        geom_relevant_intersection = buffer_neg(
            geom_intersection,
            buffer_distance,
            mitre_limit=mitre_limit,
        )
        geom_intersection_inner = safe_intersection(
            geom_intersection, input_geometry_inner
        )  # this part is the intersection-part that always has to be kept, because it is inside the inner_geometry

        geom_relevant_difference = buffer_neg(
            geom_difference,
            buffer_distance,
            mitre_limit=mitre_limit,
        )
        geom_difference_2_buffered = None

        def _get_geom_difference_2_buffered():
            nonlocal geom_difference_2_buffered
            if geom_difference_2_buffered is None:
                geom_intersection_buffered = buffer_pos(
                    geom_intersection, buffer_distance_x2
                )
                geom_difference_2 = safe_difference(
                    geom_reference, geom_intersection_buffered
                )
                geom_difference_2_buffered = buffer_pos(
                    geom_difference_2, buffer_distance_x2
                )
            return geom_difference_2_buffered

        if (
            not geom_intersection_inner.is_empty
            and geom_relevant_intersection.is_empty
            and not geom_relevant_difference.is_empty
        ):
            geom_x = safe_intersection(
                geom_intersection,
                buffer_pos(geom_intersection_inner, buffer_distance_x2),
            )

            geom_x = snap_geometry_to_reference(
                geom_x,
                geom_reference,
                max_segment_length=self.config.partial_snap_max_segment_length,
                snap_strategy=self.config.partial_snap_strategy,
                tolerance=2 * buffer_distance,
                angle_threshold_degrees=self.config.angle_threshold_degrees,
            )

            geom = geom_x
        elif (
            not geom_relevant_intersection.is_empty
            and not geom_relevant_difference.is_empty
        ):
            # relevant intersection and relevant difference

            geom_x = safe_difference(
                geom_reference,
                safe_intersection(
                    geom_difference,
                    buffer_neg_pos(
                        geom_difference,
                        buffer_distance,
                        mitre_limit=mitre_limit,
                    ),
                ),
            )
            geom_x = buffer_neg_pos(geom_x, buffer_distance, mitre_limit=mitre_limit)
            geom_x = safe_difference(geom_x, _get_geom_difference_2_buffered())

            geom_x = safe_intersection(geom_x, geom_reference)

            if self.config.partial_snapping:
                geom_x = snap_geometry_to_reference(
                    geom_x,
                    geom_reference,
                    max_segment_length=self.config.partial_snap_max_segment_length,
                    snap_strategy=self.config.partial_snap_strategy,
                    tolerance=2 * buffer_distance,
                    angle_threshold_degrees=self.config.angle_threshold_degrees,
                )
            geom = safe_unary_union(
                [geom_x, geom_relevant_intersection, geom_intersection_inner]
            )

            # when calculating for OD, we create a 'virtual parcel'. When calculating this
            # virtual parcel, it is buffered to take outer boundaries into account.
            # This results in a side effect that there are extra non-logical parts included
            # in the result. The function below tries to exclude these non-logical parts.
            # see eo_id 206363 with relevant distance=0.2m and SNAP_ALL_SIDE
            if is_open_domain:
                geom = get_relevant_polygons_from_geom(
                    geom, buffer_distance, mitre_limit
                )
        elif (
            not geom_relevant_intersection.is_empty
            and geom_relevant_difference.is_empty
        ):
            geom = geom_reference
        elif (
            geom_relevant_intersection.is_empty
            and not geom_relevant_difference.is_empty
        ):
            geom = geom_relevant_intersection  # (=empty geometry)
        else:
            # No relevant intersection and no relevant difference
            if is_open_domain:
                # geom = geom_relevant_intersection  # (=empty geometry)
                geom = snap_geometry_to_reference(
                    geom_intersection,
                    geom_reference,
                    snap_strategy=self.config.partial_snap_strategy,
                    tolerance=2 * buffer_distance,
                    max_segment_length=self.config.partial_snap_max_segment_length,
                    angle_threshold_degrees=self.config.angle_threshold_degrees,
                )
            elif not geom_intersection_inner.is_empty:
                geom = safe_difference(
                    geom_reference, _get_geom_difference_2_buffered()
                )
            elif self.config.threshold_overlap_percentage < 0:
                # if we take a value of -1, the original border will be used
                geom = geom_intersection
            elif overlap > self.config.threshold_overlap_percentage:
                geom = geom_reference
            else:
                geom = geom_relevant_intersection  # (=empty geometry)
        return geom, geom_relevant_intersection, geom_relevant_difference


class NetworkGeometryProcessor(BaseProcessor):
    """
    Processor that aligns geometries based on a linear network.

    This processor decomposes polygons into their exterior and interior linear
    rings and aligns these boundaries to the linear elements (lines and points)
    found in the reference dataset.

    Attributes
    ----------
    processor_id : ProcessorID
        The unique identifier for this processor (ProcessorID.NETWORK).
    """

    processor_id = ProcessorID.NETWORK

    def preselect_reference_union(
        self, reference_data, geometry, max_relevant_distance, correction_distance
    ):
        return self.local_polygonal_reference_union(
            reference_data,
            geometry,
            max_relevant_distance,
            correction_distance,
            self.config.buffer_multiplication_factor,
        )

    def __init__(self, config: ProcessorConfig, feedback: Any = None):
        super().__init__(config=config, feedback=feedback)
        self._directed_ref_index_cache = {}

    def process(
        self,
        *,
        input_geometry: BaseGeometry,
        reference_data: AlignerFeatureCollection,
        mitre_limit: float,
        correction_distance: float,
        relevant_distance: float,
        **kwargs: Any,
    ) -> ProcessResult:
        """
        Aligns the boundaries of the input geometry to a reference network.

        The process buffers the input to find relevant network elements,
        processes exterior and interior rings separately, and reconstructs
        the polygon after alignment.

        Parameters
        ----------
        input_geometry : BaseGeometry
            The thematic geometry (Polygon or MultiPolygon) to align.
        reference_data : AlignerFeatureCollection
            The reference dataset, specifically using its `elements` property.
        mitre_limit : float
            Mitre limit for buffering operations.
        correction_distance : float
            Distance used for cleaning and noise reduction.
        relevant_distance : float
            The maximum distance to search for network elements.
        **kwargs : Any
            Additional arguments passed to the processor.

        Returns
        -------
        ProcessResult
            A dictionary containing the reconstructed and cleaned polygon.

        Notes
        -----
        The network processing follows a "deconstruct-align-reconstruct" flow.
        When polygonal reference coverage exists, `od_strategy` is applied
        before and after the network alignment (EXCLUDE/AS_IS/SNAP_* behavior).
        Without polygonal reference coverage, processing falls back to regular
        network alignment against reference elements.



        ```{mermaid}
        graph TD
            In[Input Polygon] --> Decon[Deconstruct: Exterior & Interiors]
            Decon --> ODCheck{Polygonal ref coverage?}
            ODCheck -- No --> Buff[Buffer Input to Find Network]
            ODCheck -- Yes --> ODPrep[Prepare OD handling by strategy]
            ODPrep --> Buff
            Buff --> Align[Align Segments to Network Elements]
            Align --> Recon[Reconstruct Polygon Rings]
            Recon --> Post[Post-processing & Sliver Removal]
            Post --> End[Final ProcessResult]
        ```
        """
        perf_collector = kwargs.get("perf_collector")
        t_total = time.perf_counter()
        reference_candidates = kwargs.get("reference_candidates")
        processing_area = self._normalize_processing_area(kwargs.get("processing_area"))
        if processing_area is not None and not kwargs.get(
            "_processing_area_applied", False
        ):
            scoped_kwargs = dict(kwargs)
            scoped_kwargs["processing_area"] = None
            scoped_kwargs["_processing_area_applied"] = True
            return self._process_with_processing_area(
                input_geometry=input_geometry,
                processing_area=processing_area,
                reference_data=reference_data,
                relevant_distance=relevant_distance,
                mitre_limit=mitre_limit,
                correction_distance=correction_distance,
                scoped_processor=lambda scoped_geom: self.process(
                    input_geometry=scoped_geom,
                    reference_data=reference_data,
                    mitre_limit=mitre_limit,
                    correction_distance=correction_distance,
                    relevant_distance=relevant_distance,
                    **scoped_kwargs,
                ),
            )
        self.check_area_limit(input_geometry)
        input_geometry = to_multi(input_geometry)
        reference_elements_candidates = kwargs.get("reference_elements_candidates")

        # Determine the search area for relevant network elements
        input_geometry_buffered = buffer_pos(
            input_geometry,
            relevant_distance * self.config.buffer_multiplication_factor,
        )

        if reference_candidates is None:
            reference_candidate_ids = reference_data.items.take(
                reference_data.tree.query(input_geometry_buffered)
            ).tolist()
        else:
            reference_candidate_ids = reference_candidates
        # Fetch linear/point elements from reference that fall within the buffer:
        # only from the nearby features, not from the complete reference layer.
        base_reference_elements = (
            reference_elements_candidates
            if reference_elements_candidates is not None
            else self.reference_elements_for_ids(
                reference_data, reference_candidate_ids
            )
        )
        reference_feature_records = None
        precomputed_ref_direction_index = None
        if self.config.network_use_directed_graph:
            if reference_candidates is None:
                # Build direction lookup from the full reference feature set used
                # by this processor call to avoid local-buffer direction mismatch
                # when routing reaches broader network parts.
                reference_candidate_ids = list(reference_data.features.keys())
            reference_feature_records = []
            filtered_reference_ids = []
            for key_ref in reference_candidate_ids:
                feat = reference_data.features.get(key_ref)
                if feat is None:
                    continue
                feat_geom = feat.geometry
                if feat_geom is None or feat_geom.is_empty:
                    continue
                filtered_reference_ids.append(key_ref)
                reference_feature_records.append(
                    {
                        "id": key_ref,
                        "geometry": feat_geom,
                        "properties": feat.properties or {},
                    }
                )
            direction_cache_key = (
                id(reference_data.features),
                tuple(filtered_reference_ids),
                self.config.network_oneway_field,
                tuple(self.config.network_oneway_forward_values),
                tuple(self.config.network_oneway_reverse_values),
            )
            precomputed_ref_direction_index = self._directed_ref_index_cache.get(
                direction_cache_key
            )
            if precomputed_ref_direction_index is None:
                precomputed_ref_direction_index = _build_reference_segment_index(
                    reference_feature_records=reference_feature_records,
                    oneway_field=self.config.network_oneway_field,
                    oneway_forward_values=self.config.network_oneway_forward_values,
                    oneway_reverse_values=self.config.network_oneway_reverse_values,
                )
                # One entry per set of reference candidates (per feature when
                # preselected): keep the cache bounded.
                if len(self._directed_ref_index_cache) >= 256:
                    self._directed_ref_index_cache.clear()
                self._directed_ref_index_cache[direction_cache_key] = (
                    precomputed_ref_direction_index
                )
        t_query = time.perf_counter()
        reference = safe_unary_union(
            safe_intersection(base_reference_elements, input_geometry_buffered)
        )
        if perf_collector is not None:
            perf_collector.add(
                "processor.network.reference_query",
                time.perf_counter() - t_query,
            )
        # Local equivalent of the polygonal union of the complete reference layer.
        polygonal_reference_union = self.local_polygonal_reference_union(
            reference_data,
            input_geometry,
            relevant_distance,
            correction_distance,
            self.config.buffer_multiplication_factor,
            reference_union=kwargs.get("reference_union_candidates"),
        )
        has_polygonal_od = not polygonal_reference_union.is_empty

        geometry_to_process = input_geometry
        geometry_od_as_is = GeometryCollection()

        if has_polygonal_od:
            if self.config.od_strategy == OpenDomainStrategy.EXCLUDE:
                clipped = safe_intersection(input_geometry, polygonal_reference_union)
                geometry_to_process = (
                    clipped if clipped is not None else GeometryCollection()
                )
            elif self.config.od_strategy == OpenDomainStrategy.AS_IS:
                clipped = safe_intersection(input_geometry, polygonal_reference_union)
                geometry_to_process = (
                    clipped if clipped is not None else GeometryCollection()
                )
                od_as_is = safe_difference(input_geometry, polygonal_reference_union)
                geometry_od_as_is = (
                    od_as_is if od_as_is is not None else GeometryCollection()
                )
            elif self.config.od_strategy != OpenDomainStrategy.EXCLUDE:
                virtual_reference = self._create_virtual_reference(
                    input_geometry,
                    relevant_distance,
                    polygonal_reference_union,
                    correction_distance,
                    mitre_limit,
                    False,
                )
                virtual_reference_elements = extract_points_lines_from_geometry(
                    virtual_reference
                )
                reference = safe_unary_union([reference, virtual_reference_elements])
        geometry_to_process = _to_multi_network_fast(geometry_to_process)

        geom_processed_list = []

        t_core = time.perf_counter()
        if isinstance(geometry_to_process, MultiPolygon):
            # Cast to MultiPolygon for consistent iteration
            for polygon in geometry_to_process.geoms:
                # 1. Process the outer boundary
                exterior = polygon.exterior
                exterior_processed = self._process_by_network(
                    exterior,
                    reference,
                    reference_feature_records,
                    precomputed_ref_direction_index,
                    relevant_distance,
                    correction_distance=correction_distance,
                    close_output=True,
                )

                # 2. Process all inner holes
                interiors = polygon.interiors
                interiors_processed = []
                for i in interiors:
                    i_processed = self._process_by_network(
                        i,
                        reference,
                        reference_feature_records,
                        precomputed_ref_direction_index,
                        relevant_distance,
                        correction_distance=correction_distance,
                        close_output=True,
                    )
                    interiors_processed.append(i_processed)

                # 3. Reconstruct the polygon
                geom_processed = Polygon(exterior_processed, interiors_processed)
                geom_processed_list.append(geom_processed)
        else:
            # Handling for non-polygonal geometries (e.g. LineStrings)
            for geom in geometry_to_process.geoms:
                geom_processed = self._process_by_network(
                    geom,
                    reference,
                    reference_feature_records,
                    precomputed_ref_direction_index,
                    relevant_distance,
                    correction_distance=correction_distance,
                    close_output=False,
                )
                geom_processed_list.append(geom_processed)
        if perf_collector is not None:
            perf_collector.add("processor.network.core", time.perf_counter() - t_core)

        # Merge all processed parts
        if len(geom_processed_list) == 1:
            geom_processed = geom_processed_list[0]
        elif len(geom_processed_list) == 0:
            geom_processed = GeometryCollection()
        else:
            geom_processed = safe_unary_union(geom_processed_list)

        if (
            has_polygonal_od
            and self.config.od_strategy == OpenDomainStrategy.AS_IS
            and not geometry_od_as_is.is_empty
        ):
            geom_processed = safe_unary_union([geom_processed, geometry_od_as_is])

        # Standard cleaning pipeline
        t_post = time.perf_counter()
        result = self._postprocess_preresult(
            geom_processed,
            input_geometry,
            GeometryCollection(),
            GeometryCollection(),
            relevant_distance,
            polygonal_reference_union,
            mitre_limit,
            correction_distance,
        )
        if perf_collector is not None:
            perf_collector.add(
                "processor.network.postprocess", time.perf_counter() - t_post
            )
            perf_collector.add("processor.network.total", time.perf_counter() - t_total)
        return result

    def _process_by_network(
        self,
        geom_to_process,
        reference,
        reference_feature_records=None,
        precomputed_ref_direction_index=None,
        relevant_distance=1,
        correction_distance=0.01,
        close_output=False,
    ):
        geom_to_process_buffered = buffer_pos(geom_to_process, relevant_distance)
        reference_intersection_raw = safe_intersection(
            reference, geom_to_process_buffered
        )
        reference_intersection = _to_multi_network_fast(reference_intersection_raw)
        if reference_intersection.is_empty:
            return geom_to_process
        reference_intersection_buffered = _buffer_parts(
            reference_intersection, relevant_distance
        )
        thematic_difference_raw = safe_difference(
            geom_to_process, reference_intersection_buffered
        )
        thematic_difference = _to_multi_network_fast(thematic_difference_raw)

        if isinstance(geom_to_process, Point):
            if self.config.snap_strategy == SnapStrategy.NO_PREFERENCE:
                reference_intersection_points = None
            else:
                reference_intersection_points = MultiPoint(
                    list(get_non_pseudo_coords(reference_intersection, reference))
                )
            p1, p2 = nearest_points(geom_to_process, reference_intersection)
            if (
                not reference_intersection_points is None
                and not reference_intersection_points.is_empty
            ):
                p1_vertices, p2_vertices = nearest_points(
                    geom_to_process, reference_intersection_points
                )
                if not p2_vertices is None and not p2_vertices.is_empty:
                    p2 = p2_vertices
            geom_processed = p2
        else:
            # Linestring; Use of graph
            geom_processed = self._get_processed_network_path(
                input_geometry=geom_to_process,
                reference=reference,
                reference_feature_records=reference_feature_records,
                precomputed_ref_direction_index=precomputed_ref_direction_index,
                reference_intersection=reference_intersection,
                thematic_difference=thematic_difference,
                relevant_distance=relevant_distance,
                correction_distance=correction_distance,
            )
            if (
                close_output
                and geom_processed is not None
                and not geom_processed.is_ring
            ):
                closed_coords = list(geom_processed.coords) + [geom_processed.coords[0]]
                geom_processed = LineString(closed_coords)
        if geom_processed is None:
            return geom_processed
        return ensure_valid(geom_processed)

    def _get_processed_network_path(
        self,
        input_geometry,
        reference,
        reference_feature_records,
        reference_intersection,
        thematic_difference,
        relevant_distance,
        correction_distance,
        precomputed_ref_direction_index=None,
    ):
        graph = build_custom_network(
            input_geometry=input_geometry,
            theme_multiline=thematic_difference,
            reference=reference,
            reference_feature_records=reference_feature_records,
            precomputed_ref_direction_index=precomputed_ref_direction_index,
            reference_intersection=reference_intersection,
            relevant_distance=relevant_distance,
            gap_threshold=0.1,
            snap_dist=correction_distance,
            directed=self.config.network_use_directed_graph,
            backend=self.config.network_graph_backend,
            oneway_field=self.config.network_oneway_field,
            oneway_forward_values=self.config.network_oneway_forward_values,
            oneway_reverse_values=self.config.network_oneway_reverse_values,
            allow_connector_edges_when_directed=self.config.network_allow_connector_edges_when_directed,
            directed_connector_penalty_factor=self.config.network_directed_connector_penalty_factor,
        )
        return find_best_path_in_network(
            input_geometry,
            graph,
            snap_strategy=self.config.snap_strategy,
            tolerance=relevant_distance,
            angle_threshold_degrees=self.config.angle_threshold_degrees,
        )


class DirectedNetworkGeometryProcessor(NetworkGeometryProcessor):
    """
    Thin wrapper around NetworkGeometryProcessor with directed-graph mode enabled.

    This subclass keeps all routing and processing logic identical to
    `NetworkGeometryProcessor`, but forces `network_use_directed_graph=True`
    in its local config copy.
    """

    processor_id = ProcessorID.DIRECTED_NETWORK

    def __init__(self, config: ProcessorConfig, feedback: Any = None):
        directed_config = replace(config, network_use_directed_graph=True)
        super().__init__(config=directed_config, feedback=feedback)


class AnchorGeometryProcessor(BaseProcessor):
    """
    Processor that aligns linear geometries using an anchor-guided routing flow.

    Anchor routing keeps start and end points as mandatory anchors, adds thematic
    sharp-angle vertices as anchors (threshold from
    ``ProcessorConfig.angle_threshold_degrees``), and inserts periodic anchors
    on long stretches (spacing from ``ProcessorConfig.max_anchor_distance``).

    Routing behavior is two-phase:
    1. Anchor matching is validated on a local reference subset (within
       ``relevant_distance``).
    2. If anchors are matched locally, segment routing can use the wider
       reference line network within ``relevant_distance *
       buffer_multiplication_factor + max_outer_buffer`` of the geometry. When
       the Aligner processes several relevant distances, the network within
       the largest one is preselected once and used for all of them.

    Anchors without a local match are preserved as original thematic points and
    are kept in the reconstructed route.

    When ``ProcessorConfig.network_use_directed_graph`` is enabled, the
    processor builds a directed reference graph and applies one-way constraints
    via the same oneway parameters used by ``NetworkGeometryProcessor``.

    For polygon inputs this processor delegates to ``NetworkGeometryProcessor``.
    """

    processor_id = ProcessorID.ANCHOR

    def __init__(self, config: ProcessorConfig, feedback: Any = None):
        super().__init__(config=config, feedback=feedback)
        self._directed_ref_index_cache = {}

    def _routing_distance(self, relevant_distance: float) -> float:
        """Distance around the geometry of the reference network used for
        routing; the same search distance the Aligner uses for its
        preselection."""
        return (
            relevant_distance * self.config.buffer_multiplication_factor
            + self.config.max_outer_buffer
        )

    def preselect_reference_union(
        self, reference_data, geometry, max_relevant_distance, correction_distance
    ):
        if isinstance(geometry, (Polygon, MultiPolygon)):
            return self._delegate(NetworkGeometryProcessor).preselect_reference_union(
                reference_data, geometry, max_relevant_distance, correction_distance
            )
        return self.local_polygonal_reference_union(
            reference_data,
            geometry,
            self._routing_distance(max_relevant_distance),
            correction_distance,
            1.0,
        )

    def process(
        self,
        *,
        input_geometry: BaseGeometry,
        reference_data: AlignerFeatureCollection,
        mitre_limit: float,
        correction_distance: float,
        relevant_distance: float,
        **kwargs: Any,
    ) -> ProcessResult:
        processing_area = self._normalize_processing_area(kwargs.get("processing_area"))
        if processing_area is not None and not kwargs.get(
            "_processing_area_applied", False
        ):
            scoped_kwargs = dict(kwargs)
            scoped_kwargs["processing_area"] = None
            scoped_kwargs["_processing_area_applied"] = True
            return self._process_with_processing_area(
                input_geometry=input_geometry,
                processing_area=processing_area,
                reference_data=reference_data,
                relevant_distance=relevant_distance,
                mitre_limit=mitre_limit,
                correction_distance=correction_distance,
                scoped_processor=lambda scoped_geom: self.process(
                    input_geometry=scoped_geom,
                    reference_data=reference_data,
                    mitre_limit=mitre_limit,
                    correction_distance=correction_distance,
                    relevant_distance=relevant_distance,
                    **scoped_kwargs,
                ),
            )
        self.check_area_limit(input_geometry)
        reference_elements_candidates = kwargs.get("reference_elements_candidates")
        reference_candidates = kwargs.get("reference_candidates")

        if isinstance(input_geometry, (Polygon, MultiPolygon)):
            # Keep polygon handling consistent by delegating to the network processor.
            processor = self._delegate(NetworkGeometryProcessor)
            return processor.process(
                input_geometry=input_geometry,
                reference_data=reference_data,
                mitre_limit=mitre_limit,
                correction_distance=correction_distance,
                relevant_distance=relevant_distance,
                **kwargs,
            )

        input_multi = to_multi(input_geometry)
        search_geom = buffer_pos(
            input_multi, relevant_distance * self.config.buffer_multiplication_factor
        )
        if reference_candidates is None or reference_elements_candidates is None:
            # No preselection by the Aligner: select the routing network
            # around the geometry the same way it would.
            routing_geom = buffer_pos(
                input_multi, self._routing_distance(relevant_distance), mitre_limit
            )
            if reference_candidates is None:
                reference_candidates = reference_data.items.take(
                    reference_data.tree.query(routing_geom)
                ).tolist()
            reference_elements_candidates = safe_unary_union(
                safe_intersection(
                    self.reference_elements_for_ids(
                        reference_data, reference_candidates
                    ),
                    routing_geom,
                )
            )
        base_reference_elements = reference_elements_candidates
        polygonal_reference_union = self.local_polygonal_reference_union(
            reference_data,
            input_multi,
            self._routing_distance(relevant_distance),
            correction_distance,
            1.0,
            reference_union=kwargs.get("reference_union_candidates"),
        )
        reference_subset = safe_intersection(base_reference_elements, search_geom)
        reference_parts = extract_points_lines_from_geometry(reference_subset)
        reference_lines_local = [
            part
            for part in get_parts(reference_parts)
            if isinstance(part, LineString) and part.length > 0
        ]
        reference_parts_full = extract_points_lines_from_geometry(
            base_reference_elements
        )
        reference_lines_full = [
            part
            for part in get_parts(reference_parts_full)
            if isinstance(part, LineString) and part.length > 0
        ]
        reference_feature_records = None
        precomputed_ref_direction_index = None
        if self.config.network_use_directed_graph:
            # Direction lookup for the whole routing network (not only the
            # local anchor search area).
            reference_feature_records = []
            filtered_reference_ids = []
            for key_ref in reference_candidates:
                feat = reference_data.features.get(key_ref)
                if feat is None:
                    continue
                feat_geom = feat.geometry
                if feat_geom is None or feat_geom.is_empty:
                    continue
                filtered_reference_ids.append(key_ref)
                reference_feature_records.append(
                    {
                        "id": key_ref,
                        "geometry": feat_geom,
                        "properties": feat.properties or {},
                    }
                )
            direction_cache_key = (
                id(reference_data.features),
                tuple(filtered_reference_ids),
                self.config.network_oneway_field,
                tuple(self.config.network_oneway_forward_values),
                tuple(self.config.network_oneway_reverse_values),
            )
            precomputed_ref_direction_index = self._directed_ref_index_cache.get(
                direction_cache_key
            )
            if precomputed_ref_direction_index is None:
                precomputed_ref_direction_index = _build_reference_segment_index(
                    reference_feature_records=reference_feature_records,
                    oneway_field=self.config.network_oneway_field,
                    oneway_forward_values=self.config.network_oneway_forward_values,
                    oneway_reverse_values=self.config.network_oneway_reverse_values,
                )
                # One entry per set of reference candidates (per feature when
                # preselected): keep the cache bounded.
                if len(self._directed_ref_index_cache) >= 256:
                    self._directed_ref_index_cache.clear()
                self._directed_ref_index_cache[direction_cache_key] = (
                    precomputed_ref_direction_index
                )
        if not reference_lines_local or not reference_lines_full:
            return self._postprocess_preresult(
                input_multi,
                input_multi,
                GeometryCollection(),
                GeometryCollection(),
                relevant_distance,
                polygonal_reference_union,
                mitre_limit,
                correction_distance,
            )

        anchor_selection_graph = self._build_reference_graph(
            reference_lines_local,
            precomputed_ref_direction_index=precomputed_ref_direction_index,
        )
        graph = self._build_reference_graph(
            reference_lines_full,
            precomputed_ref_direction_index=precomputed_ref_direction_index,
        )
        if (
            anchor_selection_graph.number_of_edges() == 0
            or graph.number_of_edges() == 0
        ):
            return self._postprocess_preresult(
                input_multi,
                input_multi,
                GeometryCollection(),
                GeometryCollection(),
                relevant_distance,
                polygonal_reference_union,
                mitre_limit,
                correction_distance,
            )

        aligned_parts = []
        for part in get_parts(input_multi):
            if part is None or part.is_empty:
                continue
            if isinstance(part, Point):
                if self._has_nearby_snap_candidate(
                    part, anchor_selection_graph, relevant_distance
                ):
                    aligned_parts.append(self._snap_point_to_graph(part, graph))
                else:
                    aligned_parts.append(part)
                continue
            if isinstance(part, LineString):
                aligned_parts.append(
                    self._align_linestring_anchor_routing(
                        part,
                        graph,
                        relevant_distance=relevant_distance,
                        anchor_selection_graph=anchor_selection_graph,
                    )
                )
                continue
            if isinstance(part, MultiLineString):
                for ls in part.geoms:
                    aligned_parts.append(
                        self._align_linestring_anchor_routing(
                            ls,
                            graph,
                            relevant_distance=relevant_distance,
                            anchor_selection_graph=anchor_selection_graph,
                        )
                    )

        if not aligned_parts:
            geom_processed = GeometryCollection()
        elif len(aligned_parts) == 1:
            geom_processed = aligned_parts[0]
        else:
            geom_processed = safe_unary_union(aligned_parts)

        return self._postprocess_preresult(
            geom_processed,
            input_multi,
            GeometryCollection(),
            GeometryCollection(),
            relevant_distance,
            polygonal_reference_union,
            mitre_limit,
            correction_distance,
        )

    def _build_reference_graph(
        self,
        lines: list[LineString],
        precomputed_ref_direction_index=None,
    ) -> Graph:
        graph = new_graph(
            directed=self.config.network_use_directed_graph,
            backend=self.config.network_graph_backend,
        )
        for line in lines:
            coords = list(line.coords)
            if len(coords) < 2:
                continue
            for i in range(len(coords) - 1):
                a = tuple(coords[i])
                b = tuple(coords[i + 1])
                seg = LineString([a, b])
                length = float(seg.length)
                if length <= 0:
                    continue
                if graph.has_edge(a, b):
                    existing = graph[a][b].get("length", float("inf"))
                    if length >= existing:
                        continue
                if self.config.network_use_directed_graph:
                    _add_reference_edge(
                        graph,
                        a,
                        b,
                        direction_index=precomputed_ref_direction_index,
                        length=length,
                        geometry=seg,
                        tag="ref_lines",
                    )
                else:
                    graph.add_edge(a, b, length=length, geometry=seg, tag="ref_lines")
        return graph

    def _snap_point_to_graph(self, point: Point, graph: Graph) -> Point:
        if graph.number_of_nodes() == 0:
            return point
        node = _select_network_node_by_snap_strategy(
            point,
            graph,
            snap_strategy=self.config.snap_strategy,
            tolerance=None,
            angle_threshold_degrees=self.config.angle_threshold_degrees,
            node_list=list(graph.nodes),
            node_points_tree=None,
        )
        if node is None:
            node = nearest_node(point, graph.nodes)
        if node is None:
            return point
        return Point(node[0], node[1])

    def _has_nearby_snap_candidate(
        self, point: Point, graph: Graph, relevant_distance: float
    ) -> bool:
        if graph.number_of_nodes() == 0:
            return False
        node = _select_network_node_by_snap_strategy(
            point,
            graph,
            snap_strategy=self.config.snap_strategy,
            tolerance=relevant_distance,
            angle_threshold_degrees=self.config.angle_threshold_degrees,
            node_list=list(graph.nodes),
            node_points_tree=None,
        )
        if node is None:
            return False
        return Point(node).distance(point) <= float(relevant_distance)

    def _anchor_points(self, line: LineString) -> list[Point]:
        if line.length == 0:
            return [Point(line.coords[0])]
        coords = list(line.coords)
        anchor_distances = {0.0, float(line.length)}

        # Add thematic vertices with a sharp angle as mandatory anchors.
        angle_threshold = float(self.config.angle_threshold_degrees)
        for i in range(1, len(coords) - 1):
            prev_pt = coords[i - 1]
            cur_pt = coords[i]
            next_pt = coords[i + 1]
            u = (prev_pt[0] - cur_pt[0], prev_pt[1] - cur_pt[1])
            v = (next_pt[0] - cur_pt[0], next_pt[1] - cur_pt[1])
            norm_u = (u[0] * u[0] + u[1] * u[1]) ** 0.5
            norm_v = (v[0] * v[0] + v[1] * v[1]) ** 0.5
            if norm_u == 0 or norm_v == 0:
                continue
            angle = float(_angle_between_vectors_degrees(u, v))
            if angle <= angle_threshold:
                d = float(line.project(Point(cur_pt)))
                anchor_distances.add(d)

        # Add periodic anchors for long straight stretches.
        step = max(float(self.config.max_anchor_distance), 1e-9)
        d = step
        while d < float(line.length):
            anchor_distances.add(float(d))
            d += step

        ordered_distances = sorted(anchor_distances)
        return [line.interpolate(d) for d in ordered_distances]

    def _align_linestring_anchor_routing(
        self,
        line: LineString,
        graph: Graph,
        relevant_distance: float,
        anchor_selection_graph: Graph | None = None,
    ) -> LineString:
        if line is None or line.is_empty or line.length == 0:
            return line
        anchors = self._anchor_points(line)
        selection_graph = (
            anchor_selection_graph if anchor_selection_graph is not None else graph
        )
        selection_nodes = list(selection_graph.nodes)
        route_nodes = list(graph.nodes)
        anchor_targets: list[dict[str, Any]] = []
        for anchor in anchors:
            if selection_graph.number_of_nodes() == 0 or graph.number_of_nodes() == 0:
                return line
            selection_node = _select_network_node_by_snap_strategy(
                anchor,
                selection_graph,
                snap_strategy=self.config.snap_strategy,
                tolerance=relevant_distance,
                angle_threshold_degrees=self.config.angle_threshold_degrees,
                node_list=selection_nodes,
                node_points_tree=None,
            )
            if selection_node is None or Point(selection_node).distance(anchor) > float(
                relevant_distance
            ):
                anchor_targets.append({"coord": (anchor.x, anchor.y), "node": None})
                continue
            selection_point = Point(selection_node[0], selection_node[1])
            node = _select_network_node_by_snap_strategy(
                selection_point,
                graph,
                snap_strategy=self.config.snap_strategy,
                tolerance=None,
                angle_threshold_degrees=self.config.angle_threshold_degrees,
                node_list=route_nodes,
                node_points_tree=None,
            )
            if node is None:
                node = nearest_node(selection_point, graph.nodes)
            if node is None:
                anchor_targets.append({"coord": (anchor.x, anchor.y), "node": None})
                continue
            coord = (float(node[0]), float(node[1]))
            if not anchor_targets or coord != anchor_targets[-1]["coord"]:
                anchor_targets.append({"coord": coord, "node": node})
        if len(anchor_targets) < 2:
            return line

        route_coords = [anchor_targets[0]["coord"]]
        for i in range(len(anchor_targets) - 1):
            start_target = anchor_targets[i]
            end_target = anchor_targets[i + 1]
            start_node = start_target.get("node")
            end_node = end_target.get("node")
            if start_node is None or end_node is None:
                if route_coords[-1] != end_target["coord"]:
                    route_coords.append(end_target["coord"])
                continue

            anchor_segment = LineString([start_node, end_node])
            path_line = find_best_path_in_network(
                anchor_segment,
                graph,
                snap_strategy=self.config.snap_strategy,
                tolerance=relevant_distance,
                angle_threshold_degrees=self.config.angle_threshold_degrees,
            )
            if path_line is not None and not path_line.is_empty:
                path_nodes = list(path_line.coords)
                route_coords.extend(path_nodes[1:])
                continue
            try:
                path_nodes = shortest_path(graph, start_node, end_node, weight="length")
            except (NoPath, NodeNotFound):
                if self.config.network_use_directed_graph:
                    # Do not introduce synthetic straight jumps between nodes when
                    # directed constraints prevent a valid path.
                    return line
                if route_coords[-1] != end_target["coord"]:
                    route_coords.append(end_target["coord"])
                continue
            route_coords.extend(path_nodes[1:])

        if len(route_coords) < 2:
            return line
        return LineString(route_coords)


class DirectedAnchorGeometryProcessor(AnchorGeometryProcessor):
    """
    Thin wrapper around AnchorGeometryProcessor with directed-graph mode enabled.

    This subclass keeps all anchor-routing and processing logic identical to
    `AnchorGeometryProcessor`, but forces `network_use_directed_graph=True`
    in its local config copy.
    """

    processor_id = ProcessorID.DIRECTED_ANCHOR

    def __init__(self, config: ProcessorConfig, feedback: Any = None):
        directed_config = replace(config, network_use_directed_graph=True)
        super().__init__(config=directed_config, feedback=feedback)


class AlignerGeometryProcessor(BaseProcessor):
    """
    Processor responsible for aligning thematic geometries to reference data.

    This class identifies the geometry type and delegates the alignment logic
    to specialized processors (Dieussaert or Network-based) while handling
    validation and edge cases like area limits and zero-distance processing.

    Attributes
    ----------
    processor_id : ProcessorID
        Unique identifier for the aligner processor.
    """

    processor_id = ProcessorID.ALIGNER

    def uses_reference_elements(self, geometry: BaseGeometry) -> bool:
        # Polygons go to the Dieussaert processor, which does not use them.
        return not isinstance(geometry, (Polygon, MultiPolygon))

    def preselect_reference_union(
        self, reference_data, geometry, max_relevant_distance, correction_distance
    ):
        # Polygons: as the Dieussaert processor; others: Network (polygonal).
        if isinstance(geometry, (Polygon, MultiPolygon)):
            return self._delegate(
                DieussaertGeometryProcessor
            ).preselect_reference_union(
                reference_data, geometry, max_relevant_distance, correction_distance
            )
        return self.local_polygonal_reference_union(
            reference_data,
            geometry,
            max_relevant_distance,
            correction_distance,
            self.config.buffer_multiplication_factor,
        )

    def process(
        self,
        *,
        correction_distance,
        reference_data,
        input_geometry: BaseGeometry,
        mitre_limit,
        relevant_distance: float = 1.0,
        **kwargs,
    ) -> ProcessResult:
        """
        Process and align a single geometry based on reference data.

        The method validates the input geometry, checks against area constraints,
        and selects the appropriate sub-processor (Dieussaert for polygons or
        Network for linear/complex structures).

        Parameters
        ----------
        correction_distance : float
            The maximum distance a vertex can be moved during alignment.
        reference_data : GeoDataFrame or list[BaseGeometry]
            The target geometries to which the input_geometry should align.
        input_geometry : BaseGeometry
            The geometry to be processed. Supports Polygon, MultiPolygon,
            and linear geometries.
        mitre_limit : float
            The limit used for miter joins to prevent sharp spikes in corners.
        relevant_distance : float, default 1.0
            The search radius used to find nearby reference geometries.
            If set to 0, no processing is performed.
        **kwargs : dict
            Additional keyword arguments passed to sub-processors.

        Returns
        -------
        ProcessResult
            An object containing the aligned geometry and processing metadata
            (e.g., remarks or error logs).

        Raises
        ------
        ValueError
            If the input_geometry is a GeometryCollection.
            If the input_geometry exceeds the configured area_limit.

        Notes
        -----
        The logic follows this decision flow:

        ```{mermaid}
        graph TD
              A[Start Process] --> B{GeometryCollection?}
              B -- Yes --> C[Raise ValueError]
              B -- No --> D{Polygon/MultiPolygon?}
              D -- No --> E[Network Processor]
              D -- Yes --> F{Area > Limit?}
              F -- Yes --> G[Raise ValueError]
              F -- No --> H{RD == 0?}
              H -- Yes --> I[Return Original]
              H -- No --> J[Dieussaert Processor]
              J -- Success --> K[Return Result]
              J -- Fail --> E
              E --> K
        ```
        """
        perf_collector = kwargs.get("perf_collector")
        t_total = time.perf_counter()
        processing_area = self._normalize_processing_area(kwargs.get("processing_area"))
        if processing_area is not None and not kwargs.get(
            "_processing_area_applied", False
        ):
            scoped_kwargs = dict(kwargs)
            scoped_kwargs["processing_area"] = None
            scoped_kwargs["_processing_area_applied"] = True
            return self._process_with_processing_area(
                input_geometry=input_geometry,
                processing_area=processing_area,
                reference_data=reference_data,
                relevant_distance=relevant_distance,
                mitre_limit=mitre_limit,
                correction_distance=correction_distance,
                scoped_processor=lambda scoped_geom: self.process(
                    correction_distance=correction_distance,
                    reference_data=reference_data,
                    input_geometry=scoped_geom,
                    mitre_limit=mitre_limit,
                    relevant_distance=relevant_distance,
                    **scoped_kwargs,
                ),
            )
        if isinstance(input_geometry, GeometryCollection):
            raise ValueError(
                "GeometryCollection as input is not supported. Please use the individual geometries from the GeometryCollection as input."
            )
        elif isinstance(input_geometry, (Polygon, MultiPolygon)):
            # Processing thematic polygons
            self.check_area_limit(input_geometry)
            self.logger.feedback_debug("process geometry")

            # For calculations with RD=0 the original input is returned
            if relevant_distance == 0:
                remark = ProcessRemark.RESULT_UNCHANGED
                self.logger.feedback_debug(remark)
                remarks = [remark]
                process_result = ProcessResult()
                process_result["result"] = input_geometry
                process_result["properties"] = {REMARK_FIELD_NAME: remarks}
                return union_process_result(process_result)

            try:
                processor = self._delegate(DieussaertGeometryProcessor)
                t_dieussaert = time.perf_counter()
                result = processor.process(
                    input_geometry=input_geometry,
                    reference_data=reference_data,
                    relevant_distance=relevant_distance,
                    mitre_limit=mitre_limit,
                    correction_distance=correction_distance,
                    **kwargs,
                )
                if perf_collector is not None:
                    perf_collector.add(
                        "processor.dispatch.dieussaert",
                        time.perf_counter() - t_dieussaert,
                    )
                    perf_collector.add(
                        "processor.dispatch.total", time.perf_counter() - t_total
                    )
                return result
            except ValueError as e:
                self.logger.feedback_debug(
                    f"Dieussaert processing failed with error: {str(e)}. Trying Network-based processing."
                )
        processor = self._delegate(NetworkGeometryProcessor)
        t_network = time.perf_counter()
        result = processor.process(
            input_geometry=input_geometry,
            reference_data=reference_data,
            relevant_distance=relevant_distance,
            mitre_limit=mitre_limit,
            correction_distance=correction_distance,
            **kwargs,
        )
        if perf_collector is not None:
            perf_collector.add(
                "processor.dispatch.network",
                time.perf_counter() - t_network,
            )
            perf_collector.add(
                "processor.dispatch.total", time.perf_counter() - t_total
            )
        return result


class TopologyProcessor(BaseProcessor):
    """
    Processor that aligns geometries while preserving topological relationships.

    Instead of processing features independently, the TopologyProcessor
    decomposes thematic data into unique 'arcs' (shared boundaries). Each arc
    is aligned once using network-based processing, ensuring that shared
    boundaries remain perfectly snapped together in the final output.

    Attributes
    ----------
    processor_id : ProcessorID
        The unique identifier for this processor (ProcessorID.TOPOLOGY).
    thematic_data : AlignerFeatureCollection, optional
        Cached reference to the full thematic dataset used for topology building.
    topo_thematic : dict, optional
        The generated TopoJSON-like structure of the thematic data.
    thematic_geometries_to_process : dict, optional
        Mapping of arc IDs to their respective LineString geometries.
    id_to_arcs : dict, optional
        Mapping of feature IDs to the list of arc IDs that form their boundary.
    wkb_to_id : dict, optional
        Reverse index mapping geometry WKB strings to feature IDs.
    """

    processor_id = ProcessorID.TOPOLOGY

    def __init__(self, config: ProcessorConfig, feedback: Any = None):
        """
        Initializes the TopologyProcessor with internal cache storage.
        """
        super().__init__(config, feedback)
        self.thematic_data = None
        self.topo_thematic = None
        self.thematic_geometries_to_process = None
        self.id_to_arcs = None
        self.wkb_to_id = None
        self.wkb_to_ids = None
        self._arc_result_cache = {}

    def process(
        self,
        *,
        input_geometry: BaseGeometry,
        reference_data: AlignerFeatureCollection,
        mitre_limit: float,
        correction_distance: float,
        relevant_distance: float,
        thematic_data: AlignerFeatureCollection,
        **kwargs: Any,
    ) -> ProcessResult:
        """
        Aligns a geometry by processing its topological arcs.

        This method identifies which unique arcs belong to the input geometry,
        aligns those arcs using the `NetworkGeometryProcessor`, and then
        reconstructs the final geometry.

        Parameters
        ----------
        input_geometry : BaseGeometry
            The specific thematic geometry to align.
        reference_data : AlignerFeatureCollection
            The reference dataset used for alignment.
        mitre_limit : float
            Mitre limit for buffering operations.
        correction_distance : float
            Distance used for cleaning and noise reduction.
        relevant_distance : float
            The maximum distance for alignment.
        thematic_data : AlignerFeatureCollection
            The full thematic collection required to build/query the topology.
        **kwargs : Any
            Additional arguments.

        Returns
        -------
        ProcessResult
            The reconstructed geometry where shared boundaries are consistently aligned.

        Notes
        -----
        The topological workflow ensures "gapless" alignment:



        ```{mermaid}
        graph TD
            In[Input Geometry] --> Cache{Cache Built?}
            Cache -- No --> Build[Build Topology: Extract Arcs]
            Build --> Cache
            Cache -- Yes --> Map[Map Geometry to Arc IDs]
            Map --> Loop[For each unique Arc]
            Loop --> Net[Align Arc via NetworkProcessor]
            Net --> Loop
            Loop --> Dissolve[Reconstruct Polygon from Aligned Arcs]
            Dissolve --> End[Final ProcessResult]
        ```
        """
        processing_area = self._normalize_processing_area(kwargs.get("processing_area"))
        if processing_area is not None and not kwargs.get(
            "_processing_area_applied", False
        ):
            scoped_kwargs = dict(kwargs)
            scoped_kwargs["processing_area"] = None
            scoped_kwargs["_processing_area_applied"] = True
            return self._process_with_processing_area(
                input_geometry=input_geometry,
                processing_area=processing_area,
                reference_data=reference_data,
                relevant_distance=relevant_distance,
                mitre_limit=mitre_limit,
                correction_distance=correction_distance,
                scoped_processor=lambda scoped_geom: self.process(
                    input_geometry=scoped_geom,
                    reference_data=reference_data,
                    mitre_limit=mitre_limit,
                    correction_distance=correction_distance,
                    relevant_distance=relevant_distance,
                    thematic_data=thematic_data,
                    **scoped_kwargs,
                ),
            )
        self.check_area_limit(input_geometry)
        self._build_topo_cache(thematic_data)

        # Identify the feature ID. Prefer explicit thematic_id from caller to
        # avoid ambiguity when multiple thematic features share identical WKB.
        id_thematic = kwargs.get("thematic_id")
        if id_thematic is None:
            candidates = self.wkb_to_ids.get(input_geometry.wkb, [])
            if len(candidates) == 1:
                id_thematic = candidates[0]
            elif len(candidates) > 1:
                raise ValueError(
                    "Ambiguous topology lookup: multiple thematic features share "
                    "the same geometry WKB. Provide thematic_id explicitly."
                )
            else:
                raise KeyError("Input geometry not found in thematic topology cache.")

        # Get all unique arcs that make up this feature
        arcs_to_process = flatten_iter(self.id_to_arcs[id_thematic])
        processor = self._delegate(NetworkGeometryProcessor)
        process_results = {}
        reference_signature = id(reference_data.features)
        config_signature = (config_fingerprint(self.config),)

        # Align each arc individually (shared arcs are processed once per batch)
        for key in arcs_to_process:
            key = abs(key)
            geometry = self.thematic_geometries_to_process[key]
            process_results[key] = {}
            cache_key = (
                key,
                float(relevant_distance),
                float(correction_distance),
                float(mitre_limit),
                reference_signature,
                config_signature,
            )
            cached_result = self._arc_result_cache.get(cache_key)
            if cached_result is None:
                cached_result = processor.process(
                    correction_distance=correction_distance,
                    mitre_limit=mitre_limit,
                    reference_data=reference_data,
                    input_geometry=geometry,
                    relevant_distance=relevant_distance,
                )
                self._arc_result_cache[cache_key] = cached_result
            process_results[key][relevant_distance] = cached_result

        # Reconstruct the original polygon structure using the new arc geometries
        return _dissolve_topo(
            id_thematic,
            process_results,
            input_geometry,
            self.thematic_geometries_to_process,
            self.topo_thematic,
            relevant_distance,
        )

    def _build_topo_cache(self, thematic_data: AlignerFeatureCollection):
        """
        Builds and caches the topological structure of the thematic data.

        This is an expensive operation performed only once per dataset change.
        It decomposes all features into a set of non-overlapping arcs.

        Parameters
        ----------
        thematic_data : AlignerFeatureCollection
            The dataset to analyze for shared boundaries.

        Notes
        -----
        The cache consists of:
        1. A TopoJSON-like structure (`topo_thematic`).
        2. A mapping of arc IDs to LineStrings (`thematic_geometries_to_process`).
        3. A reverse index for quick feature lookup.
        """
        if self.thematic_data is None or thematic_data != self.thematic_data:
            self.thematic_geometries_to_process, self.topo_thematic = _generate_topo(
                thematic_data
            )
            self.wkb_to_id = build_reverse_index_wkb(
                {key: feat.geometry for key, feat in thematic_data.features.items()}
            )
            wkb_to_ids = {}
            for key, feat in thematic_data.features.items():
                wkb_to_ids.setdefault(feat.geometry.wkb, []).append(key)
            self.wkb_to_ids = wkb_to_ids
            self.id_to_arcs = _topojson_id_to_arcs(self.topo_thematic)
            self.thematic_data = thematic_data
            self._arc_result_cache = {}

        return
