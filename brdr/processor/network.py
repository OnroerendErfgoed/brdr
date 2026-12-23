"""Network processor: aligns boundaries to the reference network."""

import time
from dataclasses import replace
from typing import Any

from shapely import GeometryCollection
from shapely import MultiPoint
from shapely import MultiPolygon
from shapely import Point
from shapely import Polygon
from shapely.geometry.base import BaseGeometry
from shapely.geometry.linestring import LineString
from shapely.ops import nearest_points

from brdr.configs import ProcessorConfig
from brdr.constants import REMARK_FIELD_NAME
from brdr.enums import OpenDomainStrategy
from brdr.enums import ProcessRemark
from brdr.enums import ProcessorID
from brdr.enums import SnapStrategy
from brdr.feature_data import AlignerFeatureCollection
from brdr.geometry.operations import buffer_pos
from brdr.geometry.validity import ensure_valid
from brdr.geometry.shapes import extract_points_lines_from_geometry
from brdr.geometry.operations import safe_difference
from brdr.geometry.operations import safe_intersection
from brdr.geometry.operations import safe_unary_union
from brdr.geometry.convert import to_multi
from brdr.graph_utils import build_custom_network
from brdr.graph_utils import find_best_path_in_network
from brdr.graph_utils import get_non_pseudo_coords
from brdr.processor.base import BaseProcessor
from brdr.processor.base import _difference_with_part_buffers
from brdr.processor.base import _context
from brdr.processor.base import _to_multi_network_fast
from brdr.typings import ProcessResult

# Lower bound (m) of the path-search corridor around a line, so a very small
# relevant distance still keeps the network nodes next to the line.
_MIN_CORRIDOR_DISTANCE = 2.0
# Budget of shortest-path searches for the candidate paths of one line (see
# `find_best_path_in_network`): short lines get all ``network_max_paths``
# candidates, long lines only the first few (closest) ones.
_MAX_SPUR_SEARCHES = 1000
# Step budget of the depth-first search that is tried before Yen's algorithm
# (see `find_best_path_in_network`): enough for a few-km line with a handful
# of alternative routes (a few thousand steps), small next to the cost of Yen
# on a meshed network, where the depth-first search does not finish.
_MAX_DFS_STEPS = 20_000


def _path_search_options(
    config: ProcessorConfig,
    relevant_distance: float,
    weight: str = "closeness",
    max_spur_searches: int | None = _MAX_SPUR_SEARCHES,
) -> dict:
    """
    The path-search arguments of `find_best_path_in_network` for a config,
    shared by the Network, DirectedNetwork and Anchor processors.

    The corridor is ``config.network_corridor_factor * relevant_distance``
    (at least `_MIN_CORRIDOR_DISTANCE`), None when the factor is None.
    ``max_paths`` is ``config.network_max_paths``; None means the depth-first
    search of brdr 0.19 (``weight``, ``max_spur_searches`` and
    ``max_dfs_steps`` then do not apply). The Network processors order the
    candidates by closeness to the line, with a spur-search budget; the
    Anchor processor by length, without budget (its paths run between nearby
    anchors).
    """
    factor = config.network_corridor_factor
    corridor = (
        None
        if factor is None
        else max(float(factor) * float(relevant_distance), _MIN_CORRIDOR_DISTANCE)
    )
    return {
        "corridor_distance": corridor,
        "max_paths": config.network_max_paths,
        "weight": weight,
        "max_spur_searches": max_spur_searches,
        "max_dfs_steps": _MAX_DFS_STEPS,
        "path_scoring": config.network_path_scoring,
    }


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

    def _process_core(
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
        reference_context = _context(kwargs)
        self.check_area_limit(input_geometry)
        input_geometry = to_multi(input_geometry)

        # Determine the search area for relevant network elements
        input_geometry_buffered = buffer_pos(
            input_geometry,
            relevant_distance * self.config.buffer_multiplication_factor,
        )

        reference_candidate_ids = self._candidate_ids(
            reference_context, reference_data, input_geometry_buffered
        )
        # Fetch linear/point elements from reference that fall within the buffer:
        # only from the nearby features, not from the complete reference layer.
        base_reference_elements = (
            reference_context.elements
            if reference_context.elements is not None
            else self.reference_elements_for_ids(
                reference_data, reference_candidate_ids
            )
        )
        reference_feature_records = None
        precomputed_ref_direction_index = None
        if self.config.network_use_directed_graph:
            if reference_context.candidates is None:
                # Build direction lookup from the full reference feature set used
                # by this processor call to avoid local-buffer direction mismatch
                # when routing reaches broader network parts.
                reference_candidate_ids = list(reference_data.features.keys())
            (
                reference_feature_records,
                precomputed_ref_direction_index,
            ) = self._directed_reference_index(reference_data, reference_candidate_ids)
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
            reference_union=reference_context.union,
        )
        has_polygonal_od = not polygonal_reference_union.is_empty

        geometry_to_process = input_geometry
        geometry_od_as_is = GeometryCollection()
        # Remarks about the open domain, added to the result remarks (#442).
        od_remarks = []
        all_excluded = False

        if has_polygonal_od:
            if self.config.od_strategy == OpenDomainStrategy.EXCLUDE:
                clipped = safe_intersection(input_geometry, polygonal_reference_union)
                geometry_to_process = (
                    clipped if clipped is not None else GeometryCollection()
                )
                if self._has_excluded_part(
                    input_geometry, polygonal_reference_union, correction_distance
                ):
                    # The result is empty (or smaller): tell why (#442).
                    od_remarks.append(ProcessRemark.OD_EXCLUDED_OUTSIDE_REFERENCE)
                    self.logger.feedback_warning(
                        ProcessRemark.OD_EXCLUDED_OUTSIDE_REFERENCE
                    )
                    all_excluded = geometry_to_process.is_empty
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
        # Remarks of the line-by-line alignment (e.g. a directed fallback).
        network_remarks = []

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
                    remarks=network_remarks,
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
                        remarks=network_remarks,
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
                    remarks=network_remarks,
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
        if network_remarks or od_remarks:
            properties = result.setdefault("properties", {})
            result_remarks = list(properties.get(REMARK_FIELD_NAME) or [])
            if all_excluded:
                # Nothing was left to align: the exclusion is the reason of the
                # empty result, not an invalid processing result.
                result_remarks = [
                    r
                    for r in result_remarks
                    if r != ProcessRemark.INVALID_EMPTY_RETURNED
                ]
            for remark in od_remarks + network_remarks:
                if remark not in result_remarks:
                    result_remarks.append(remark)
            properties[REMARK_FIELD_NAME] = result_remarks
        if perf_collector is not None:
            perf_collector.add(
                "processor.network.postprocess", time.perf_counter() - t_post
            )
            perf_collector.add("processor.network.total", time.perf_counter() - t_total)
        return result

    @staticmethod
    def _has_excluded_part(
        geometry: BaseGeometry,
        polygonal_reference_union: BaseGeometry,
        correction_distance: float,
    ) -> bool:
        """
        Whether (a part of) `geometry` lies outside the polygonal reference, so
        that `OpenDomainStrategy.EXCLUDE` drops it. Slivers of at most
        `correction_distance` (a vertex on the border) are not a part.
        """
        outside = safe_difference(geometry, polygonal_reference_union)
        if outside is None or outside.is_empty:
            return False
        if outside.geom_type in ("LineString", "MultiLineString"):
            return outside.length > correction_distance
        if outside.geom_type in ("Polygon", "MultiPolygon"):
            return outside.area > correction_distance**2
        return True

    def _process_by_network(
        self,
        geom_to_process,
        reference,
        reference_feature_records=None,
        precomputed_ref_direction_index=None,
        relevant_distance=1,
        correction_distance=0.01,
        close_output=False,
        remarks=None,
    ):
        geom_to_process_buffered = buffer_pos(geom_to_process, relevant_distance)
        reference_intersection_raw = safe_intersection(
            reference, geom_to_process_buffered
        )
        reference_intersection = _to_multi_network_fast(reference_intersection_raw)
        if reference_intersection.is_empty:
            return geom_to_process
        # The part of the line farther than relevant_distance from the
        # reference lines near it.
        thematic_difference_raw = _difference_with_part_buffers(
            geom_to_process, reference_intersection, relevant_distance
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
            if geom_processed is None:
                # No route, not even along the line (#404, #419): return the
                # line unchanged instead of dropping it.
                no_path_remark = (
                    ProcessRemark.NO_DIRECTED_PATH_ORIGINAL_RETURNED
                    if self.config.network_use_directed_graph
                    else ProcessRemark.NO_NETWORK_PATH_ORIGINAL_RETURNED
                )
                self.logger.feedback_warning(no_path_remark)
                if remarks is not None:
                    remarks.append(no_path_remark)
                geom_processed = geom_to_process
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
        """
        The path through the network that follows ``input_geometry`` best.

        In directed mode the graph has only reference and connector edges.
        Where the line is farther than ``relevant_distance`` from the
        reference, that graph has a gap, and when no directed path remains
        the search is repeated on a graph that also holds the parts of the
        line in those gaps, in the direction of the line (#404). None when
        there is no path in either graph.
        """
        path = self._find_network_path(
            input_geometry,
            reference,
            reference_feature_records,
            reference_intersection,
            thematic_difference,
            relevant_distance,
            correction_distance,
            precomputed_ref_direction_index,
        )
        if (
            path is None
            and self.config.network_use_directed_graph
            and not input_geometry.is_closed
            and not thematic_difference.is_empty
        ):
            path = self._find_network_path(
                input_geometry,
                reference,
                reference_feature_records,
                reference_intersection,
                thematic_difference,
                relevant_distance,
                correction_distance,
                precomputed_ref_direction_index,
                keep_theme_edges=True,
            )
        return path

    def _find_network_path(
        self,
        input_geometry,
        reference,
        reference_feature_records,
        reference_intersection,
        thematic_difference,
        relevant_distance,
        correction_distance,
        precomputed_ref_direction_index=None,
        keep_theme_edges=False,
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
            keep_theme_edges_when_directed=keep_theme_edges,
        )
        return find_best_path_in_network(
            input_geometry,
            graph,
            snap_strategy=self.config.snap_strategy,
            tolerance=relevant_distance,
            angle_threshold_degrees=self.config.angle_threshold_degrees,
            **_path_search_options(self.config, relevant_distance),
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
