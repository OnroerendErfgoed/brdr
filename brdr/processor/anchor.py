"""Anchor processor: aligns lines via anchor points on the reference network."""

from dataclasses import replace
from typing import Any

from shapely import GeometryCollection
from shapely import MultiLineString
from shapely import MultiPolygon
from shapely import Point
from shapely import Polygon
from shapely import get_parts
from shapely.geometry.base import BaseGeometry
from shapely.geometry.linestring import LineString

from brdr.configs import ProcessorConfig
from brdr.constants import REMARK_FIELD_NAME
from brdr.enums import ProcessRemark
from brdr.enums import ProcessorID
from brdr.feature_data import AlignerFeatureCollection
from brdr.geometry.snap import _angle_between_vectors_degrees
from brdr.geometry.operations import buffer_pos
from brdr.geometry.shapes import extract_points_lines_from_geometry
from brdr.geometry.operations import safe_intersection
from brdr.geometry.operations import safe_unary_union
from brdr.geometry.convert import to_multi
from brdr.graph_backend import Graph
from brdr.graph_backend import NoPath
from brdr.graph_backend import NodeNotFound
from brdr.graph_backend import new_graph
from brdr.graph_backend import shortest_path
from brdr.graph.edges import _add_reference_edge
from brdr.graph.snapping import _select_network_node_by_snap_strategy
from brdr.graph.paths import find_best_path_in_network
from brdr.graph.nodes import nearest_node
from brdr.processor.base import BaseProcessor
from brdr.processor.base import _context
from brdr.processor.network import NetworkGeometryProcessor
from brdr.processor.network import _path_search_options
from brdr.typings import ProcessResult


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

    An anchor is matched to a *vertex* of the reference lines within
    ``relevant_distance`` (not to the nearest point on a reference segment).
    Where the reference has no vertex within reach, for example on a centreline
    that only has vertices at its junctions, the anchors stay unmatched and the
    line is left largely unaligned; use ``NetworkGeometryProcessor`` there.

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
        self.check_area_limit(input_geometry)
        reference_context = _context(kwargs)
        reference_candidates = reference_context.candidates
        reference_elements_candidates = reference_context.elements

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
            reference_candidates = self._candidate_ids(
                reference_context, reference_data, routing_geom
            )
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
            reference_union=reference_context.union,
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
            (
                reference_feature_records,
                precomputed_ref_direction_index,
            ) = self._directed_reference_index(reference_data, reference_candidates)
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
        anchor_remarks: list[ProcessRemark] = []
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
                        remarks=anchor_remarks,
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
                            remarks=anchor_remarks,
                        )
                    )

        if not aligned_parts:
            geom_processed = GeometryCollection()
        elif len(aligned_parts) == 1:
            geom_processed = aligned_parts[0]
        else:
            geom_processed = safe_unary_union(aligned_parts)

        result = self._postprocess_preresult(
            geom_processed,
            input_multi,
            GeometryCollection(),
            GeometryCollection(),
            relevant_distance,
            polygonal_reference_union,
            mitre_limit,
            correction_distance,
        )
        if anchor_remarks:
            properties = result.setdefault("properties", {})
            result_remarks = list(properties.get(REMARK_FIELD_NAME) or [])
            for remark in anchor_remarks:
                if remark not in result_remarks:
                    result_remarks.append(remark)
            properties[REMARK_FIELD_NAME] = result_remarks
        return result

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
        remarks: list[ProcessRemark] | None = None,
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
        if remarks is not None and any(t["node"] is None for t in anchor_targets):
            # The original points of the unmatched anchors stay in the result.
            remarks.append(ProcessRemark.ANCHOR_UNMATCHED_ORIGINAL_KEPT)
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
                # Only the network nodes within the corridor around the
                # straight segment between the anchors
                # (``network_corridor_factor``), and at most
                # ``network_max_paths`` simple paths through it, shortest first.
                **_path_search_options(
                    self.config,
                    relevant_distance,
                    weight="length",
                    max_spur_searches=None,
                ),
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
                    if remarks is not None:
                        remarks.append(ProcessRemark.NO_DIRECTED_PATH_ORIGINAL_RETURNED)
                        self.logger.feedback_warning(
                            ProcessRemark.NO_DIRECTED_PATH_ORIGINAL_RETURNED
                        )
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
