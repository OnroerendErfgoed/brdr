"""Node and coordinate helpers, and pseudo-node insertion and removal."""

from itertools import combinations

import numpy as np
from shapely import get_coordinates
from shapely import points as shapely_points
from shapely import get_parts
from shapely import shortest_line as shapely_shortest_line
from shapely import get_point as shapely_get_point
from shapely import multipoints as shapely_multipoints
from shapely.errors import GeometryTypeError
from shapely.geometry import (
    LinearRing,
    LineString,
    MultiLineString,
    MultiPoint,
    Point,
)
from shapely.ops import nearest_points, split

from brdr.constants import DEFAULT_ANGLE_THRESHOLD_DEGREES
from brdr.graph_backend import (
    Graph,
)
from brdr.geometry.snap import _angle_between_vectors_degrees, _point_distance
from brdr.geometry.operations import safe_unary_union
from brdr.geometry.convert import to_multi
from brdr.graph.edges import (
    _add_edge_auto,
    _degree_graph,
    _has_edge_any_direction,
    _is_directed_graph,
    _remove_edge_auto,
)


def _is_angle_graph_node(
    graph, node_id, angle_threshold_degrees=DEFAULT_ANGLE_THRESHOLD_DEGREES
):
    if _is_directed_graph(graph):
        neighbors = list(
            set(graph.predecessors(node_id)).union(set(graph.successors(node_id)))
        )
    else:
        neighbors = list(graph.neighbors(node_id))
    if len(neighbors) < 2:
        return False
    center = np.array([float(node_id[0]), float(node_id[1])], dtype=float)
    vectors = []
    for nb in neighbors:
        vec = np.array([float(nb[0]), float(nb[1])], dtype=float) - center
        norm = np.linalg.norm(vec)
        if norm > 0:
            vectors.append(vec / norm)
    if len(vectors) < 2:
        return False
    min_angle = 180.0
    for i in range(len(vectors)):
        for j in range(i + 1, len(vectors)):
            angle = _angle_between_vectors_degrees(vectors[i], vectors[j])
            if angle < min_angle:
                min_angle = angle
    return min_angle <= angle_threshold_degrees


def nearest_node(point, nodes):
    return min(nodes, key=lambda n: Point(n).distance(point))


def get_pseudo_coords(geom1, geom2):
    coords1 = get_coordinates(geom1)
    coords2 = get_coordinates(geom2)
    set1 = set(map(tuple, coords1))
    set2 = set(map(tuple, coords2))
    return set1 - set2


def get_end_coords(geom1, geom2=None):
    geom1 = to_multi(geom1, geomtype=None)
    end_coords = set()

    if isinstance(geom1, (LineString, MultiLineString)):
        # First and last coordinate of every (non-empty) line, in bulk.
        lines = [line for line in get_parts(geom1) if not line.is_empty]
        if lines:
            starts = get_coordinates(shapely_get_point(lines, 0))
            ends = get_coordinates(shapely_get_point(lines, -1))
            end_coords.update(map(tuple, starts.tolist()))
            end_coords.update(map(tuple, ends.tolist()))

    if geom2 is None:
        return end_coords

    coords2 = get_coordinates(geom2)
    set2 = set(map(tuple, coords2))
    return end_coords.intersection(set2)


def get_thematic_points(input_geometry, reference_intersection):
    geom_to_process_line = input_geometry
    if isinstance(geom_to_process_line, LinearRing):
        geom_to_process_line = LineString(geom_to_process_line.coords)
    geom_to_process_segmentized = geom_to_process_line
    splitter = safe_unary_union(reference_intersection)
    try:
        geom_to_process_splitted = split(geom_to_process_segmentized, splitter)
    except (GeometryTypeError, ValueError):
        geom_to_process_splitted = geom_to_process_segmentized
    return shapely_multipoints(get_coordinates(geom_to_process_splitted))


def _add_pseudonode(G: Graph, p_coord, u, v, tag_point, tag_line):
    has_uv = G.has_edge(u, v)
    has_vu = _is_directed_graph(G) and G.has_edge(v, u)
    _remove_edge_auto(G, u, v)
    G.add_node(p_coord, tag=tag_point)
    if not _is_directed_graph(G):
        geom = LineString([u, p_coord])
        _add_edge_auto(G, u, p_coord, tag=tag_line, geometry=geom, length=geom.length)
        geom = LineString([p_coord, v])
        _add_edge_auto(G, p_coord, v, tag=tag_line, geometry=geom, length=geom.length)
        return
    if has_uv:
        geom = LineString([u, p_coord])
        _add_edge_auto(
            G,
            u,
            p_coord,
            bidirectional_for_directed=False,
            tag=tag_line,
            geometry=geom,
            length=geom.length,
        )
        geom = LineString([p_coord, v])
        _add_edge_auto(
            G,
            p_coord,
            v,
            bidirectional_for_directed=False,
            tag=tag_line,
            geometry=geom,
            length=geom.length,
        )
    if has_vu:
        geom = LineString([v, p_coord])
        _add_edge_auto(
            G,
            v,
            p_coord,
            bidirectional_for_directed=False,
            tag=tag_line,
            geometry=geom,
            length=geom.length,
        )
        geom = LineString([p_coord, u])
        _add_edge_auto(
            G,
            p_coord,
            u,
            bidirectional_for_directed=False,
            tag=tag_line,
            geometry=geom,
            length=geom.length,
        )


def find_closest_in_subset(target_point, edge_list):
    best_edge = None
    best_distance = float("inf")
    for edge in edge_list:
        _, _, data = edge
        geom = data.get("geometry") if data else None
        if geom is None:
            continue
        distance = float(target_point.distance(geom))
        if distance < best_distance:
            best_distance = distance
            best_edge = edge
    if best_edge is None:
        return None
    return best_edge


def add_pseudonodes_to_ref_line(
    G,
    edge_mapping_ref_lines,
    ref_multiline,
    relevant_distance: float,
    snap_dist: float,
    srtree_ref_lines,
    theme_points: MultiPoint,
):
    if ref_multiline is None or ref_multiline.is_empty:
        return G
    coords = get_coordinates(theme_points)
    if len(coords) == 0:
        return G
    points = shapely_points(coords)
    # The tree holds the original reference segments and does not change:
    # one bulk query gives the same nearest segment as one query per point.
    nearest_indices = srtree_ref_lines.nearest(points)
    # The nearest point on that segment, in bulk (`nearest_points` is the
    # second point of `shortest_line`); used while the segment is still in
    # the graph unchanged, i.e. not split by an earlier pseudonode.
    nearest_segments = srtree_ref_lines.geometries.take(nearest_indices)
    projections = get_coordinates(
        shapely_get_point(shapely_shortest_line(points, nearest_segments), 1)
    ).tolist()
    for point, (px, py), nearest_idx, segment, projection in zip(
        points, coords.tolist(), nearest_indices, nearest_segments, projections
    ):
        point_coord = (px, py)
        if G.has_node(point_coord):
            continue
        u, v = edge_mapping_ref_lines[nearest_idx]

        edge_data = G.get_edge_data(u, v)
        if edge_data is None:
            # The segment was split by an earlier pseudonode.
            edge_list = list(G.edges(u, data=True)) + list(G.edges(v, data=True))
            closest_edge = find_closest_in_subset(point, edge_list)
            if closest_edge is None:
                continue
            u, v, edge_data = closest_edge
        line = edge_data["geometry"]
        if line is segment:
            p2x, p2y = projection
        else:
            # The nearest point of a Point is the point itself (p1 == point).
            p2x, p2y = nearest_points(point, line)[1].coords[0]
        p1x, p1y = px, py
        # Point distances as GEOS computes them, without Point objects.
        dist_to_u = _point_distance(p2x, p2y, u[0], u[1])
        dist_to_v = _point_distance(p2x, p2y, v[0], v[1])
        projection_dist = _point_distance(p1x, p1y, p2x, p2y)
        if dist_to_u > snap_dist and dist_to_v > snap_dist:
            if projection_dist <= 1e-7:
                _add_pseudonode(
                    G,
                    (p2x, p2y),
                    u,
                    v,
                    tag_point="pseudo_ref_vertex_1",
                    tag_line="ref_lines",
                )
            elif projection_dist <= relevant_distance:
                _add_pseudonode(
                    G,
                    (p2x, p2y),
                    u,
                    v,
                    tag_point="pseudo_ref_vertex_2",
                    tag_line="ref_lines",
                )
        elif dist_to_u <= snap_dist and G.nodes[u]["tag"] == "pseudo_ref_vertex":
            G.nodes[u]["tag"] = "pseudo_ref_vertex_3"
        elif dist_to_v <= snap_dist and G.nodes[v]["tag"] == "pseudo_ref_vertex":
            G.nodes[v]["tag"] = "pseudo_ref_vertex_3"
    return G


def remove_pseudonodes(G, tag, target_degrees=(2,)):
    degree_graph = _degree_graph(G)
    nodes_to_remove = [
        n
        for n, d in G.nodes(data=True)
        if d.get("tag") == tag and degree_graph.degree(n) in target_degrees
    ]

    for node in nodes_to_remove:
        if _is_directed_graph(G):
            neighbors = sorted(set(G.predecessors(node)).union(set(G.successors(node))))
        else:
            neighbors = list(G.neighbors(node))
        for u, v in combinations(neighbors, 2):
            if not _has_edge_any_direction(G, u, v):
                pos_u = Point(u)
                pos_v = Point(v)
                new_line = LineString([pos_u, pos_v])
                _add_edge_auto(
                    G,
                    u,
                    v,
                    tag="connection_" + tag + "_removed",
                    geometry=new_line,
                    length=new_line.length,
                )
        G.remove_node(node)
    return G


def get_non_pseudo_coords(geom1, geom2):
    coords1 = get_coordinates(geom1)
    coords2 = get_coordinates(geom2)
    # (Tuples are 'hashable', NumPy arrays not)
    set1 = set(map(tuple, coords1))
    set2 = set(map(tuple, coords2))
    pseudo = set1 - set2
    return set1 - pseudo
