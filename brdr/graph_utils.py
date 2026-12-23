from itertools import combinations
from math import inf

import numpy as np
from shapely import STRtree, get_coordinates, polygonize, unary_union
from shapely import linestrings as shapely_linestrings
from shapely import length as shapely_length
from shapely import points as shapely_points
from shapely import get_parts
from shapely import crosses as shapely_crosses
from shapely import distance as shapely_distance
from shapely import dwithin as shapely_dwithin
from shapely import line_locate_point as shapely_line_locate_point
from shapely import shortest_line as shapely_shortest_line
from shapely import get_point as shapely_get_point
from shapely import multipoints as shapely_multipoints
from shapely.errors import GeometryTypeError
from shapely.geometry import (
    GeometryCollection,
    LinearRing,
    LineString,
    MultiLineString,
    MultiPoint,
    MultiPolygon,
    Point,
    Polygon,
)
from shapely.ops import nearest_points, split

from brdr.constants import DEFAULT_ANGLE_THRESHOLD_DEGREES
from brdr.logger import get_logger
from brdr.path_scoring import get_path_scorer
from brdr.enums import SnapStrategy
from brdr.graph_backend import (
    DEFAULT_BACKEND,
    BackendGraph,
    Graph,
    GraphError,
    NoPath,
    NodeNotFound,
    all_simple_paths,
    all_simple_paths_within_budget,
    backend_name,
    connected_components,
    has_path,
    is_forest,
    new_graph,
    relabel_nodes,
    selfloop_edges,
    shortest_path,
    shortest_path_length,
    shortest_simple_paths,
    single_source_dijkstra_path_length,
    single_source_shortest_paths,
    weakly_connected_components,
)
from brdr.geometry.snap import _angle_between_vectors_degrees, _point_distance
from brdr.geometry.shapes import (
    multilinestring_multipoint_from_reference_intersection,
    total_vertex_distance,
)
from brdr.geometry.operations import safe_unary_union
from brdr.geometry.convert import to_multi

log = get_logger(__name__)


def _node_points(nodes):
    """Point objects for node ids (coordinate tuples), created in bulk."""
    if not nodes:
        return []
    return list(shapely_points(np.asarray(nodes, dtype=float)))


def _is_directed_graph(G):
    if isinstance(G, BackendGraph):
        return G.directed
    return hasattr(G, "is_directed") and G.is_directed()


def _degree_graph(G):
    """
    A graph with the undirected degrees of ``G``, for reading degrees only.

    For a directed graph this is an undirected *view* (same nodes in the same
    order, same degrees as ``G.to_undirected()``) instead of a copy: the copy
    deep-copies every edge's data, including its LineString.
    """
    if not _is_directed_graph(G):
        return G
    graph = G.unwrap() if isinstance(G, BackendGraph) else G
    return graph.to_undirected(as_view=True)


def _has_edge_any_direction(G, u, v):
    return G.has_edge(u, v) or (_is_directed_graph(G) and G.has_edge(v, u))


def _add_edge_auto(G, u, v, bidirectional_for_directed=True, **attrs):
    G.add_edge(u, v, **attrs)
    if _is_directed_graph(G) and bidirectional_for_directed and u != v:
        reverse_attrs = attrs.copy()
        geom = reverse_attrs.get("geometry")
        if isinstance(geom, LineString):
            reverse_attrs["geometry"] = LineString(list(geom.coords)[::-1])
        G.add_edge(v, u, **reverse_attrs)


def _remove_edge_auto(G, u, v):
    if G.has_edge(u, v):
        G.remove_edge(u, v)
    if _is_directed_graph(G) and G.has_edge(v, u):
        G.remove_edge(v, u)


def _iter_line_geometries(geometry):
    if geometry is None or geometry.is_empty:
        return
    if isinstance(geometry, LineString):
        yield geometry
    elif isinstance(geometry, MultiLineString):
        for line in geometry.geoms:
            yield line
    elif isinstance(geometry, Polygon):
        yield LineString(geometry.exterior.coords)
        for ring in geometry.interiors:
            yield LineString(ring.coords)
    elif isinstance(geometry, MultiPolygon):
        for poly in geometry.geoms:
            yield LineString(poly.exterior.coords)
            for ring in poly.interiors:
                yield LineString(ring.coords)
    elif isinstance(geometry, GeometryCollection):
        for geom in geometry.geoms:
            yield from _iter_line_geometries(geom)


def _normalize_oneway_value(value):
    if value is None:
        return ""
    if isinstance(value, bool):
        return "yes" if value else "no"
    return str(value).strip().lower()


def _classify_oneway(
    properties, oneway_field, oneway_forward_values, oneway_reverse_values
):
    value = _normalize_oneway_value((properties or {}).get(oneway_field))
    if value in {v.lower() for v in oneway_forward_values}:
        return "forward"
    if value in {v.lower() for v in oneway_reverse_values}:
        return "reverse"
    return "both"


def _build_reference_segment_index(
    reference_feature_records,
    oneway_field,
    oneway_forward_values,
    oneway_reverse_values,
):
    segment_geoms = []
    segment_meta = []
    for record in reference_feature_records or []:
        geometry = record.get("geometry")
        properties = record.get("properties") or {}
        oneway_mode = _classify_oneway(
            properties,
            oneway_field,
            oneway_forward_values,
            oneway_reverse_values,
        )
        for line in _iter_line_geometries(geometry):
            coords = list(line.coords)
            for i in range(len(coords) - 1):
                a = coords[i]
                b = coords[i + 1]
                seg = LineString([a, b])
                if seg.length <= 0:
                    continue
                segment_geoms.append(seg)
                segment_meta.append({"a": a, "b": b, "oneway_mode": oneway_mode})
    if not segment_geoms:
        return None
    return STRtree(segment_geoms), segment_meta


def _ref_edge_direction_from_index(u, v, direction_index):
    if direction_index is None:
        return "both"
    tree, meta = direction_index
    midpoint = LineString([u, v]).interpolate(0.5, normalized=True)
    idx = tree.nearest(midpoint)
    if idx is None:
        return "both"
    matched = meta[int(idx)]
    mode = matched["oneway_mode"]
    if mode == "both":
        return "both"
    source_vec = np.array(
        [matched["b"][0] - matched["a"][0], matched["b"][1] - matched["a"][1]],
        dtype=float,
    )
    target_vec = np.array([v[0] - u[0], v[1] - u[1]], dtype=float)
    if np.linalg.norm(source_vec) == 0 or np.linalg.norm(target_vec) == 0:
        return "both"
    same_dir = float(np.dot(source_vec, target_vec)) >= 0.0
    if mode == "forward":
        return "uv" if same_dir else "vu"
    if mode == "reverse":
        return "vu" if same_dir else "uv"
    return "both"


def _add_reference_edge(G, u, v, direction_index=None, **attrs):
    if not _is_directed_graph(G):
        G.add_edge(u, v, **attrs)
        return
    direction = _ref_edge_direction_from_index(u, v, direction_index)
    if direction == "uv":
        _add_edge_auto(G, u, v, bidirectional_for_directed=False, **attrs)
    elif direction == "vu":
        _add_edge_auto(G, v, u, bidirectional_for_directed=False, **attrs)
    else:
        _add_edge_auto(G, u, v, bidirectional_for_directed=True, **attrs)


def _apply_directed_connector_penalty(G, penalty_factor):
    if not _is_directed_graph(G) or penalty_factor <= 1:
        return
    connector_tags = {
        "gap_closure",
        "interconnect_lines",
        "component_interconnect",
        "connect_unconnected",
        "connection_pseudo_ref_vertex_removed",
        "connection_pseudo_theme_vertex_removed",
    }
    for _, _, data in G.edges(data=True):
        if data.get("tag") in connector_tags and "length" in data:
            try:
                data["length"] = float(data["length"]) * float(penalty_factor)
            except (TypeError, ValueError):
                continue


# Edges along the thematic line itself (the parts farther than the relevant
# distance from the reference), as opposed to reference and connector edges.
_THEME_EDGE_TAGS = frozenset({"theme_lines", "connection_pseudo_theme_vertex_removed"})


def _strip_theme_edges_for_directed_routing(G):
    if not _is_directed_graph(G):
        return G
    edges_to_remove = [
        (u, v) for u, v, d in G.edges(data=True) if d.get("tag") in _THEME_EDGE_TAGS
    ]
    if edges_to_remove:
        G.remove_edges_from(edges_to_remove)
    return G


def _orient_theme_edges_along_line(G, line, tolerance=0.01):
    """
    Keep the theme edges of a directed graph only to bridge gaps along ``line``.

    A theme edge is added in both directions; this removes the direction that
    goes back along ``line`` (the end node lies before the start node on
    ``line``), so a directed route can bridge a gap in the reference network
    along the thematic line, but never backwards. Edges whose nodes project
    onto the same point of ``line`` keep both directions. Theme edges whose
    midpoint lies within ``tolerance`` of a reference edge are removed: they
    would let a route travel that reference line against its oneway
    direction.
    """
    if not _is_directed_graph(G):
        return G
    edges = []
    reference_geoms = []
    for u, v, d in G.edges(data=True):
        tag = d.get("tag")
        if tag in _THEME_EDGE_TAGS:
            edges.append((u, v))
        elif tag == "ref_lines":
            reference_geoms.append(d.get("geometry") or LineString([u, v]))
    if not edges:
        return G
    starts = np.asarray([u for u, _ in edges], dtype=float)
    ends = np.asarray([v for _, v in edges], dtype=float)
    start_positions = shapely_line_locate_point(line, shapely_points(starts))
    end_positions = shapely_line_locate_point(line, shapely_points(ends))
    remove = end_positions < start_positions
    if reference_geoms:
        tree = STRtree(reference_geoms)
        midpoint_idx, _ = tree.query(
            shapely_points((starts + ends) / 2.0),
            predicate="dwithin",
            distance=tolerance,
        )
        remove[midpoint_idx] = True
    to_remove = [edge for edge, r in zip(edges, remove) if r]
    if to_remove:
        G.remove_edges_from(to_remove)
    return G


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


def _multilinestring_to_edges(
    G,
    multilinestring,
    node_tag,
    edge_tag,
    pseudo_coords,
    pseudonode_tag,
    end_coords=None,
    endnode_tag=None,
    ref_direction_index=None,
):
    multilinestring = to_multi(multilinestring)
    if not isinstance(multilinestring, MultiLineString):
        return None, None

    edge_mapping = []
    end_coords = set(end_coords or [])

    # All segments (u, v) of all lines, created in bulk: one LineString and
    # one length per segment, as before, without a shapely call per segment.
    segments = []
    for line in multilinestring.geoms:
        coords = get_coordinates(line)
        if len(coords) >= 2:
            segments.append(np.stack([coords[:-1], coords[1:]], axis=1))
    if segments:
        segment_coords = np.concatenate(segments)
        geoms_for_tree = shapely_linestrings(segment_coords)
        lengths = shapely_length(geoms_for_tree).tolist()
        segment_list = segment_coords.tolist()
    else:
        geoms_for_tree, lengths, segment_list = [], [], []

    for (u, v), geom, length in zip(segment_list, geoms_for_tree, lengths):
        u = tuple(u)
        v = tuple(v)
        if edge_tag == "ref_lines":
            _add_reference_edge(
                G,
                u,
                v,
                direction_index=ref_direction_index,
                tag=edge_tag,
                geometry=geom,
                length=length,
            )
        else:
            _add_edge_auto(G, u, v, tag=edge_tag, geometry=geom, length=length)
        if u not in pseudo_coords:
            G.nodes[u]["tag"] = node_tag
        else:
            G.nodes[u]["tag"] = pseudonode_tag
        if v not in pseudo_coords:
            G.nodes[v]["tag"] = node_tag
        else:
            G.nodes[v]["tag"] = pseudonode_tag
        if endnode_tag:
            if u in end_coords:
                G.nodes[u][endnode_tag] = True
            if v in end_coords:
                G.nodes[v][endnode_tag] = True
        edge_mapping.append((u, v))
    tree = STRtree(geoms_for_tree)
    return tree, edge_mapping


def connect_network_gaps(G, snap_dist=0.001, gap_dist=0.1, merge_nodes=False):
    all_nodes = list(G.nodes())
    if not all_nodes:
        return G

    all_points = _node_points(all_nodes)
    global_tree = STRtree(all_points)
    nodes_to_relabel = {}
    degree_graph = _degree_graph(G)
    endpoints = [n for n, deg in degree_graph.degree() if deg <= 1]

    for ep in endpoints:
        ep_pt = Point(ep)
        indices = global_tree.query(ep_pt, predicate="dwithin", distance=gap_dist)

        for idx in indices:
            candidate = all_nodes[idx]
            if ep == candidate:
                continue

            dist = ep_pt.distance(all_points[idx])

            if merge_nodes and dist <= snap_dist:
                nodes_to_relabel[ep] = candidate
                break
            else:
                if ep != candidate and not _has_edge_any_direction(G, ep, candidate):
                    geom = LineString([ep, candidate])
                    _add_edge_auto(
                        G,
                        ep,
                        candidate,
                        tag="gap_closure",
                        geometry=geom,
                        length=geom.length,
                    )
                break

    if merge_nodes and nodes_to_relabel:
        relabel_nodes(G, nodes_to_relabel, copy=False)
        loops = list(selfloop_edges(G))
        G.remove_edges_from(loops)
        if loops:
            log.debug(f"Cleaned: {len(loops)} self-loops removed after merging.")
    return G


def connect_theme_and_reference(G, gap_dist=0.1, interconnect_dist=1.5):
    theme_edges = [
        (u, v) for u, v, d in G.edges(data=True) if d.get("tag") == "theme_lines"
    ]
    if not theme_edges:
        return G
    theme_sub = G.edge_subgraph(theme_edges)
    degree_graph = _degree_graph(theme_sub)
    theme_endpoints = [n for n, deg in degree_graph.degree() if deg == 1]
    if not theme_endpoints:
        return G
    ref_node_ids = {
        node
        for u, v, d in G.edges(data=True)
        if d.get("tag") in ("ref_lines", "ref_points_connection")
        for node in (u, v)
    }
    extra_ref_nodes = [u for u, d in G.nodes(data=True) if d.get("tag") == "ref_points"]
    ref_node_ids.update(extra_ref_nodes)
    ref_sub_graph = new_graph(backend=backend_name(G))
    if ref_node_ids:
        ref_sub_graph.add_nodes_from((n, G.nodes[n]) for n in ref_node_ids if n in G)
    else:
        return G
    nodes = list(ref_sub_graph.nodes())
    all_pts = _node_points(nodes)
    all_tree = STRtree(all_pts)

    for tep in theme_endpoints:
        tep_pt = Point(tep)
        n_idx = all_tree.nearest(tep_pt)
        if n_idx is None:
            continue
        target_coord = nodes[n_idx]
        dist = tep_pt.distance(all_pts[n_idx])
        if tep != target_coord and gap_dist < dist <= interconnect_dist:
            if not _has_edge_any_direction(G, tep, target_coord):
                geom = LineString([tep, target_coord])
                _add_edge_auto(
                    G,
                    tep,
                    target_coord,
                    tag="interconnect_lines",
                    geometry=geom,
                    length=geom.length,
                )
    return G


def connect_network_components(
    G, interconnect_dist=2.0, edge_tags=("theme_lines", "ref_lines")
):
    if _is_directed_graph(G):
        components = list(weakly_connected_components(G))
    else:
        components = list(connected_components(G))
    if len(components) <= 1:
        return G

    allowed_nodes = set()
    for u, v, d in G.edges(data=True):
        if d.get("tag") in edge_tags:
            allowed_nodes.add(u)
            allowed_nodes.add(v)

    component_data = []
    for i, comp in enumerate(components):
        ref_in_comp = [n for n in comp if n in allowed_nodes]
        if ref_in_comp:
            comp_points = _node_points(ref_in_comp)
            component_data.append(
                {
                    "id": i,
                    "nodes": ref_in_comp,
                    "points": comp_points,
                    "tree": STRtree(comp_points),
                }
            )

    for i in range(len(component_data)):
        comp_a = component_data[i]
        if not comp_a["points"]:
            continue
        best_dist = float("inf")
        best_connection = None

        for j in range(len(component_data)):
            if i == j:
                continue
            comp_b = component_data[j]
            for idx_a, pt_a in enumerate(comp_a["points"]):
                idx_b = comp_b["tree"].nearest(pt_a)
                pt_b = comp_b["points"][idx_b]
                dist = pt_a.distance(pt_b)
                if dist < best_dist and dist <= interconnect_dist:
                    best_dist = dist
                    best_connection = (comp_a["nodes"][idx_a], comp_b["nodes"][idx_b])
                    if best_dist == 0:
                        break
            if best_dist == 0:
                break

        if best_connection:
            u, v = best_connection
            if not _has_edge_any_direction(G, u, v):
                geom = LineString([u, v])
                _add_edge_auto(
                    G,
                    u,
                    v,
                    tag="component_interconnect",
                    geometry=geom,
                    length=geom.length,
                )
                log.debug(
                    f"Component {i} connected to another component (distance: {best_dist:.3f})"
                )
    return G


def connect_unconnected_greedy(G, max_spatial_dist=50, detour_ratio=3.0):
    degree_graph = _degree_graph(G)
    dead_ends = [n for n, d in degree_graph.degree() if d == 1]
    if not dead_ends:
        return G

    dead_end_set = set(dead_ends)
    target_edges = []
    for u, v, data in G.edges(data=True):
        if "geometry" in data:
            if u in dead_end_set or v in dead_end_set:
                target_edges.append((u, v, data["geometry"]))
    if not target_edges:
        return G

    target_edge_geoms = [geom for _, _, geom in target_edges]
    target_edge_tree = STRtree(target_edge_geoms)
    dead_end_point_cache = {node_id: Point(node_id) for node_id in dead_ends}

    all_candidates = []
    for node_id in dead_ends:
        node_point = dead_end_point_cache[node_id]
        candidate_indices = target_edge_tree.query(
            node_point, predicate="dwithin", distance=max_spatial_dist
        )
        for idx in candidate_indices:
            u, v, edge_geom = target_edges[int(idx)]
            if node_id == u or node_id == v:
                continue
            p1, p2 = nearest_points(node_point, edge_geom)
            spatial_dist = p1.distance(p2)
            if spatial_dist < max_spatial_dist:
                all_candidates.append(
                    {
                        "from_node": node_id,
                        "to_edge": (u, v),
                        "projection_point": p2,
                        "spatial_dist": spatial_dist,
                    }
                )

    all_candidates.sort(key=lambda x: x["spatial_dist"])
    network_distance_cache = {}
    for link in all_candidates:
        u, v = link["to_edge"]
        dead_end_node = link["from_node"]
        proj_p = link["projection_point"]
        spatial_dist = link["spatial_dist"]
        try:
            cache_key = (dead_end_node, u)
            if cache_key not in network_distance_cache:
                network_distance_cache[cache_key] = shortest_path_length(
                    G, source=dead_end_node, target=u, weight="length"
                )
            current_network_dist = network_distance_cache[cache_key]
        except NoPath:
            current_network_dist = float("inf")

        if current_network_dist / spatial_dist > detour_ratio:
            pseudo_node_id = proj_p.coords[0]
            G.add_node(pseudo_node_id, tag="pseudo_connect_vertex")
            if _has_edge_any_direction(G, u, v):
                _remove_edge_auto(G, u, v)
                line_up = LineString([u, pseudo_node_id])
                _add_edge_auto(
                    G, u, pseudo_node_id, geometry=line_up, length=line_up.length
                )
                line_pv = LineString([pseudo_node_id, v])
                _add_edge_auto(
                    G, pseudo_node_id, v, geometry=line_pv, length=line_pv.length
                )
            else:
                continue
            line_connect = LineString([dead_end_node, pseudo_node_id])
            _add_edge_auto(
                G,
                dead_end_node,
                pseudo_node_id,
                geometry=line_connect,
                length=line_connect.length,
                tag="connect_unconnected",
            )
    return G


def connect_ref_points_to_nearest(G, ref_points, k_neighbors=2):
    if not ref_points or ref_points.is_empty:
        return G
    tag = "ref_points"
    for pt in ref_points.geoms:
        p_coord = pt.coords[0]
        if p_coord not in G:
            G.add_node(p_coord, tag=tag)
        else:
            G.nodes[p_coord].update({"tag": tag})

    ref_nodes = [n for n, d in G.nodes(data=True) if d.get("tag") == tag]
    if len(ref_nodes) <= 1:
        return G

    coords = np.array(ref_nodes, dtype=float)
    n = len(ref_nodes)
    k = min(k_neighbors, len(ref_nodes) - 1)
    if k <= 0:
        return G

    max_matrix_nodes = 4000
    if n <= max_matrix_nodes:
        sq_norms = np.einsum("ij,ij->i", coords, coords)
        d2_matrix = sq_norms[:, None] + sq_norms[None, :] - 2.0 * coords.dot(coords.T)
        np.fill_diagonal(d2_matrix, np.inf)

        for i, u in enumerate(ref_nodes):
            d2 = d2_matrix[i]
            nearest_idx = np.argpartition(d2, k)[:k]
            nearest_idx = nearest_idx[np.argsort(d2[nearest_idx])]
            for j in nearest_idx:
                v = ref_nodes[int(j)]
                if not _has_edge_any_direction(G, u, v):
                    geom = LineString([Point(u), Point(v)])
                    _add_edge_auto(
                        G,
                        u,
                        v,
                        tag="ref_points_connection",
                        geometry=geom,
                        length=geom.length,
                    )
    else:
        for i, u in enumerate(ref_nodes):
            diff = coords - coords[i]
            d2 = diff[:, 0] ** 2 + diff[:, 1] ** 2
            d2[i] = np.inf
            nearest_idx = np.argpartition(d2, k)[:k]
            nearest_idx = nearest_idx[np.argsort(d2[nearest_idx])]
            for j in nearest_idx:
                v = ref_nodes[int(j)]
                if not _has_edge_any_direction(G, u, v):
                    geom = LineString([Point(u), Point(v)])
                    _add_edge_auto(
                        G,
                        u,
                        v,
                        tag="ref_points_connection",
                        geometry=geom,
                        length=geom.length,
                    )
    return G


def reconstruct_graph_for_intersections(G, tolerance=1e-6):
    edge_items = [(u, v, d) for u, v, d in G.edges(data=True) if "geometry" in d]
    if not edge_items:
        return G

    edge_geoms = [d["geometry"] for u, v, d in edge_items]
    tree = STRtree(edge_geoms)
    # In bulk: the intersecting pairs (i < j), then "crosses" on those pairs.
    input_idx, tree_idx = tree.query(edge_geoms, predicate="intersects")
    pairs = input_idx < tree_idx
    if not pairs.any():
        return G
    edge_array = np.asarray(tree.geometries)
    if not shapely_crosses(
        edge_array[input_idx[pairs]], edge_array[tree_idx[pairs]]
    ).any():
        return G
    return _perform_reconstruction(G, edge_geoms, tolerance)


def _perform_reconstruction(G, old_edge_geoms, tolerance):
    old_nodes_data = {n: d for n, d in G.nodes(data=True)}
    old_node_ids = [n for n, d in G.nodes(data=True)]
    old_node_geoms = _node_points(old_node_ids)
    node_tree = STRtree(old_node_geoms)
    old_edges_list = [d for u, v, d in G.edges(data=True) if "geometry" in d]
    edge_tree = STRtree(old_edge_geoms)
    noded_output = unary_union(old_edge_geoms)
    new_segments = (
        noded_output.geoms if hasattr(noded_output, "geoms") else [noded_output]
    )
    new_G = new_graph(directed=_is_directed_graph(G), backend=backend_name(G))
    resolved_node_cache = {}

    for seg in new_segments:
        segment_node_ids = []
        for coord in [seg.coords[0], seg.coords[-1]]:
            resolved_id = resolved_node_cache.get(coord)
            if resolved_id is None:
                point = Point(coord)
                idx = node_tree.nearest(point)
                if idx is not None:
                    nearest_geom = old_node_geoms[idx]
                    if point.distance(nearest_geom) < tolerance:
                        resolved_id = old_node_ids[idx]
                        if resolved_id not in new_G:
                            new_G.add_node(resolved_id, **old_nodes_data[resolved_id])
                    else:
                        resolved_id = coord
                else:
                    resolved_id = coord
                if resolved_id == coord and resolved_id not in new_G:
                    new_G.add_node(
                        resolved_id,
                        geometry=point,
                        tag="pseudo_intersection_vertex",
                    )
                resolved_node_cache[coord] = resolved_id
            elif resolved_id == coord and resolved_id not in new_G:
                new_G.add_node(
                    resolved_id,
                    geometry=Point(coord),
                    tag="pseudo_intersection_vertex",
                )
            segment_node_ids.append(resolved_id)

        midpoint = seg.interpolate(0.5, normalized=True)
        edge_idx = edge_tree.nearest(midpoint)
        if edge_idx is not None:
            new_edge_data = old_edges_list[edge_idx].copy()
            new_edge_data["geometry"] = seg
            new_edge_data["length"] = seg.length
            _add_edge_auto(
                new_G,
                segment_node_ids[0],
                segment_node_ids[1],
                bidirectional_for_directed=False,
                **new_edge_data,
            )
    return new_G


def _candidate_nodes_within_tolerance(
    point, nodes, tolerance, node_points_tree=None, node_set=None
):
    if tolerance is None or tolerance <= 0:
        return []
    node_list = list(nodes)
    if not node_list:
        return []
    if node_points_tree is None:
        node_points = [Point(n) for n in node_list]
        tree = STRtree(node_points)
    else:
        tree = node_points_tree
    if node_set is None:
        node_set = set(node_list)
    try:
        hits = tree.query(point, predicate="dwithin", distance=tolerance)
    except Exception:
        hits = []
    candidates = []
    for h in hits:
        if isinstance(h, (int, np.integer)):
            candidates.append(node_list[int(h)])
        else:
            coord = (h.x, h.y)
            if coord in node_set:
                candidates.append(coord)
    seen = set()
    unique_candidates = []
    for c in candidates:
        if c not in seen:
            seen.add(c)
            unique_candidates.append(c)
    return unique_candidates


def _is_pseudo_graph_node(graph, node_id):
    tag = str(graph.nodes[node_id].get("tag", ""))
    return tag.startswith("pseudo_")


def _select_network_node_by_snap_strategy(
    point,
    graph,
    snap_strategy=SnapStrategy.NO_PREFERENCE,
    tolerance=None,
    angle_threshold_degrees=DEFAULT_ANGLE_THRESHOLD_DEGREES,
    endnode_tag="is_reference_line_end",
    node_list=None,
    node_points_tree=None,
):
    node_list = list(graph.nodes) if node_list is None else list(node_list)
    if not node_list:
        return None
    node_set = set(node_list)
    candidates = _candidate_nodes_within_tolerance(
        point,
        node_list,
        tolerance,
        node_points_tree=node_points_tree,
        node_set=node_set,
    )
    real_candidates = [n for n in candidates if not _is_pseudo_graph_node(graph, n)]
    real_nodes = [n for n in node_list if not _is_pseudo_graph_node(graph, n)]

    if snap_strategy == SnapStrategy.PREFER_ENDS_AND_ANGLES:
        ranking_pool = real_candidates if real_candidates else candidates
        if not ranking_pool:
            if real_nodes:
                return nearest_node(point, real_nodes)
            return nearest_node(point, node_list)

        end_nodes = {n for n in ranking_pool if graph.nodes[n].get(endnode_tag, False)}
        angle_nodes = {
            n
            for n in ranking_pool
            if n not in end_nodes
            and _is_angle_graph_node(graph, n, angle_threshold_degrees)
        }

        def _priority(node):
            if node in end_nodes:
                rank = 0
            elif node in angle_nodes:
                rank = 1
            else:
                rank = 2
            return rank, float(Point(node).distance(point))

        return min(ranking_pool, key=_priority)

    if snap_strategy == SnapStrategy.ONLY_VERTICES:
        if real_candidates:
            return min(real_candidates, key=lambda n: Point(n).distance(point))
        if real_nodes:
            return nearest_node(point, real_nodes)
        if candidates:
            return min(candidates, key=lambda n: Point(n).distance(point))
        return nearest_node(point, node_list)

    if snap_strategy == SnapStrategy.PREFER_VERTICES:
        if real_candidates:
            return min(real_candidates, key=lambda n: Point(n).distance(point))
        if candidates:
            return min(candidates, key=lambda n: Point(n).distance(point))
        if real_nodes:
            return nearest_node(point, real_nodes)
        return nearest_node(point, node_list)

    if snap_strategy == SnapStrategy.NO_PREFERENCE:
        if candidates:
            return min(candidates, key=lambda n: Point(n).distance(point))
        return nearest_node(point, node_list)

    if candidates:
        return min(candidates, key=lambda n: Point(n).distance(point))
    return nearest_node(point, node_list)


def _candidate_rank_for_snap_strategy(
    point,
    graph,
    node,
    snap_strategy=SnapStrategy.NO_PREFERENCE,
    angle_threshold_degrees=DEFAULT_ANGLE_THRESHOLD_DEGREES,
    endnode_tag="is_reference_line_end",
):
    dist = float(Point(node).distance(point))
    is_real = not _is_pseudo_graph_node(graph, node)
    if snap_strategy == SnapStrategy.PREFER_ENDS_AND_ANGLES:
        is_end = bool(graph.nodes[node].get(endnode_tag, False))
        is_angle = _is_angle_graph_node(graph, node, angle_threshold_degrees)
        # Lower tuple is better.
        return (0 if is_end else 1 if is_angle else 2, 0 if is_real else 1, dist)
    if snap_strategy == SnapStrategy.ONLY_VERTICES:
        return (0, 0 if is_real else 1, dist)
    if snap_strategy == SnapStrategy.PREFER_VERTICES:
        return (0, 0 if is_real else 1, dist)
    return (0, 0 if is_real else 1, dist)


def build_custom_network(
    input_geometry,
    theme_multiline,
    reference,
    reference_intersection,
    relevant_distance,
    reference_feature_records=None,
    precomputed_ref_direction_index=None,
    gap_threshold=0.1,
    snap_dist=0.01,
    directed=False,
    oneway_field="oneway",
    oneway_forward_values=("yes", "1", "true", "forward"),
    oneway_reverse_values=("-1", "reverse", "backward"),
    allow_connector_edges_when_directed=True,
    directed_connector_penalty_factor=10.0,
    backend=DEFAULT_BACKEND,
    keep_theme_edges_when_directed=False,
):
    """
    The routing graph of a thematic line over the reference near it.

    The graph holds the reference lines within ``relevant_distance`` of
    ``input_geometry``, the parts of ``input_geometry`` farther than that
    from the reference (``theme_multiline``, the "theme edges") and the
    connector edges between them.

    In ``directed`` mode the reference edges follow their oneway direction
    and the theme edges are removed, so a route only uses the reference
    network. With ``keep_theme_edges_when_directed`` the theme edges stay,
    in the direction of ``input_geometry`` only (see
    `_orient_theme_edges_along_line`): a route can then cross the gaps in the
    reference network along the line, as in undirected mode.
    """
    G = new_graph(directed=directed, backend=backend)
    ref_direction_index = None
    if directed:
        ref_direction_index = precomputed_ref_direction_index
        if ref_direction_index is None:
            ref_direction_index = _build_reference_segment_index(
                reference_feature_records=reference_feature_records,
                oneway_field=oneway_field,
                oneway_forward_values=oneway_forward_values,
                oneway_reverse_values=oneway_reverse_values,
            )

    ref_multiline, ref_points = multilinestring_multipoint_from_reference_intersection(
        reference_intersection
    )
    theme_points = get_thematic_points(input_geometry, reference_intersection)

    pseudo_ref_coords = get_pseudo_coords(reference_intersection, reference)
    pseudo_theme_coords = get_pseudo_coords(theme_multiline, input_geometry)
    ref_end_coords = get_end_coords(reference, ref_multiline)
    ref_endnode_tag = "is_reference_line_end"

    srtree_theme_lines, edge_mapping_theme_lines = _multilinestring_to_edges(
        G,
        theme_multiline,
        pseudo_coords=pseudo_theme_coords,
        node_tag="theme_vertex",
        pseudonode_tag="pseudo_theme_vertex",
        edge_tag="theme_lines",
    )
    srtree_ref_lines, edge_mapping_ref_lines = _multilinestring_to_edges(
        G,
        ref_multiline,
        pseudo_coords=pseudo_ref_coords,
        node_tag="ref_vertex",
        pseudonode_tag="pseudo_ref_vertex",
        edge_tag="ref_lines",
        end_coords=ref_end_coords,
        endnode_tag=ref_endnode_tag,
        ref_direction_index=ref_direction_index,
    )

    G = add_pseudonodes_to_ref_line(
        G,
        edge_mapping_ref_lines,
        ref_multiline,
        relevant_distance,
        snap_dist,
        srtree_ref_lines,
        theme_points,
    )

    connect_ref_points_to_nearest(G, ref_points, 2)

    if (not directed) or allow_connector_edges_when_directed:
        G = connect_network_gaps(
            G=G,
            gap_dist=gap_threshold,
            snap_dist=snap_dist,
            merge_nodes=False,
        )

        G = connect_theme_and_reference(
            G=G,
            gap_dist=gap_threshold,
            interconnect_dist=2 * relevant_distance,
        )

        G = connect_network_components(
            G,
            interconnect_dist=5 * relevant_distance,
            edge_tags=["ref_lines", "ref_points_connection"],
        )
    remove_pseudonodes(G, tag="pseudo_ref_vertex", target_degrees=[1])
    remove_pseudonodes(G, tag="pseudo_theme_vertex", target_degrees=[2])
    unconnected_distance = 50
    if (not directed) or allow_connector_edges_when_directed:
        G = connect_unconnected_greedy(
            G, max_spatial_dist=unconnected_distance, detour_ratio=5
        )
    remove_pseudonodes(G, tag="pseudo_theme_vertex", target_degrees=[1, 2])
    if directed:
        if keep_theme_edges_when_directed:
            G = _orient_theme_edges_along_line(G, input_geometry, snap_dist)
        else:
            G = _strip_theme_edges_for_directed_routing(G)
    G = reconstruct_graph_for_intersections(G)
    _apply_directed_connector_penalty(
        G, directed_connector_penalty_factor if directed else 1.0
    )
    return G


def find_best_circle_path(graph, geom_to_process, max_total_combis=1000):
    """
    Find the best closed ring from polygonized graph edges.

    When multiple polygons are present, select polygons that overlap
    geom_to_process by more than 50% of their own area and union them.
    """
    original_poly = Polygon(geom_to_process)
    overlap_ratio_threshold = 0.5

    def _symdiff_score(poly):
        if not isinstance(poly, Polygon):
            return inf
        return poly.symmetric_difference(geom_to_process).area

    def _best_exterior_from_geom(geom):
        if isinstance(geom, Polygon):
            if not original_poly.is_empty and original_poly.area > 0:
                overlap_ratio = (
                    geom.intersection(original_poly).area / original_poly.area
                )
                if overlap_ratio <= overlap_ratio_threshold:
                    # Fallback: keep original ring if the single polygonized candidate
                    # does not cover more than 50% of the original geometry.
                    return geom_to_process

            return geom.exterior if hasattr(geom, "exterior") else None
        if isinstance(geom, (MultiPolygon, GeometryCollection)):
            polygons = [g for g in geom.geoms if isinstance(g, Polygon)]
            if not polygons:
                return None
            polygon = min(polygons, key=_symdiff_score)
            return _best_exterior_from_geom(polygon)
        return None

    edges = [data["geometry"] for u, v, data in graph.edges(data=True)]
    polygonized = polygonize(edges)
    if isinstance(polygonized, GeometryCollection):
        individual_polygons = list(polygonized.geoms)
    else:
        individual_polygons = list(polygonized)
    individual_polygons = [p for p in individual_polygons if isinstance(p, Polygon)]

    if not individual_polygons:
        return None
    if len(individual_polygons) == 1:
        poly = individual_polygons[0]
        return _best_exterior_from_geom(poly)

    overlap_selected = []
    for poly in individual_polygons:
        if poly.area <= 0:
            continue
        overlap_area = poly.intersection(original_poly).area
        overlap_ratio = overlap_area / poly.area
        if overlap_ratio > overlap_ratio_threshold:
            overlap_selected.append(poly)
    if overlap_selected:
        combined = safe_unary_union(overlap_selected)
        return _best_exterior_from_geom(combined)

    combined = safe_unary_union(individual_polygons)
    return _best_exterior_from_geom(combined)


def longest_linestring_from_multilinestring(multilinestring):
    if multilinestring is None or multilinestring.is_empty:
        return GeometryCollection()
    if isinstance(multilinestring, LineString):
        return multilinestring
    if not isinstance(multilinestring, MultiLineString):
        log.warning(
            "Multilinestring expected. Other type detected; empty geometry returned"
        )
        return GeometryCollection()

    graph = Graph()
    _multilinestring_to_edges(
        graph,
        multilinestring,
        node_tag="",
        edge_tag="",
        pseudo_coords=[],
        pseudonode_tag="",
    )

    if is_forest(graph):
        best_path = []
        best_length = 0.0
        for component_nodes in connected_components(graph):
            if not component_nodes or len(component_nodes) == 1:
                continue
            sub = graph.subgraph(component_nodes)
            start = next(iter(component_nodes))
            dist_start = single_source_dijkstra_path_length(sub, start, weight="length")
            far_a = max(dist_start, key=dist_start.get)
            dist_a = single_source_dijkstra_path_length(sub, far_a, weight="length")
            far_b = max(dist_a, key=dist_a.get)
            path = shortest_path(sub, source=far_a, target=far_b, weight="length")
            length = float(dist_a.get(far_b, 0.0))
            if length > best_length:
                best_length = length
                best_path = path
        if len(best_path) >= 2:
            return LineString(best_path)

    longest_path = _longest_shortest_path_per_source(graph)
    if longest_path is not None:
        return LineString(longest_path)

    longest_path = []
    max_length = 0
    for source in graph.nodes:
        for target in graph.nodes:
            if source != target:
                try:
                    path = shortest_path(
                        graph, source=source, target=target, weight="weight"
                    )
                    length = sum(
                        LineString([path[i], path[i + 1]]).length
                        for i in range(len(path) - 1)
                    )
                    if length > max_length:
                        max_length = length
                        longest_path = path
                except NoPath:
                    continue
    return LineString(longest_path)


def _longest_shortest_path_per_source(graph):
    """
    The geometrically longest of the shortest paths between all node pairs,
    as the pairwise loop in ``longest_linestring_from_multilinestring``
    finds it, with one Dijkstra run per source instead of one per pair.

    The paths from one source form a tree (each path is the path to its
    second-last node plus one edge), so the segment lengths of a path are
    those of its second-last node plus one; they are added with ``sum`` as in
    the pairwise loop (Python's ``sum`` of floats is compensated, so a running
    total would differ in the last bits). Pairs are compared in the same
    order.
    Returns None when the graph does not use rustworkx (then the pairwise
    loop runs).
    """
    nodes = list(graph.nodes)
    longest_path = []
    max_length = 0
    for source in nodes:
        paths = single_source_shortest_paths(graph, source, weight="weight")
        if paths is None:
            return None
        segments = {source: []}
        lengths = {}
        for target, path in sorted(paths.items(), key=lambda item: len(item[1])):
            previous = path[-2]
            segments[target] = segments[previous] + [
                _point_distance(previous[0], previous[1], target[0], target[1])
            ]
            lengths[target] = sum(segments[target])
        for target in nodes:
            if target == source or target not in paths:
                continue
            if lengths[target] > max_length:
                max_length = lengths[target]
                longest_path = paths[target]
    return longest_path


def find_best_path_in_network(
    geom_to_process,
    graph,
    cutoff=1000,
    snap_strategy=SnapStrategy.NO_PREFERENCE,
    tolerance=None,
    angle_threshold_degrees=DEFAULT_ANGLE_THRESHOLD_DEGREES,
    corridor_distance=None,
    max_paths=None,
    weight="length",
    max_spur_searches=None,
    max_dfs_steps=None,
    path_scoring=None,
):
    """
    The path through ``graph`` between the network nodes at the start and the
    end of ``geom_to_process`` that is closest to it, as judged by the path
    scorer (``path_scoring``; by default the total vertex distance).

    By default the simple paths are tried in depth-first order, at most
    ``cutoff`` + 1 of them. On a large meshed network that number is
    exponential and the first paths found can be far detours, so:

    * ``corridor_distance``: only use the nodes within this distance of
      ``geom_to_process`` (start and end node always included);
    * ``max_paths``: try the paths from shortest to longest and stop after
      this many (instead of ``cutoff``-limited depth-first search);
    * ``weight``: what "shortest" means for ``max_paths``: ``"length"`` (the
      edge length) or ``"closeness"`` (the edge length times the distance of
      the edge to ``geom_to_process``, see `_closeness_weight`), so the
      paths that follow the line closely are tried first;
    * ``max_spur_searches``: with ``max_paths``, do not search the next path
      when that would bring the number of shortest-path searches above this
      budget (Yen's algorithm needs one per node of the previous path, so on
      a long line only the first few paths are affordable). The first path
      is always tried.
    * ``max_dfs_steps``: with ``max_paths``, first try to list all simple
      paths depth-first, within this many steps; when that succeeds and
      there are at most ``max_paths`` of them, they are all compared (in
      shortest-first order, so ties go as with the shortest-first search) and
      Yen's algorithm is skipped. Yen would have yielded the same paths, but
      needs a shortest-path search per node of each path to prove there is no
      other one, which dominates on long lines with few alternative routes.
      ``max_spur_searches`` does not apply to these paths: all are compared.
    * ``path_scoring``: how the candidate paths are compared with
      ``geom_to_process``: the name of a strategy of `brdr.path_scoring` (or a
      scorer function ``scorer(candidate, original)``, lower is better).
      None is ``"distance"``: the total vertex distance, as in brdr 0.19.
    """
    scorer = get_path_scorer(path_scoring)
    search_state = _prepare_network_path_search(
        geom_to_process,
        graph,
        snap_strategy,
        tolerance,
        angle_threshold_degrees,
    )
    if search_state is None:
        return None
    if search_state["is_closed"]:
        return find_best_circle_path(search_state["circle_graph"], geom_to_process)

    graph = search_state["graph"]
    start_node = search_state["start_node"]
    end_node = search_state["end_node"]

    if corridor_distance is not None:
        nodes = list(graph.nodes)
        within = shapely_dwithin(
            _node_points(nodes), geom_to_process, corridor_distance
        )
        keep = {node for node, ok in zip(nodes, within) if ok}
        keep.update((start_node, end_node))
        if len(keep) < len(nodes):
            # A subgraph view slows every edge lookup of the search down:
            # only use one when the corridor removes nodes.
            graph = graph.subgraph(keep)

    budgeted = False
    if max_paths is not None:
        if weight == "closeness":
            weight = _closeness_weight(graph, geom_to_process)
        paths = None
        if max_dfs_steps is not None:
            paths = _all_paths_shortest_first(
                graph, start_node, end_node, weight, max_paths, max_dfs_steps
            )
        if paths is None:
            paths = shortest_simple_paths(
                graph, source=start_node, target=end_node, weight=weight
            )
            budgeted = max_spur_searches is not None
        limit = max_paths
    else:
        paths = all_simple_paths(
            graph, source=start_node, target=end_node, cutoff=cutoff
        )
        limit = cutoff + 1

    min_dist = inf
    best_line = None
    spur_searches = 0
    try:
        for i, path in enumerate(paths):
            if i >= limit:
                if max_paths is None:
                    log.warning(
                        f"max paths tested while searching for geometry: {cutoff}"
                    )
                break
            if len(path) < 2:
                continue
            try:
                line = LineString(path)
                dist = scorer(line, geom_to_process)
                if dist < min_dist:
                    min_dist = dist
                    best_line = line
                    if dist == 0.0:
                        return best_line
            except (ValueError, TypeError):
                pass
            if max_paths is not None:
                if i + 1 >= max_paths:
                    # Do not search a path that will not be tried.
                    break
                if budgeted:
                    # Yen's algorithm finds the next path with one shortest-path
                    # search per node of this one: stop before the budget is
                    # spent.
                    spur_searches += len(path)
                    if spur_searches > max_spur_searches:
                        break
    except (NoPath, NodeNotFound):
        # Shortest-first search: no path at all between start and end
        if max_paths is None:
            raise
    return best_line


def _all_paths_shortest_first(graph, source, target, weight, max_paths, max_steps):
    """
    All simple paths from ``source`` to ``target``, ordered by their weight
    (``weight`` as for `shortest_simple_paths`; equal weights keep the
    depth-first order), or None when there are more than ``max_paths`` of
    them or the depth-first search needs more than ``max_steps`` steps.
    """
    try:
        paths = all_simple_paths_within_budget(
            graph, source, target, max_paths, max_steps
        )
    except NodeNotFound:
        return None
    if paths is None:
        return None
    if callable(weight):
        weight_of = weight
    else:

        def weight_of(_u, _v, data):
            return data.get(weight, 1)

    def path_weight(path):
        return sum(
            weight_of(u, v, graph.get_edge_data(u, v)) for u, v in zip(path, path[1:])
        )

    return sorted(paths, key=path_weight)


# Added to the distance of an edge in `_closeness_weight`, so that among edges
# on the line itself (distance 0) the shorter route still wins.
_CLOSENESS_BASE_DISTANCE = 0.01


def _closeness_weight(graph, geom):
    """
    Edge weight function for a path search that should follow ``geom``:
    ``length * (d + _CLOSENESS_BASE_DISTANCE)``, with ``d`` the mean distance
    of the edge to ``geom`` (Simpson's rule on the end points and the
    midpoint), so the weight of a path approximates the area between the
    path and ``geom``. ``length`` is the edge attribute, which includes the
    connector penalty of directed graphs.
    """
    edges = list(graph.edges(data="length"))
    if not edges:
        return "length"
    starts = np.asarray([u for u, _, _ in edges], dtype=float)
    ends = np.asarray([v for _, v, _ in edges], dtype=float)
    dist_start = shapely_distance(shapely_points(starts), geom)
    dist_end = shapely_distance(shapely_points(ends), geom)
    dist_mid = shapely_distance(shapely_points((starts + ends) / 2.0), geom)
    mean_dist = (dist_start + 4.0 * dist_mid + dist_end) / 6.0
    costs = {}
    for (u, v, length), d in zip(edges, mean_dist):
        if length is None:
            length = float(np.hypot(v[0] - u[0], v[1] - u[1]))
        costs[(u, v)] = float(length) * (float(d) + _CLOSENESS_BASE_DISTANCE)
    directed = graph.is_directed()

    def weight(u, v, _data):
        cost = costs.get((u, v))
        if cost is None and not directed:
            cost = costs.get((v, u))
        return cost

    return weight


def _prepare_network_path_search(
    geom_to_process,
    graph,
    snap_strategy,
    tolerance,
    angle_threshold_degrees,
):
    rank_cache = {}

    def _rank_candidate(point, node):
        cache_key = (point.x, point.y, node)
        ranked = rank_cache.get(cache_key)
        if ranked is None:
            ranked = _candidate_rank_for_snap_strategy(
                point,
                graph,
                node,
                snap_strategy=snap_strategy,
                angle_threshold_degrees=angle_threshold_degrees,
            )
            rank_cache[cache_key] = ranked
        return ranked

    def _ordered_candidates(point, base_choice, is_start=True):
        if node_list is None or len(node_list) == 0:
            return []
        candidates = _candidate_nodes_within_tolerance(
            point,
            node_list,
            tolerance,
            node_points_tree=node_points_tree,
            node_set=node_set,
        )
        if not candidates:
            candidates = [base_choice] if base_choice is not None else []
        if _is_directed_graph(graph):
            if is_start:
                candidates = [
                    n for n in candidates if graph.out_degree(n) > 0
                ] or candidates
            else:
                candidates = [
                    n for n in candidates if graph.in_degree(n) > 0
                ] or candidates
        candidates = sorted(
            candidates,
            key=lambda n: _rank_candidate(point, n),
        )
        if base_choice is not None and base_choice in candidates:
            candidates.remove(base_choice)
            candidates.insert(0, base_choice)
        return candidates[:20]

    def _select_best_directed_pair(start_point, end_point, start_node, end_node):
        if not _is_directed_graph(graph):
            return start_node, end_node
        start_candidates = _ordered_candidates(start_point, start_node, is_start=True)
        end_candidates = _ordered_candidates(end_point, end_node, is_start=False)
        if not start_candidates or not end_candidates:
            return start_node, end_node

        best_pair = None
        best_score = float("inf")
        for s in start_candidates:
            for e in end_candidates:
                if s == e:
                    continue
                try:
                    path_len = float(
                        shortest_path_length(graph, source=s, target=e, weight="length")
                    )
                except (
                    NoPath,
                    NodeNotFound,
                    GraphError,
                    ValueError,
                    TypeError,
                ):
                    continue
                s_rank = _rank_candidate(start_point, s)
                e_rank = _rank_candidate(end_point, e)
                snap_penalty = s_rank[2] + e_rank[2]
                strategy_penalty = (s_rank[0] + e_rank[0]) * 1000 + (
                    s_rank[1] + e_rank[1]
                ) * 100
                score = strategy_penalty + snap_penalty + 0.01 * path_len
                if score < best_score:
                    best_score = score
                    best_pair = (s, e)
        if best_pair is not None:
            return best_pair
        return start_node, end_node

    start_point = Point(geom_to_process.coords[0])
    end_point = Point(geom_to_process.coords[-1])
    if start_point == end_point:
        circle_graph = graph.to_undirected() if _is_directed_graph(graph) else graph
        return {
            "graph": graph,
            "start_point": start_point,
            "end_point": end_point,
            "start_node": None,
            "end_node": None,
            "circle_graph": circle_graph,
            "is_closed": True,
        }

    node_list = list(graph.nodes)
    node_set = set(node_list)
    node_points_tree = None
    if tolerance is not None and tolerance > 0 and node_list:
        node_points_tree = STRtree([Point(n) for n in node_list])

    start_node = _select_network_node_by_snap_strategy(
        start_point,
        graph,
        snap_strategy=snap_strategy,
        tolerance=tolerance,
        angle_threshold_degrees=angle_threshold_degrees,
        node_list=node_list,
        node_points_tree=node_points_tree,
    )
    end_node = _select_network_node_by_snap_strategy(
        end_point,
        graph,
        snap_strategy=snap_strategy,
        tolerance=tolerance,
        angle_threshold_degrees=angle_threshold_degrees,
        node_list=node_list,
        node_points_tree=node_points_tree,
    )

    if start_node is None or end_node is None:
        return None
    if start_node == end_node:
        start_node = _select_network_node_by_snap_strategy(
            start_point,
            graph,
            snap_strategy=SnapStrategy.NO_PREFERENCE,
            tolerance=tolerance,
            angle_threshold_degrees=angle_threshold_degrees,
            node_list=node_list,
            node_points_tree=node_points_tree,
        )
        end_node = _select_network_node_by_snap_strategy(
            end_point,
            graph,
            snap_strategy=SnapStrategy.NO_PREFERENCE,
            tolerance=tolerance,
            angle_threshold_degrees=angle_threshold_degrees,
            node_list=node_list,
            node_points_tree=node_points_tree,
        )
        if start_node == end_node:
            return None

    if _is_directed_graph(graph):
        start_node, end_node = _select_best_directed_pair(
            start_point, end_point, start_node, end_node
        )

    path_found = has_path(graph, start_node, end_node)
    log.debug("Path detected? - " + str(path_found))
    if not path_found and not _is_directed_graph(graph):
        graph = connect_network_components(
            graph,
            50,
            edge_tags=[
                "theme_lines",
                "ref_lines",
                "interconnect",
                "interconnect_lines",
                "gap_closure",
            ],
        )
        if not has_path(graph, start_node, end_node):
            return None

    return {
        "graph": graph,
        "start_point": start_point,
        "end_point": end_point,
        "start_node": start_node,
        "end_node": end_node,
        "circle_graph": None,
        "is_closed": False,
    }


def get_non_pseudo_coords(geom1, geom2):
    coords1 = get_coordinates(geom1)
    coords2 = get_coordinates(geom2)
    # (Tuples are 'hashable', NumPy arrays not)
    set1 = set(map(tuple, coords1))
    set2 = set(map(tuple, coords2))
    pseudo = set1 - set2
    return set1 - pseudo


__all__ = [
    "_multilinestring_to_edges",
    "add_pseudonodes_to_ref_line",
    "connect_network_gaps",
    "connect_network_components",
    "connect_ref_points_to_nearest",
    "connect_theme_and_reference",
    "connect_unconnected_greedy",
    "get_non_pseudo_coords",
    "get_end_coords",
    "get_pseudo_coords",
    "get_thematic_points",
    "nearest_node",
    "reconstruct_graph_for_intersections",
    "remove_pseudonodes",
    "build_custom_network",
    "find_best_circle_path",
    "longest_linestring_from_multilinestring",
    "total_vertex_distance",
    "find_best_path_in_network",
]
