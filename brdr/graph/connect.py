"""Network edge building and gap/component connection."""

import numpy as np
from shapely import STRtree, get_coordinates, unary_union
from shapely import linestrings as shapely_linestrings
from shapely import length as shapely_length
from shapely import crosses as shapely_crosses
from shapely.geometry import (
    LineString,
    MultiLineString,
    Point,
)
from shapely.ops import nearest_points

from brdr.logger import get_logger
from brdr.graph_backend import (
    NoPath,
    backend_name,
    connected_components,
    new_graph,
    relabel_nodes,
    selfloop_edges,
    shortest_path_length,
    weakly_connected_components,
)
from brdr.geometry_utils import (
    to_multi,
)
from brdr.graph.edges import (
    _add_edge_auto,
    _add_reference_edge,
    _degree_graph,
    _has_edge_any_direction,
    _is_directed_graph,
    _node_points,
    _remove_edge_auto,
)

log = get_logger(__name__)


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
