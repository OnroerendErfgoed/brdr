"""Graph primitives: backend-agnostic edge helpers, one-way handling and the reference segment index."""

import numpy as np
from shapely import STRtree
from shapely import points as shapely_points
from shapely import line_locate_point as shapely_line_locate_point
from shapely.geometry import (
    GeometryCollection,
    LineString,
    MultiLineString,
    MultiPolygon,
    Polygon,
)

from brdr.graph_backend import (
    BackendGraph,
)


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
