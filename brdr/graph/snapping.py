"""Candidate nodes and snap-strategy selection on the network graph."""

import numpy as np
from shapely import STRtree
from shapely.geometry import (
    Point,
)

from brdr.constants import DEFAULT_ANGLE_THRESHOLD_DEGREES
from brdr.enums import SnapStrategy
from brdr.graph.nodes import _is_angle_graph_node, nearest_node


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
