"""Path search on the network graph: circle paths, longest lines and best-path selection."""

from math import inf

import numpy as np
from shapely import STRtree, polygonize
from shapely import points as shapely_points
from shapely import distance as shapely_distance
from shapely import dwithin as shapely_dwithin
from shapely.geometry import (
    GeometryCollection,
    LineString,
    MultiLineString,
    MultiPolygon,
    Point,
    Polygon,
)

from brdr.constants import DEFAULT_ANGLE_THRESHOLD_DEGREES
from brdr.logger import get_logger
from brdr.path_scoring import get_path_scorer
from brdr.enums import SnapStrategy
from brdr.graph_backend import (
    Graph,
    GraphError,
    NoPath,
    NodeNotFound,
    all_simple_paths,
    all_simple_paths_within_budget,
    connected_components,
    has_path,
    is_forest,
    shortest_path,
    shortest_path_length,
    shortest_simple_paths,
    single_source_dijkstra_path_length,
    single_source_shortest_paths,
)
from brdr.geometry.snap import _point_distance
from brdr.geometry.operations import safe_unary_union
from brdr.graph.connect import _multilinestring_to_edges, connect_network_components
from brdr.graph.edges import _is_directed_graph, _node_points
from brdr.graph.snapping import (
    _candidate_nodes_within_tolerance,
    _candidate_rank_for_snap_strategy,
    _select_network_node_by_snap_strategy,
)

log = get_logger(__name__)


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
