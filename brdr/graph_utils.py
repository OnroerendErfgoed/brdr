"""Temporary facade: the graph helpers now live in the ``brdr.graph`` package.

Every name this module offered before the split is re-exported, so existing
imports keep working. New code imports from ``brdr.graph`` (or its submodules).
"""

from brdr.graph.edges import (  # noqa: F401
    _THEME_EDGE_TAGS,
    _add_edge_auto,
    _add_reference_edge,
    _apply_directed_connector_penalty,
    _build_reference_segment_index,
    _classify_oneway,
    _degree_graph,
    _has_edge_any_direction,
    _is_directed_graph,
    _iter_line_geometries,
    _node_points,
    _normalize_oneway_value,
    _orient_theme_edges_along_line,
    _ref_edge_direction_from_index,
    _remove_edge_auto,
    _strip_theme_edges_for_directed_routing,
)
from brdr.graph.nodes import (  # noqa: F401
    _add_pseudonode,
    _is_angle_graph_node,
    add_pseudonodes_to_ref_line,
    find_closest_in_subset,
    get_end_coords,
    get_non_pseudo_coords,
    get_pseudo_coords,
    get_thematic_points,
    nearest_node,
    remove_pseudonodes,
)
from brdr.graph.connect import (  # noqa: F401
    _multilinestring_to_edges,
    _perform_reconstruction,
    connect_network_components,
    connect_network_gaps,
    connect_ref_points_to_nearest,
    connect_theme_and_reference,
    connect_unconnected_greedy,
    reconstruct_graph_for_intersections,
)
from brdr.graph.snapping import (  # noqa: F401
    _candidate_nodes_within_tolerance,
    _candidate_rank_for_snap_strategy,
    _is_pseudo_graph_node,
    _select_network_node_by_snap_strategy,
)
from brdr.graph.build import (  # noqa: F401
    build_custom_network,
)
from brdr.graph.paths import (  # noqa: F401
    _CLOSENESS_BASE_DISTANCE,
    _all_paths_shortest_first,
    _closeness_weight,
    _longest_shortest_path_per_source,
    _prepare_network_path_search,
    find_best_circle_path,
    find_best_path_in_network,
    longest_linestring_from_multilinestring,
)

# Names that used to be importable from this module through its own imports.
from brdr.constants import DEFAULT_ANGLE_THRESHOLD_DEGREES  # noqa: F401
from brdr.enums import SnapStrategy  # noqa: F401
from brdr.geometry.convert import to_multi  # noqa: F401
from brdr.geometry.operations import safe_unary_union  # noqa: F401
from brdr.geometry.shapes import (  # noqa: F401
    multilinestring_multipoint_from_reference_intersection,
    total_vertex_distance,
)
from brdr.graph_backend import (  # noqa: F401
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
from brdr.logger import get_logger
from brdr.path_scoring import get_path_scorer  # noqa: F401

log = get_logger(__name__)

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
