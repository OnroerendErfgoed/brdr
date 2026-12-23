"""Graph helpers for the network, anchor and topology processors.

Split out of the former ``brdr.graph_utils`` (#500); that module remains as a
temporary re-exporting facade. Submodules: ``edges`` (graph primitives, one-way
handling), ``nodes`` (node/coordinate helpers, pseudo-nodes), ``connect``
(network edges, gap and component connection), ``snapping`` (snap-strategy node
selection), ``build`` (``build_custom_network``) and ``paths`` (path search).
"""

from brdr.graph.nodes import (
    add_pseudonodes_to_ref_line,
    find_closest_in_subset,
    get_end_coords,
    get_non_pseudo_coords,
    get_pseudo_coords,
    get_thematic_points,
    nearest_node,
    remove_pseudonodes,
)
from brdr.graph.connect import (
    connect_network_components,
    connect_network_gaps,
    connect_ref_points_to_nearest,
    connect_theme_and_reference,
    connect_unconnected_greedy,
    reconstruct_graph_for_intersections,
)
from brdr.graph.build import (
    build_custom_network,
)
from brdr.graph.paths import (
    find_best_circle_path,
    find_best_path_in_network,
    longest_linestring_from_multilinestring,
)

__all__ = [
    "add_pseudonodes_to_ref_line",
    "build_custom_network",
    "connect_network_components",
    "connect_network_gaps",
    "connect_ref_points_to_nearest",
    "connect_theme_and_reference",
    "connect_unconnected_greedy",
    "find_best_circle_path",
    "find_best_path_in_network",
    "find_closest_in_subset",
    "get_end_coords",
    "get_non_pseudo_coords",
    "get_pseudo_coords",
    "get_thematic_points",
    "longest_linestring_from_multilinestring",
    "nearest_node",
    "reconstruct_graph_for_intersections",
    "remove_pseudonodes",
]
