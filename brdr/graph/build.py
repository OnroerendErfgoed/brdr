"""Building the custom network graph for a thematic geometry."""

from brdr.graph_backend import (
    DEFAULT_BACKEND,
    new_graph,
)
from brdr.geometry_utils import (
    multilinestring_multipoint_from_reference_intersection,
)
from brdr.graph.connect import (
    _multilinestring_to_edges,
    connect_network_components,
    connect_network_gaps,
    connect_ref_points_to_nearest,
    connect_theme_and_reference,
    connect_unconnected_greedy,
    reconstruct_graph_for_intersections,
)
from brdr.graph.edges import (
    _apply_directed_connector_penalty,
    _build_reference_segment_index,
    _orient_theme_edges_along_line,
    _strip_theme_edges_for_directed_routing,
)
from brdr.graph.nodes import (
    add_pseudonodes_to_ref_line,
    get_end_coords,
    get_pseudo_coords,
    get_thematic_points,
    remove_pseudonodes,
)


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
