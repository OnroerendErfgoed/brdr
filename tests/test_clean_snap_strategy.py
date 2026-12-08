import unittest

from shapely.geometry import LineString, MultiLineString

from brdr.enums import SnapStrategy
from brdr.graph_backend import DiGraph, Graph
from brdr.graph_utils import (
    find_best_path_in_network,
    get_end_coords,
)


class TestCleanSnapStrategy(unittest.TestCase):
    def test_get_end_coords_returns_original_reference_ends(self):
        original_reference = LineString([(0.0, 0.0), (2.0, 0.0), (4.0, 0.0)])
        ref_split = MultiLineString(
            [[(0.0, 0.0), (2.0, 0.0)], [(2.0, 0.0), (4.0, 0.0)]]
        )

        end_coords = get_end_coords(original_reference, ref_split)

        self.assertEqual(end_coords, {(0.0, 0.0), (4.0, 0.0)})

    def test_pseudo_tag_interacts_with_snap_strategy_in_node_selection(self):
        G = Graph()
        a = (0.0, 0.0)  # real end
        b = (2.0, 0.0)  # real interior
        c = (4.0, 0.0)  # real end
        p = (1.7, 0.0)  # pseudo node near start point

        G.add_node(a, tag="ref_vertex", is_reference_line_end=True)
        G.add_node(b, tag="ref_vertex")
        G.add_node(c, tag="ref_vertex", is_reference_line_end=True)
        G.add_node(p, tag="pseudo_ref_vertex")
        G.add_edge(a, b, geometry=LineString([a, b]), length=2.0, tag="ref_lines")
        G.add_edge(b, c, geometry=LineString([b, c]), length=2.0, tag="ref_lines")
        G.add_edge(p, b, geometry=LineString([p, b]), length=0.3, tag="interconnect")

        thematic = LineString([(1.6, 0.0), c])
        tolerance = 2.0

        result_no_pref = find_best_path_in_network(
            thematic,
            G,
            snap_strategy=SnapStrategy.NO_PREFERENCE,
            tolerance=tolerance,
        )
        result_ends_angles = find_best_path_in_network(
            thematic,
            G,
            snap_strategy=SnapStrategy.PREFER_ENDS_AND_ANGLES,
            tolerance=tolerance,
            angle_threshold_degrees=150.0,
        )

        self.assertIsNotNone(result_no_pref)
        self.assertIsNotNone(result_ends_angles)
        self.assertEqual(list(result_no_pref.coords), [p, b, c])
        self.assertEqual(list(result_ends_angles.coords), [a, b, c])

    def test_all_snap_strategies_node_selection_undirected(self):
        G = Graph()
        a = (0.0, 0.0)  # real end node
        b = (2.0, 0.0)  # interior real node
        c = (4.0, 0.0)  # real end node
        p = (0.12, 0.0)  # pseudo node, closest to thematic start

        G.add_node(a, tag="ref_vertex", is_reference_line_end=True)
        G.add_node(b, tag="ref_vertex")
        G.add_node(c, tag="ref_vertex", is_reference_line_end=True)
        G.add_node(p, tag="pseudo_ref_vertex")

        G.add_edge(a, b, geometry=LineString([a, b]), length=2.0, tag="ref_lines")
        G.add_edge(b, c, geometry=LineString([b, c]), length=2.0, tag="ref_lines")
        G.add_edge(p, b, geometry=LineString([p, b]), length=1.88, tag="interconnect")

        thematic = LineString([(0.1, 0.0), c])
        tolerance = 2.5

        result_no_pref = find_best_path_in_network(
            thematic,
            G,
            snap_strategy=SnapStrategy.NO_PREFERENCE,
            tolerance=tolerance,
        )
        result_only_vertices = find_best_path_in_network(
            thematic,
            G,
            snap_strategy=SnapStrategy.ONLY_VERTICES,
            tolerance=tolerance,
        )
        result_prefer_vertices = find_best_path_in_network(
            thematic,
            G,
            snap_strategy=SnapStrategy.PREFER_VERTICES,
            tolerance=tolerance,
        )
        result_prefer_ends_angles = find_best_path_in_network(
            thematic,
            G,
            snap_strategy=SnapStrategy.PREFER_ENDS_AND_ANGLES,
            tolerance=tolerance,
            angle_threshold_degrees=150.0,
        )

        self.assertIsNotNone(result_no_pref)
        self.assertIsNotNone(result_only_vertices)
        self.assertIsNotNone(result_prefer_vertices)
        self.assertIsNotNone(result_prefer_ends_angles)
        self.assertEqual(list(result_no_pref.coords), [p, b, c])
        self.assertEqual(list(result_only_vertices.coords), [a, b, c])
        self.assertEqual(list(result_prefer_vertices.coords), [a, b, c])
        self.assertEqual(list(result_prefer_ends_angles.coords), [a, b, c])

    def test_directed_pair_search_prefers_reachable_start_end_candidates(self):
        G = DiGraph()
        # Reachable path
        s_good = (0.6, 0.0)
        m = (2.0, 0.0)
        e_good = (4.0, 0.0)
        # Near but directionally poor alternatives
        s_bad = (0.1, 0.0)  # only incoming
        e_bad = (3.9, 0.2)  # only outgoing

        for n in [s_good, m, e_good, s_bad, e_bad]:
            G.add_node(n, tag="ref_vertex")

        # Main directed chain
        G.add_edge(
            s_good,
            m,
            geometry=LineString([s_good, m]),
            length=LineString([s_good, m]).length,
            tag="ref_lines",
        )
        G.add_edge(
            m,
            e_good,
            geometry=LineString([m, e_good]),
            length=LineString([m, e_good]).length,
            tag="ref_lines",
        )

        # Make bad candidates directionally unusable as start/end in desired direction
        G.add_edge(
            s_good,
            s_bad,
            geometry=LineString([s_good, s_bad]),
            length=LineString([s_good, s_bad]).length,
            tag="interconnect",
        )  # s_bad has only incoming in logical route
        G.add_edge(
            e_bad,
            e_good,
            geometry=LineString([e_bad, e_good]),
            length=LineString([e_bad, e_good]).length,
            tag="interconnect",
        )  # e_bad has only outgoing

        thematic = LineString([(0.0, 0.0), (4.0, 0.0)])
        result = find_best_path_in_network(
            thematic,
            G,
            snap_strategy=SnapStrategy.NO_PREFERENCE,
            tolerance=1.0,
        )

        self.assertIsNotNone(result)
        self.assertEqual(list(result.coords), [s_good, m, e_good])

    def test_undirected_keeps_nearest_node_behavior(self):
        G = Graph()
        s_good = (0.6, 0.0)
        m = (2.0, 0.0)
        e_good = (4.0, 0.0)
        s_bad = (0.1, 0.0)
        e_bad = (3.9, 0.2)

        for n in [s_good, m, e_good, s_bad, e_bad]:
            G.add_node(n, tag="ref_vertex")

        G.add_edge(
            s_good,
            m,
            geometry=LineString([s_good, m]),
            length=LineString([s_good, m]).length,
            tag="ref_lines",
        )
        G.add_edge(
            m,
            e_good,
            geometry=LineString([m, e_good]),
            length=LineString([m, e_good]).length,
            tag="ref_lines",
        )
        G.add_edge(
            s_good,
            s_bad,
            geometry=LineString([s_good, s_bad]),
            length=LineString([s_good, s_bad]).length,
            tag="interconnect",
        )
        G.add_edge(
            e_bad,
            e_good,
            geometry=LineString([e_bad, e_good]),
            length=LineString([e_bad, e_good]).length,
            tag="interconnect",
        )

        thematic = LineString([(0.0, 0.0), (3.95, 0.18)])
        result = find_best_path_in_network(
            thematic,
            G,
            snap_strategy=SnapStrategy.NO_PREFERENCE,
            tolerance=1.0,
        )

        self.assertIsNotNone(result)
        self.assertEqual(list(result.coords), [s_bad, s_good, m, e_good, e_bad])
