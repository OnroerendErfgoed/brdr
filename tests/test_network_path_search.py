"""Faster network path search (#405) and the shared search config (#406)."""

import math
import random
from unittest.mock import patch

import networkx as nx
import pytest
from shapely import LineString, Point, get_coordinates

from brdr.graph import paths as graph_paths
from brdr.configs import ProcessorConfig
from brdr.enums import SnapStrategy
from brdr.geometry_utils import total_vertex_distance
from brdr.graph_backend import (
    NodeNotFound,
    NoPath,
    _yen_shortest_simple_paths,
    all_simple_paths_within_budget,
    is_backend_available,
    new_graph,
    shortest_simple_paths,
)
from brdr.graph.paths import find_best_path_in_network
from brdr.processor import AnchorGeometryProcessor
from brdr.processor.network import _MAX_DFS_STEPS

BACKENDS = [
    "networkx",
    pytest.param(
        "rustworkx",
        marks=pytest.mark.skipif(
            not is_backend_available("rustworkx"), reason="rustworkx not installed"
        ),
    ),
]


def _take(paths, k):
    taken = []
    try:
        for path in paths:
            taken.append(path)
            if len(taken) >= k:
                break
    except NoPath:
        taken.append("no path")
    return taken


def _random_case(seed):
    rnd = random.Random(seed)
    directed = rnd.random() < 0.4
    n = rnd.randint(2, 25)
    graph = nx.gnp_random_graph(n, rnd.uniform(0.1, 0.4), seed=seed, directed=directed)
    integer_weights = rnd.random() < 0.5  # many equal path lengths (ties)
    for _, _, data in graph.edges(data=True):
        data["length"] = rnd.randint(1, 3) if integer_weights else rnd.uniform(0.1, 5)
    return graph, rnd.randrange(n), rnd.randrange(n), rnd


@pytest.mark.parametrize("seed", range(150))
def test_yen_yields_the_paths_of_networkx_in_the_same_order(seed):
    graph, source, target, rnd = _random_case(seed)
    if seed % 3 == 0:
        weight = "length"
    else:

        def weight(u, v, data):
            # depends on the direction in which the edge is asked
            return data["length"] * (1.3 if u < v else 0.7)

    if seed % 2:
        # subgraph view, as made by the path-search corridor
        keep = [node for node in graph if rnd.random() < 0.8] + [source, target]
        graph = graph.subgraph(keep)
    expected = _take(nx.shortest_simple_paths(graph, source, target, weight), 60)
    actual = _take(_yen_shortest_simple_paths(graph, source, target, weight), 60)
    assert actual == expected


def test_yen_raises_lazily_like_networkx():
    graph = nx.Graph()
    graph.add_edge(0, 1, length=1.0)
    graph.add_node(2)
    paths = shortest_simple_paths(graph, 0, 99, weight="length")  # no error yet
    with pytest.raises(NodeNotFound):
        next(paths)
    with pytest.raises(NoPath):
        next(shortest_simple_paths(graph, 0, 2, weight="length"))


def _ladder(rungs):
    graph = nx.Graph()
    for i in range(rungs):
        for y in (0, 1):
            graph.add_edge((i, y), (i + 1, y), length=1.0)
        graph.add_edge((i, 0), (i, 1), length=1.0)
    graph.add_edge((rungs, 0), (rungs, 1), length=1.0)
    return graph


def test_all_simple_paths_within_budget_lists_all_paths():
    graph = _ladder(2)
    paths = all_simple_paths_within_budget(graph, (0, 0), (2, 0), 50, 1000)
    expected = list(nx.all_simple_paths(graph, (0, 0), (2, 0)))
    assert sorted(map(tuple, paths)) == sorted(map(tuple, expected))


def test_all_simple_paths_within_budget_gives_up():
    graph = _ladder(12)  # 2**12 paths between the ends of a rail
    assert all_simple_paths_within_budget(graph, (0, 0), (12, 0), 50, 10**6) is None
    assert all_simple_paths_within_budget(graph, (0, 0), (12, 0), 10**6, 100) is None


def test_all_simple_paths_within_budget_edge_cases():
    graph = _ladder(1)
    assert all_simple_paths_within_budget(graph, (0, 0), (0, 0), 50, 100) == []
    graph.add_node((9, 9))
    assert all_simple_paths_within_budget(graph, (0, 0), (9, 9), 50, 100) == []
    with pytest.raises(NodeNotFound):
        all_simple_paths_within_budget(graph, (0, 0), (7, 7), 50, 100)
    directed = nx.DiGraph([((0, 0), (1, 0)), ((1, 0), (2, 0))])
    assert all_simple_paths_within_budget(directed, (2, 0), (0, 0), 50, 100) == []


def _detour_graph(backend):
    """Three routes from (0, 0) to (30, 0): straight, or over (15, 2) or (15, -4)."""
    graph = new_graph(backend=backend)
    for u, v in [
        ((0.0, 0.0), (10.0, 0.0)),
        ((10.0, 0.0), (20.0, 0.0)),
        ((20.0, 0.0), (30.0, 0.0)),
        ((10.0, 0.0), (15.0, 2.0)),
        ((15.0, 2.0), (20.0, 0.0)),
        ((10.0, 0.0), (15.0, -4.0)),
        ((15.0, -4.0), (20.0, 0.0)),
    ]:
        graph.add_edge(u, v, length=math.dist(u, v), tag="ref_lines")
    return graph


@pytest.mark.parametrize("backend", BACKENDS)
@pytest.mark.parametrize("weight", ["length", "closeness"])
def test_depth_first_try_gives_the_result_of_yen(backend, weight, monkeypatch):
    line = LineString([(0, 0.5), (14, 1.8), (16, 1.8), (30, 0.5)])
    kwargs = dict(
        snap_strategy=SnapStrategy.NO_PREFERENCE,
        tolerance=1.0,
        max_paths=50,
        weight=weight,
    )
    with_yen = find_best_path_in_network(line, _detour_graph(backend), **kwargs)
    assert list(with_yen.coords)[2] == (15.0, 2.0)

    def no_yen(*args, **kwargs):
        raise AssertionError("Yen should not run")

    monkeypatch.setattr(graph_paths, "shortest_simple_paths", no_yen)
    depth_first = find_best_path_in_network(
        line,
        _detour_graph(backend),
        max_dfs_steps=_MAX_DFS_STEPS,
        max_spur_searches=1,
        **kwargs,
    )
    assert depth_first.equals(with_yen)


def test_depth_first_try_falls_back_to_yen_on_a_meshed_network(monkeypatch):
    tried = []
    original = graph_paths.shortest_simple_paths

    def counting(*args, **kwargs):
        for path in original(*args, **kwargs):
            tried.append(path)
            yield path

    monkeypatch.setattr(graph_paths, "shortest_simple_paths", counting)
    graph = new_graph(backend="networkx")
    for u, v, data in _ladder(20).edges(data=True):
        graph.add_edge((float(u[0]), float(u[1])), (float(v[0]), float(v[1])), **data)
    result = find_best_path_in_network(
        LineString([(0, 0.2), (20, 0.2)]),
        graph,
        snap_strategy=SnapStrategy.NO_PREFERENCE,
        tolerance=1.0,
        max_paths=50,
        weight="closeness",
        max_dfs_steps=_MAX_DFS_STEPS,
    )
    assert len(tried) == 50
    assert result.equals(LineString([(0, 0), (20, 0)]))


def _total_vertex_distance_per_point(geom1, geom2, bidirectional=True):
    vertices1 = get_coordinates(geom1)
    total = 0.0
    for pt in vertices1:
        total += Point(pt).distance(geom2)
    count = len(vertices1)
    if bidirectional:
        total_2 = 0.0
        vertices2 = get_coordinates(geom2)
        for pt in vertices2:
            total_2 += Point(pt).distance(geom1)
        total += total_2
        count += len(vertices2)
    return total / count


@pytest.mark.parametrize("seed", range(20))
@pytest.mark.parametrize("bidirectional", [True, False])
def test_total_vertex_distance_is_the_same_float_as_per_point(seed, bidirectional):
    rnd = random.Random(seed)

    def line():
        return LineString(
            [
                (173000 + rnd.uniform(0, 500), 170000 + rnd.uniform(0, 50))
                for _ in range(rnd.randint(2, 80))
            ]
        )

    geom1 = line()
    geom2 = line() if seed % 2 else geom1.buffer(2.5)
    assert total_vertex_distance(
        geom1, geom2, bidirectional
    ) == _total_vertex_distance_per_point(geom1, geom2, bidirectional)


def _anchor_search_kwargs(config, relevant_distance=2.0):
    processor = AnchorGeometryProcessor(config=config)
    graph = processor._build_reference_graph(
        [LineString([(0, 0), (5, 0)]), LineString([(5, 0), (10, 0)])]
    )
    calls = []

    def _echo_segment(segment_geom, graph_obj, **kwargs):
        calls.append(kwargs)
        return segment_geom

    with patch(
        "brdr.processor.anchor.find_best_path_in_network", side_effect=_echo_segment
    ):
        processor._align_linestring_anchor_routing(
            LineString([(0, 0), (10, 0)]), graph, relevant_distance=relevant_distance
        )
    assert calls
    return calls[0]


def test_anchor_uses_the_shared_search_defaults():
    kwargs = _anchor_search_kwargs(ProcessorConfig())
    # the values of the former module constants of anchor.py
    assert kwargs["corridor_distance"] == 4.0
    assert kwargs["max_paths"] == 50
    assert kwargs["weight"] == "length"
    assert kwargs["max_spur_searches"] is None


def test_anchor_reads_the_network_search_config():
    config = ProcessorConfig(network_max_paths=7, network_corridor_factor=3.0)
    kwargs = _anchor_search_kwargs(config, relevant_distance=4.0)
    assert kwargs["max_paths"] == 7
    assert kwargs["corridor_distance"] == 12.0
    # minimum corridor
    assert _anchor_search_kwargs(config, 0.1)["corridor_distance"] == 2.0
    kwargs = _anchor_search_kwargs(
        ProcessorConfig(network_max_paths=None, network_corridor_factor=None)
    )
    assert kwargs["max_paths"] is None
    assert kwargs["corridor_distance"] is None
