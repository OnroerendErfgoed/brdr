import copy
import logging
import math
import pickle
import random

import networkx as nx
import pytest

import brdr.graph_backend as gb
from brdr.configs import ProcessorConfig
from brdr.graph_backend import (
    Graph,
    NoPath,
    NodeNotFound,
    _materialize_rustworkx_graph,
    all_simple_paths,
    astar_path,
    backend_name,
    has_path,
    is_backend_available,
    new_graph,
    relabel_nodes,
    resolve_backend,
    shortest_path,
    shortest_path_length,
    single_source_dijkstra_path_length,
)

requires_rustworkx = pytest.mark.skipif(
    not is_backend_available("rustworkx"), reason="rustworkx is not installed"
)
BACKENDS = ["networkx", pytest.param("rustworkx", marks=requires_rustworkx)]


@pytest.fixture
def without_rustworkx(monkeypatch):
    """Simulate an environment without rustworkx (e.g. WebAssembly)."""
    monkeypatch.setattr(gb, "rx", None)
    monkeypatch.setattr(gb, "_warned_fallbacks", set())


def _sample_graph(backend, directed=False):
    graph = new_graph(backend=backend, directed=directed)
    for u, v, length in [
        ("A", "B", 2.0),
        ("B", "C", 3.0),
        ("A", "D", 1.0),
        ("D", "C", 4.5),
    ]:
        graph.add_edge(u, v, length=length)
    graph.add_node("Z")  # isolated
    return graph


# --------------------------------------------------------------------------
# Backend selection and fallback
# --------------------------------------------------------------------------


def test_processor_config_defaults_to_auto_backend():
    assert ProcessorConfig().network_graph_backend == "auto"


@requires_rustworkx
def test_auto_backend_uses_rustworkx_when_installed():
    graph = new_graph()

    assert backend_name(graph) == "rustworkx"
    assert not graph.is_directed()


def test_auto_backend_falls_back_to_networkx_without_rustworkx(
    without_rustworkx, caplog
):
    with caplog.at_level(logging.WARNING, logger="BRDR"):
        graph = new_graph()

    assert backend_name(graph) == "networkx"
    assert not caplog.records  # falling back from "auto" is silent


def test_explicit_rustworkx_falls_back_with_single_warning(without_rustworkx, caplog):
    with caplog.at_level(logging.WARNING, logger="BRDR"):
        first = new_graph(backend="rustworkx")
        second = new_graph(backend="rustworkx")

    assert backend_name(first) == backend_name(second) == "networkx"
    assert len([r for r in caplog.records if "rustworkx" in r.getMessage()]) == 1


def test_path_searches_work_without_rustworkx(without_rustworkx):
    graph = _sample_graph("rustworkx")

    assert shortest_path(graph, "A", "C", weight="length") == ["A", "B", "C"]
    assert shortest_path_length(graph, "A", "C", weight="length") == 5.0
    assert has_path(graph, "A", "C")
    assert not has_path(graph, "A", "Z")


def test_processor_works_without_rustworkx(without_rustworkx):
    from shapely.geometry import LineString

    from brdr.processor import AnchorGeometryProcessor

    processor = AnchorGeometryProcessor(
        config=ProcessorConfig(network_graph_backend="rustworkx")
    )
    graph = processor._build_reference_graph([LineString([(0, 0), (10, 0)])])

    assert backend_name(graph) == "networkx"


def test_unsupported_backend_is_rejected():
    with pytest.raises(ValueError):
        new_graph(backend="igraph")


def test_graph_constructor_accepts_explicit_backend():
    assert backend_name(Graph(backend="networkx")) == "networkx"


def test_resolve_backend_never_returns_auto():
    assert resolve_backend("auto") in {"networkx", "rustworkx"}
    assert resolve_backend(None) == resolve_backend("auto")


def test_plain_networkx_graph_uses_networkx():
    assert backend_name(nx.Graph()) == "networkx"


@requires_rustworkx
def test_graph_copy_and_to_undirected_preserve_backend():
    graph = new_graph(directed=True, backend="rustworkx")
    graph.add_edge("a", "b", length=1.0)

    copied = graph.copy()
    undirected = graph.to_undirected()

    assert backend_name(copied) == "rustworkx"
    assert copied.is_directed()
    assert backend_name(undirected) == "rustworkx"
    assert not undirected.is_directed()


# --------------------------------------------------------------------------
# Both backends return the same results (NetworkX semantics)
# --------------------------------------------------------------------------


@pytest.mark.parametrize("backend", BACKENDS)
def test_basic_queries(backend):
    graph = _sample_graph(backend)

    assert has_path(graph, "A", "C")
    assert shortest_path(graph, "A", "C", weight="length") == ["A", "B", "C"]
    assert shortest_path_length(graph, "A", "C", weight="length") == 5.0
    assert shortest_path_length(graph, "A", "C") == 2
    assert astar_path(
        graph,
        "A",
        "C",
        heuristic=lambda _a, _b: 0.0,
        weight=lambda u, v, d: d["length"],
    ) == ["A", "B", "C"]


@pytest.mark.parametrize("backend", BACKENDS)
def test_source_equals_target(backend):
    graph = _sample_graph(backend)

    assert shortest_path(graph, "A", "A", weight="length") == ["A"]
    assert shortest_path_length(graph, "A", "A", weight="length") == 0
    assert astar_path(graph, "A", "A", weight="length") == ["A"]
    assert has_path(graph, "A", "A")


@pytest.mark.parametrize("backend", BACKENDS)
def test_single_source_lengths_include_source(backend):
    graph = _sample_graph(backend)

    assert single_source_dijkstra_path_length(graph, "A", weight="length") == {
        "A": 0,
        "D": 1.0,
        "B": 2.0,
        "C": 5.0,
    }
    assert single_source_dijkstra_path_length(graph, "Z", weight="length") == {"Z": 0}


@pytest.mark.parametrize("backend", BACKENDS)
def test_unreachable_and_missing_nodes(backend):
    graph = _sample_graph(backend, directed=True)

    assert not has_path(graph, "C", "A")
    assert not has_path(graph, "A", "missing")
    with pytest.raises(NoPath):
        shortest_path(graph, "C", "A", weight="length")
    with pytest.raises(NoPath):
        shortest_path_length(graph, "C", "A", weight="length")
    with pytest.raises(NoPath):
        astar_path(graph, "C", "A", weight="length")
    with pytest.raises(NodeNotFound):
        shortest_path(graph, "missing", "A", weight="length")


@pytest.mark.parametrize("backend", BACKENDS)
def test_all_simple_paths_cutoff_counts_edges(backend):
    graph = _sample_graph(backend)

    paths = sorted(map(tuple, all_simple_paths(graph, "A", "C", cutoff=2)))

    assert paths == [("A", "B", "C"), ("A", "D", "C")]
    assert list(all_simple_paths(graph, "A", "C", cutoff=1)) == []


@pytest.mark.parametrize("backend", BACKENDS)
def test_weight_function_returning_none_hides_edge(backend):
    graph = _sample_graph(backend)

    def weight(u, v, data):
        return None if {u, v} == {"A", "B"} else data["length"]

    assert shortest_path(graph, "A", "C", weight=weight) == ["A", "D", "C"]
    assert shortest_path_length(graph, "A", "C", weight=weight) == 5.5


@pytest.mark.parametrize("backend", BACKENDS)
def test_weight_function_sees_direction_of_travel_on_undirected_graph(backend):
    graph = new_graph(backend=backend)
    graph.add_edge("A", "B")
    graph.add_edge("B", "C")
    graph.add_edge("A", "C")
    order = {"A": 0, "B": 1, "C": 2}

    def weight(u, v, _data):
        # Cheap when walking "forward" (A->B->C), expensive backwards.
        return 1.0 if order[u] < order[v] else 10.0

    assert shortest_path(graph, "C", "A", weight=weight) == ["C", "A"]
    assert shortest_path_length(graph, "C", "A", weight=weight) == 10.0
    assert shortest_path_length(graph, "A", "C", weight=weight) == 1.0


@requires_rustworkx
@pytest.mark.parametrize("directed", [False, True])
def test_random_graphs_give_same_results_on_both_backends(directed):
    rng = random.Random(42)
    for _ in range(5):
        base = nx.gnm_random_graph(
            40, 70, seed=rng.randint(0, 10**6), directed=directed
        )
        graphs = {}
        for backend in ("networkx", "rustworkx"):
            g = new_graph(backend=backend, directed=directed)
            g.add_nodes_from(base.nodes)
            for u, v in base.edges:
                g.add_edge(u, v, length=random.Random(u * 1000 + v).uniform(0.5, 5))
            graphs[backend] = g
        nxg, rxg = graphs["networkx"], graphs["rustworkx"]
        for source in range(0, 40, 7):
            nx_lengths = single_source_dijkstra_path_length(
                nxg, source, weight="length"
            )
            rx_lengths = single_source_dijkstra_path_length(
                rxg, source, weight="length"
            )
            assert nx_lengths.keys() == rx_lengths.keys()
            for target in range(40):
                assert has_path(nxg, source, target) == has_path(rxg, source, target)
                if target not in nx_lengths:
                    with pytest.raises(NoPath):
                        shortest_path_length(rxg, source, target, weight="length")
                    continue
                expected = nx_lengths[target]
                assert math.isclose(rx_lengths[target], expected)
                assert math.isclose(
                    shortest_path_length(rxg, source, target, weight="length"), expected
                )
                path = shortest_path(rxg, source, target, weight="length")
                walked = sum(rxg[a][b]["length"] for a, b in zip(path, path[1:]))
                assert math.isclose(walked, expected)


# --------------------------------------------------------------------------
# rustworkx cache
# --------------------------------------------------------------------------


@pytest.fixture
def count_materializations(monkeypatch):
    calls = {"count": 0}

    def counted(base_graph):
        calls["count"] += 1
        return _materialize_rustworkx_graph(base_graph)

    monkeypatch.setattr(gb, "_materialize_rustworkx_graph", counted)
    return calls


@requires_rustworkx
def test_rustworkx_conversion_is_cached_between_queries(count_materializations):
    graph = _sample_graph("rustworkx")

    shortest_path(graph, "A", "C", weight="length")
    shortest_path_length(graph, "A", "C", weight="length")
    has_path(graph, "A", "C")

    assert count_materializations["count"] == 1


@requires_rustworkx
def test_rustworkx_cache_is_invalidated_by_mutation(count_materializations):
    graph = _sample_graph("rustworkx")

    assert shortest_path(graph, "A", "C", weight="length") == ["A", "B", "C"]
    graph.add_edge("C", "E", length=1.0)
    assert shortest_path(graph, "A", "E", weight="length") == ["A", "B", "C", "E"]
    relabel_nodes(graph, {"E": "F"})
    assert shortest_path(graph, "A", "F", weight="length") == ["A", "B", "C", "F"]

    assert count_materializations["count"] == 3


@requires_rustworkx
def test_edge_attribute_changes_are_seen_without_invalidation():
    graph = _sample_graph("rustworkx")
    assert shortest_path(graph, "A", "C", weight="length") == ["A", "B", "C"]

    graph["A"]["B"]["length"] = 100.0

    assert shortest_path(graph, "A", "C", weight="length") == ["A", "D", "C"]


@pytest.mark.parametrize("backend", BACKENDS)
def test_subgraph_view_follows_mutations_of_base_graph(backend):
    graph = new_graph(backend=backend)
    graph.add_edge("A", "B", length=1.0)
    graph.add_edge("B", "C", length=1.0)
    graph.add_edge("A", "C", length=5.0)
    view = graph.subgraph(["A", "B", "C"])
    assert shortest_path(view, "A", "C", weight="length") == ["A", "B", "C"]

    graph.remove_edge("A", "B")

    assert shortest_path(view, "A", "C", weight="length") == ["A", "C"]


@pytest.mark.parametrize("backend", BACKENDS)
@pytest.mark.parametrize(
    "clone",
    [copy.deepcopy, lambda g: pickle.loads(pickle.dumps(g))],
    ids=["deepcopy", "pickle"],
)
def test_graph_can_be_copied_and_pickled(backend, clone):
    graph = _sample_graph(backend)
    shortest_path(graph, "A", "C", weight="length")  # fill the cache

    cloned = clone(graph)
    cloned.add_edge("C", "E", length=1.0)

    assert backend_name(cloned) == backend_name(graph)
    assert shortest_path(cloned, "A", "E", weight="length") == ["A", "B", "C", "E"]
    assert "E" not in graph
