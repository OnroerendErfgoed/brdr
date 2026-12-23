"""Path search of the Network processors on long lines (issue #275)."""

import logging
import math
import random
import time

import pytest
from shapely import LineString, MultiLineString, Polygon, from_wkt

from brdr.graph import paths as graph_paths
from brdr.aligner import Aligner
from brdr.configs import ProcessorConfig
from brdr.constants import REMARK_FIELD_NAME
from brdr.enums import ProcessRemark, SnapStrategy
from brdr.geometry_utils import total_vertex_distance
from brdr.graph_backend import is_backend_available, new_graph
from brdr.graph.build import build_custom_network
from brdr.graph.paths import _closeness_weight
from brdr.graph.paths import find_best_path_in_network
from brdr.loader import DictLoader
from brdr.processor import DirectedNetworkGeometryProcessor
from brdr.processor import NetworkGeometryProcessor
from brdr.processor import network as network_module
from brdr.processor.network import (
    _MAX_DFS_STEPS,
    _MAX_SPUR_SEARCHES,
    _path_search_options,
)

BACKENDS = [
    pytest.param(
        "rustworkx",
        marks=pytest.mark.skipif(
            not is_backend_available("rustworkx"), reason="rustworkx not installed"
        ),
    ),
    "networkx",
]


def _add_edge(graph, u, v):
    graph.add_edge(u, v, length=math.dist(u, v), tag="ref_lines")


def _tent_graph(backend):
    """Two routes from (0, 0) to (10, 0): straight, or over the apex (5, 3)."""
    graph = new_graph(backend=backend)
    for u, v in [((0.0, 0.0), (10.0, 0.0)), ((0.0, 0.0), (5.0, 3.0))]:
        _add_edge(graph, u, v)
    _add_edge(graph, (5.0, 3.0), (10.0, 0.0))
    return graph


def _ladder_graph(rungs, backend, spacing=1.0, width=1.0):
    """A ladder along the x-axis: 2**rungs simple paths between its ends."""
    graph = new_graph(backend=backend)
    for i in range(rungs):
        for y in (0.0, width):
            _add_edge(graph, (i * spacing, y), ((i + 1) * spacing, y))
        _add_edge(graph, (i * spacing, 0.0), (i * spacing, width))
    _add_edge(graph, (rungs * spacing, 0.0), (rungs * spacing, width))
    return graph


def _parcel_grid(nx_, ny_, cell=10.0, jitter=1.5, seed=1):
    rnd = random.Random(seed)
    pts = {
        (i, j): (
            i * cell + rnd.uniform(-jitter, jitter),
            j * cell + rnd.uniform(-jitter, jitter),
        )
        for i in range(nx_ + 1)
        for j in range(ny_ + 1)
    }
    return {
        f"p{i}_{j}": Polygon(
            [pts[i, j], pts[i + 1, j], pts[i + 1, j + 1], pts[i, j + 1]]
        )
        for i in range(nx_)
        for j in range(ny_)
    }


def _wiggly_line(length, y0=40.0, step=10.0, seed=2):
    rnd = random.Random(seed)
    xs = [5.0 + k * step for k in range(int(length / step) + 1)]
    return LineString(
        [(x, y0 + 6 * math.sin(x / 90.0) + rnd.uniform(-1.5, 1.5)) for x in xs]
    )


class _MaxPathsWarnings(logging.Handler):
    def __init__(self):
        super().__init__()
        self.count = 0

    def emit(self, record):
        if "max paths tested" in record.getMessage():
            self.count += 1


def _align(processor_cls, line, reference, rd, **config):
    aligner = Aligner(
        processor=processor_cls(config=ProcessorConfig(**config)),
        crs="EPSG:31370",
    )
    aligner.load_thematic_data(DictLoader({"line": line}))
    aligner.load_reference_data(DictLoader(reference))
    handler = _MaxPathsWarnings()
    logger = logging.getLogger("BRDR")
    logger.addHandler(handler)
    try:
        start = time.perf_counter()
        result = aligner.process(relevant_distances=[rd]).get_results(aligner=aligner)
        seconds = time.perf_counter() - start
    finally:
        logger.removeHandler(handler)
    return result["line"][rd]["result"], seconds, handler.count


def test_path_search_options_defaults():
    options = _path_search_options(ProcessorConfig(), 3.0)
    assert options == {
        "corridor_distance": 6.0,
        "max_paths": 50,
        "weight": "closeness",
        "max_spur_searches": _MAX_SPUR_SEARCHES,
        "max_dfs_steps": _MAX_DFS_STEPS,
        "path_scoring": "distance",
    }


def test_path_search_options_minimum_corridor():
    assert _path_search_options(ProcessorConfig(), 0.5)["corridor_distance"] == 2.0


def test_path_search_options_from_config():
    config = ProcessorConfig(network_max_paths=7, network_corridor_factor=3.0)
    options = _path_search_options(config, 4.0)
    assert options["max_paths"] == 7
    assert options["corridor_distance"] == 12.0


def test_path_search_options_none_restores_old_search():
    config = ProcessorConfig(network_max_paths=None, network_corridor_factor=None)
    options = _path_search_options(config, 4.0)
    assert options["max_paths"] is None
    assert options["corridor_distance"] is None


@pytest.mark.parametrize("backend", BACKENDS)
def test_closeness_weight_tries_the_path_along_the_line_first(backend):
    line = LineString([(0, 0), (5, 3), (10, 0)])
    kwargs = dict(snap_strategy=SnapStrategy.NO_PREFERENCE, tolerance=1.0)
    by_length = find_best_path_in_network(
        line, _tent_graph(backend), max_paths=1, weight="length", **kwargs
    )
    by_closeness = find_best_path_in_network(
        line, _tent_graph(backend), max_paths=1, weight="closeness", **kwargs
    )
    assert list(by_length.coords) == [(0, 0), (10, 0)]
    assert list(by_closeness.coords) == [(0, 0), (5, 3), (10, 0)]


@pytest.mark.parametrize("backend", BACKENDS)
def test_closeness_weight_of_an_edge(backend):
    graph = _tent_graph(backend)
    weight = _closeness_weight(graph, LineString([(0, 0), (10, 0)]))
    # on the line: only the small base distance counts
    assert weight((0.0, 0.0), (10.0, 0.0), {}) == pytest.approx(10 * 0.01)
    # both directions of an undirected edge
    apex_edge = weight((5.0, 3.0), (0.0, 0.0), {})
    assert apex_edge == weight((0.0, 0.0), (5.0, 3.0), {})
    # mean distance of the edge to the line is 1.5 (Simpson: (0 + 4*1.5 + 3)/6)
    assert apex_edge == pytest.approx(math.dist((0, 0), (5, 3)) * (1.5 + 0.01))


@pytest.mark.parametrize("backend", BACKENDS)
def test_max_spur_searches_limits_the_candidate_paths(backend, monkeypatch):
    tried = []
    original = graph_paths.shortest_simple_paths

    def counting(*args, **kwargs):
        for path in original(*args, **kwargs):
            tried.append(path)
            yield path

    monkeypatch.setattr(graph_paths, "shortest_simple_paths", counting)
    line = LineString([(0, 0.2), (20, 0.2)])
    kwargs = dict(
        snap_strategy=SnapStrategy.NO_PREFERENCE,
        tolerance=1.0,
        max_paths=50,
        weight="closeness",
    )

    result = find_best_path_in_network(line, _ladder_graph(20, backend), **kwargs)
    unbounded = len(tried)
    assert 1 < unbounded <= kwargs["max_paths"]
    # the bottom rail is closest to the line
    assert result.equals(LineString([(0, 0), (20, 0)]))

    tried.clear()
    result = find_best_path_in_network(
        line, _ladder_graph(20, backend), max_spur_searches=50, **kwargs
    )
    # Regression #275: the spur-search budget stops the candidate search early
    # (fewer candidate paths than unbounded) and the best path is still found.
    # The exact count depends on Yen's accounting and is not pinned.
    assert 1 <= len(tried) < unbounded
    assert result.equals(LineString([(0, 0), (20, 0)]))


@pytest.mark.parametrize(
    "max_paths, max_dfs_steps, expected",
    [
        # few paths: the budgeted depth-first search lists them all, no Yen
        (50, _MAX_DFS_STEPS, {"all_simple_paths_within_budget"}),
        # budget too small: Yen
        (50, 5, {"all_simple_paths_within_budget", "shortest_simple_paths"}),
        # brdr 0.19 search
        (None, _MAX_DFS_STEPS, {"all_simple_paths"}),
    ],
)
def test_network_max_paths_selects_the_search(
    max_paths, max_dfs_steps, expected, monkeypatch
):
    calls = []
    for name in (
        "all_simple_paths",
        "all_simple_paths_within_budget",
        "shortest_simple_paths",
    ):
        original = getattr(graph_paths, name)

        def spy(*args, _name=name, _original=original, **kwargs):
            calls.append(_name)
            return _original(*args, **kwargs)

        monkeypatch.setattr(graph_paths, name, spy)
    monkeypatch.setattr(network_module, "_MAX_DFS_STEPS", max_dfs_steps)

    reference = _parcel_grid(6, 3)
    line = LineString([(2, 11), (30, 12), (55, 9)])
    result, _, warnings = _align(
        NetworkGeometryProcessor,
        line,
        reference,
        3,
        network_max_paths=max_paths,
        network_corridor_factor=None if max_paths is None else 2.0,
    )
    assert not result.is_empty
    assert set(calls) == expected
    assert warnings == 0


@pytest.mark.skipif(
    not is_backend_available("rustworkx"), reason="rustworkx not installed"
)
@pytest.mark.parametrize(
    "processor_cls", [NetworkGeometryProcessor, DirectedNetworkGeometryProcessor]
)
def test_rustworkx_backend_gives_the_same_result_as_networkx(processor_cls):
    # networkx is the reference implementation; comparing it with itself would
    # prove nothing, so only the rustworkx backend is parametrized.
    reference = _parcel_grid(30, 9)
    line = _wiggly_line(280)
    result, _, warnings = _align(
        processor_cls, line, reference, 8, network_graph_backend="rustworkx"
    )
    reference_result, _, reference_warnings = _align(
        processor_cls, line, reference, 8, network_graph_backend="networkx"
    )
    assert warnings == 0 and reference_warnings == 0
    assert not result.is_empty
    assert result.equals(reference_result)


@pytest.mark.slow
@pytest.mark.parametrize("backend", BACKENDS)
def test_long_line_on_dense_network(backend):
    """
    Benchmark case of issue #275: a 1.2 km line over a 10 m parcel grid with
    a relevant distance of 20 m. The depth-first search of brdr 0.19 did not
    finish in 15 minutes; the shortest-first search takes a few seconds.
    """
    reference = _parcel_grid(125, 9)
    line = _wiggly_line(1200)
    rd = 20.0
    result, seconds, warnings = _align(
        NetworkGeometryProcessor, line, reference, rd, network_graph_backend=backend
    )
    assert warnings == 0
    # generous wall-clock bound (a few seconds in practice; the depth-first
    # search did not finish in 15 minutes): only in the slow lane, so no flakiness
    assert seconds < 60
    assert result.hausdorff_distance(line) <= rd
    # follows the line: the mean vertex distance is a fraction of rd
    assert total_vertex_distance(result, line) < 0.25 * rd


@pytest.mark.parametrize("length, rd", [(150, 2), (600, 5)])
def test_directed_network_bridges_gaps_in_the_reference(length, rd):
    """
    Issue #404: where the line is farther than rd from the reference, the
    directed graph (reference and connector edges only) has a gap, so there
    was no directed path and the result was empty. The parts of the line in
    those gaps now bridge them, in the direction of the line.
    """
    reference = _parcel_grid(length // 10 + 5, 9)
    line = _wiggly_line(length)
    directed, _, _ = _align(DirectedNetworkGeometryProcessor, line, reference, rd)
    undirected, _, _ = _align(NetworkGeometryProcessor, line, reference, rd)
    assert not directed.is_empty
    assert directed.geom_type == "LineString"
    assert directed.hausdorff_distance(line) <= 1.1 * rd
    # Regression #404 was an empty directed result (asserted above). The
    # directed result must follow the line about as well as the undirected one;
    # it may be better, so only a clearly worse fit fails (no equality).
    assert (
        total_vertex_distance(directed, line)
        <= total_vertex_distance(undirected, line) + 0.1 * rd
    )


@pytest.mark.parametrize("keep_theme_edges", [False, True])
def test_directed_graph_theme_edges_follow_the_line(keep_theme_edges):
    # the reference ends at x=10 and starts again at x=20: the line is far
    # from the reference in between
    line = LineString([(0, 0), (30, 0)])
    reference = MultiLineString([[(0, 0.5), (10, 0.5)], [(20, 0.5), (30, 0.5)]])
    graph = build_custom_network(
        input_geometry=line,
        theme_multiline=MultiLineString([[(11, 0), (19, 0)]]),
        reference=reference,
        reference_intersection=reference,
        relevant_distance=1.0,
        directed=True,
        keep_theme_edges_when_directed=keep_theme_edges,
    )
    theme_edges = [
        (u, v)
        for u, v, d in graph.edges(data=True)
        if d.get("tag") in ("theme_lines", "connection_pseudo_theme_vertex_removed")
    ]
    if not keep_theme_edges:
        assert theme_edges == []
    else:
        assert theme_edges
        # only in the direction of the line
        assert all(u[0] < v[0] for u, v in theme_edges)


def test_directed_network_without_path_returns_the_original(monkeypatch):
    """Issue #404: no directed path at all gives the original line + remark."""
    monkeypatch.setattr(
        DirectedNetworkGeometryProcessor,
        "_get_processed_network_path",
        lambda self, **kwargs: None,
    )
    reference = _parcel_grid(6, 3)
    line = LineString([(2, 11), (30, 12), (55, 9)])
    aligner = Aligner(
        processor=DirectedNetworkGeometryProcessor(config=ProcessorConfig()),
        crs="EPSG:31370",
    )
    aligner.load_thematic_data(DictLoader({"line": line}))
    aligner.load_reference_data(DictLoader(reference))
    result = aligner.process(relevant_distances=[3]).get_results(aligner=aligner)
    assert result["line"][3]["result"].equals(line)
    remarks = result["line"][3]["properties"][REMARK_FIELD_NAME]
    assert ProcessRemark.NO_DIRECTED_PATH_ORIGINAL_RETURNED in remarks


def test_network_without_path_returns_the_original_line():
    """Issue #419: undirected graph, no path found: original line + remark.

    At a relevant distance of exactly 2.0 the reference corner (-0.2, 12.2) lies
    on the buffer boundary of the line end; there was no path and the result
    was empty (INVALID_EMPTY_RETURNED).
    """
    reference = {
        "R1": from_wkt("POLYGON ((-0.2 0.2, 9.6 0.2, 11.8 12.2, -0.2 12.2, -0.2 0.2))"),
        "R2": from_wkt(
            "POLYGON ((-0.2 12.2, 11.8 12.2, 8.8 20.2, -0.2 20.2, -0.2 12.2))"
        ),
    }
    line = from_wkt("LINESTRING (9.2 0, 0 0, 0 10.2)")
    for rd in (1.5, 2.0, 2.5):
        aligner = Aligner(
            crs="EPSG:31370", processor=NetworkGeometryProcessor(ProcessorConfig())
        )
        aligner.load_thematic_data(DictLoader({"L": line}))
        aligner.load_reference_data(DictLoader(reference))
        r = aligner.process(relevant_distances=[rd]).results["L"][rd]
        assert not r["result"].is_empty
        remarks = r["properties"][REMARK_FIELD_NAME]
        assert ProcessRemark.INVALID_EMPTY_RETURNED not in remarks
        if rd == 2.0:
            assert r["result"].equals(line)
            assert ProcessRemark.NO_NETWORK_PATH_ORIGINAL_RETURNED in remarks
        else:
            assert ProcessRemark.NO_NETWORK_PATH_ORIGINAL_RETURNED not in remarks
