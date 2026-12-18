"""Path search of the Network processors on long lines (issue #275)."""

import logging
import math
import random
import time

import pytest
from shapely import LineString, Polygon

from brdr import graph_utils
from brdr.aligner import Aligner
from brdr.configs import ProcessorConfig
from brdr.enums import SnapStrategy
from brdr.geometry_utils import total_vertex_distance
from brdr.graph_backend import is_backend_available, new_graph
from brdr.graph_utils import _closeness_weight, find_best_path_in_network
from brdr.loader import DictLoader
from brdr.processor import DirectedNetworkGeometryProcessor
from brdr.processor import NetworkGeometryProcessor
from brdr.processor.network import _MAX_SPUR_SEARCHES, _path_search_options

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
    original = graph_utils.shortest_simple_paths

    def counting(*args, **kwargs):
        for path in original(*args, **kwargs):
            tried.append(path)
            yield path

    monkeypatch.setattr(graph_utils, "shortest_simple_paths", counting)
    line = LineString([(0, 0.2), (20, 0.2)])
    kwargs = dict(
        snap_strategy=SnapStrategy.NO_PREFERENCE,
        tolerance=1.0,
        max_paths=50,
        weight="closeness",
    )

    result = find_best_path_in_network(line, _ladder_graph(20, backend), **kwargs)
    assert len(tried) == 50
    # the bottom rail is closest to the line
    assert result.equals(LineString([(0, 0), (20, 0)]))

    tried.clear()
    result = find_best_path_in_network(
        line, _ladder_graph(20, backend), max_spur_searches=50, **kwargs
    )
    # 21 + 21 shortest-path searches stay within the budget, so a third path
    # is searched; after it the budget is spent
    assert len(tried) == 3
    assert result.equals(LineString([(0, 0), (20, 0)]))


@pytest.mark.parametrize("max_paths", [50, None])
def test_network_max_paths_selects_the_search(max_paths, monkeypatch):
    calls = []
    for name in ("all_simple_paths", "shortest_simple_paths"):
        original = getattr(graph_utils, name)

        def spy(*args, _name=name, _original=original, **kwargs):
            calls.append(_name)
            return _original(*args, **kwargs)

        monkeypatch.setattr(graph_utils, name, spy)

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
    expected = "shortest_simple_paths" if max_paths else "all_simple_paths"
    assert set(calls) == {expected}
    assert warnings == 0


@pytest.mark.parametrize("backend", BACKENDS)
@pytest.mark.parametrize(
    "processor_cls", [NetworkGeometryProcessor, DirectedNetworkGeometryProcessor]
)
def test_network_backends_give_the_same_result(processor_cls, backend):
    reference = _parcel_grid(30, 9)
    line = _wiggly_line(280)
    result, _, warnings = _align(
        processor_cls, line, reference, 8, network_graph_backend=backend
    )
    reference_result, _, _ = _align(
        processor_cls, line, reference, 8, network_graph_backend="networkx"
    )
    assert warnings == 0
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
    assert seconds < 60
    assert result.hausdorff_distance(line) <= rd
    # follows the line: the mean vertex distance is a fraction of rd
    assert total_vertex_distance(result, line) < 0.25 * rd
