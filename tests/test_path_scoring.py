"""Pluggable scoring of candidate paths in the network processors (#335)."""

import math
from unittest.mock import patch

import pytest
from shapely import LineString

from brdr.aligner import Aligner
from brdr.configs import ProcessorConfig
from brdr.enums import SnapStrategy
from brdr.geometry_utils import total_vertex_distance
from brdr.graph_backend import is_backend_available, new_graph
from brdr.graph_utils import find_best_path_in_network
from brdr.loader import DictLoader
from brdr.path_scoring import (
    available_path_scorers,
    combine_scorers,
    distance_score,
    frechet_score,
    get_path_scorer,
    hausdorff_score,
    register_path_scorer,
    turning_angle_score,
)
from brdr.processor import AnchorGeometryProcessor, NetworkGeometryProcessor
from brdr.processor.network import _path_search_options

BACKENDS = [
    "networkx",
    pytest.param(
        "rustworkx",
        marks=pytest.mark.skipif(
            not is_backend_available("rustworkx"), reason="rustworkx not installed"
        ),
    ),
]

ORIGINAL = LineString([(0, 0), (10, 0), (20, 0)])
# Close to the line, but jagged (shape differs: headings of +-17 degrees)
ZIGZAG = LineString([(0, 0), (5, 1.5), (10, -1.5), (15, 1.5), (20, 0)])
# Smooth and parallel to the line, 3 m away (shape follows the line)
OFFSET = LineString([(0, 0), (2, 3), (18, 3), (20, 0)])


def _two_route_graph(backend):
    graph = new_graph(backend=backend)
    for route in (ZIGZAG, OFFSET):
        coords = [(float(x), float(y)) for x, y in route.coords]
        for u, v in zip(coords, coords[1:]):
            graph.add_edge(u, v, length=math.dist(u, v), tag="ref_lines")
    return graph


def _best(scoring, backend="networkx", **kwargs):
    return find_best_path_in_network(
        ORIGINAL,
        _two_route_graph(backend),
        snap_strategy=SnapStrategy.NO_PREFERENCE,
        tolerance=0.5,
        path_scoring=scoring,
        **kwargs,
    )


def test_scorers_prefer_different_routes():
    # distance-like scores prefer the jagged route that stays close ...
    for scorer in (distance_score, hausdorff_score, frechet_score):
        assert scorer(ZIGZAG, ORIGINAL) < scorer(OFFSET, ORIGINAL)
    # ... the turning angle prefers the smooth route that has the shape
    assert turning_angle_score(OFFSET, ORIGINAL) < turning_angle_score(ZIGZAG, ORIGINAL)


@pytest.mark.parametrize("backend", BACKENDS)
@pytest.mark.parametrize(
    "search",
    [
        {"max_paths": None},
        {"max_paths": 50, "weight": "closeness"},
        {"max_paths": 50, "weight": "closeness", "max_dfs_steps": 10_000},
    ],
    ids=["depth-first", "yen", "depth-first-first"],
)
def test_shape_strategy_picks_another_path_than_distance(backend, search):
    by_distance = _best(None, backend, **search)
    assert by_distance.equals(ZIGZAG)
    assert _best("distance", backend, **search).equals(ZIGZAG)
    assert _best("hausdorff", backend, **search).equals(ZIGZAG)
    assert _best("frechet", backend, **search).equals(ZIGZAG)
    assert _best("turning_angle", backend, **search).equals(OFFSET)


def test_default_scoring_is_the_total_vertex_distance():
    assert ProcessorConfig().network_path_scoring == "distance"
    assert get_path_scorer(None) is distance_score
    assert get_path_scorer("distance") is distance_score
    for candidate in (ZIGZAG, OFFSET):
        # the very same float as the criterion of brdr 0.19
        assert distance_score(candidate, ORIGINAL) == total_vertex_distance(
            candidate, ORIGINAL
        )


def test_search_with_default_scoring_calls_total_vertex_distance(monkeypatch):
    seen = []
    original = total_vertex_distance

    def spy(a, b, *args, **kwargs):
        seen.append((a, b))
        return original(a, b, *args, **kwargs)

    # distance_score imports the function when called
    monkeypatch.setattr("brdr.geometry.shapes.total_vertex_distance", spy)
    assert _best(None).equals(ZIGZAG)
    assert len(seen) == 2
    assert all(b is ORIGINAL for _, b in seen)


def test_unknown_scoring_raises_with_the_available_names():
    with pytest.raises(ValueError, match="turning_angle"):
        _best("no_such_strategy")
    with pytest.raises(ValueError):
        get_path_scorer("nope")


def test_available_scorers():
    assert set(available_path_scorers()) >= {
        "distance",
        "hausdorff",
        "frechet",
        "turning_angle",
    }


def test_register_custom_scorer_and_use_it_from_the_config():
    def prefer_long(candidate, original):
        return -candidate.length

    register_path_scorer("test_prefer_long", prefer_long)
    try:
        assert _best("test_prefer_long").equals(OFFSET)  # 22.4 m against 20.5 m
        with pytest.raises(ValueError, match="already exists"):
            register_path_scorer("test_prefer_long", prefer_long)
        register_path_scorer("test_prefer_long", lambda c, o: c.length, True)
        assert _best("test_prefer_long").equals(ZIGZAG)
    finally:
        from brdr import path_scoring

        path_scoring._SCORERS.pop("test_prefer_long", None)
    with pytest.raises(ValueError):
        register_path_scorer("", prefer_long)


def test_a_scorer_function_can_be_given_directly():
    assert _best(lambda candidate, original: -candidate.length).equals(OFFSET)


def test_combine_scorers_weighs_distance_and_shape():
    only_distance = combine_scorers({"distance": 1.0})
    assert only_distance(ZIGZAG, ORIGINAL) == distance_score(ZIGZAG, ORIGINAL)
    # 0.1 m of mean distance per degree of heading difference: shape wins
    shape_heavy = combine_scorers({"distance": 1.0, "turning_angle": 0.1})
    assert shape_heavy(OFFSET, ORIGINAL) < shape_heavy(ZIGZAG, ORIGINAL)
    shape_light = combine_scorers({"distance": 1.0, "turning_angle": 0.001})
    assert shape_light(ZIGZAG, ORIGINAL) < shape_light(OFFSET, ORIGINAL)
    with pytest.raises(ValueError):
        combine_scorers({})


def test_turning_angle_properties():
    assert turning_angle_score(ORIGINAL, ORIGINAL) == pytest.approx(0.0)
    # position does not matter
    shifted = LineString([(x, y + 50) for x, y in ORIGINAL.coords])
    assert turning_angle_score(shifted, ORIGINAL) == pytest.approx(0.0)
    # the direction in which the candidate is stored does not matter
    assert turning_angle_score(ZIGZAG.reverse(), ORIGINAL) == pytest.approx(
        turning_angle_score(ZIGZAG, ORIGINAL)
    )
    # a turn of 90 degrees over half of the length: mean difference 45 degrees
    bent = LineString([(0, 0), (10, 0), (10, 10)])
    straight = LineString([(0, 0), (20, 0)])
    assert turning_angle_score(bent, straight) == pytest.approx(45.0)
    # wraps around +-180 degrees
    west = LineString([(0, 0), (-10, 0.001)])
    south_west = LineString([(0, 0), (-10, -0.001)])
    assert turning_angle_score(west, south_west) < 1.0


def test_path_search_options_pass_the_scoring():
    config = ProcessorConfig(network_path_scoring="frechet")
    assert _path_search_options(config, 2.0)["path_scoring"] == "frechet"
    assert _path_search_options(ProcessorConfig(), 2.0)["path_scoring"] == "distance"


def test_anchor_processor_passes_the_scoring():
    processor = AnchorGeometryProcessor(
        config=ProcessorConfig(network_path_scoring="hausdorff")
    )
    graph = processor._build_reference_graph(
        [LineString([(0, 0), (5, 0)]), LineString([(5, 0), (10, 0)])]
    )
    calls = []

    def _echo(segment, graph_obj, **kwargs):
        calls.append(kwargs)
        return segment

    with patch("brdr.processor.anchor.find_best_path_in_network", side_effect=_echo):
        processor._align_linestring_anchor_routing(
            LineString([(0, 0), (10, 0)]), graph, relevant_distance=2.0
        )
    assert calls and calls[0]["path_scoring"] == "hausdorff"


# For the processors: two routes on either side of the line that do not cross
# it or each other, so the network has no nodes besides their vertices.
JAGGED_ABOVE = LineString([(0, 0), (5, 3), (10, 0.5), (15, 3), (20, 0)])
SMOOTH_BELOW = LineString([(0, 0), (3, -3), (17, -3), (20, 0)])


@pytest.mark.parametrize(
    "scoring, expected",
    [("distance", JAGGED_ABOVE), ("turning_angle", SMOOTH_BELOW)],
)
def test_network_processor_uses_the_configured_scoring(scoring, expected):
    aligner = Aligner(
        processor=NetworkGeometryProcessor(
            config=ProcessorConfig(network_path_scoring=scoring)
        ),
        crs="EPSG:31370",
    )
    aligner.load_thematic_data(DictLoader({"line": ORIGINAL}))
    aligner.load_reference_data(
        DictLoader({"above": JAGGED_ABOVE, "below": SMOOTH_BELOW})
    )
    result = aligner.process(relevant_distances=[4]).get_results(aligner=aligner)
    assert result["line"][4]["result"].equals(expected)
