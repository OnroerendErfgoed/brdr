"""The use-case recipes (docs/use-cases.qmd) run offline and give the results
the page describes."""

import runpy
from pathlib import Path

import pytest
from shapely import union_all
from shapely.geometry import LineString, shape

from brdr.enums import Evaluation

EXAMPLES = Path(__file__).resolve().parent.parent / "examples"


def run_example(name):
    return runpy.run_path(str(EXAMPLES / f"use_case_{name}.py"), run_name="__main__")


def test_cadastral_cleaning_gives_whole_parcels():
    ns = run_example("cadastral_cleaning")
    features = {f["properties"]["brdr_id"]: f for f in ns["cleaned"]["features"]}
    parcels = ns["parcels"]
    expected = {
        "plot-1": parcels["AB-00"].union(parcels["AB-10"]),
        "plot-2": parcels["AB-20"].union(parcels["AB-21"]),
    }
    for plot_id, parcel_union in expected.items():
        props = features[plot_id]["properties"]
        assert props["brdr_full_actual"] is True
        assert shape(features[plot_id]["geometry"]).symmetric_difference(
            parcel_union
        ).area == pytest.approx(0, abs=0.01)


def test_utility_network_follows_streets():
    ns = run_example("utility_network")
    candidates = ns["predictions"]["main-17"]
    assert 0 in candidates
    best = candidates[max(candidates)]["result"]
    streets = ns["streets"]
    route = (
        streets["way-1"]
        .union(streets["way-2"])
        .union(streets["way-4"])
        .union(streets["way-5"])
    )
    assert best.buffer(0.1).within(route.buffer(0.2))


def test_land_use_topology_has_no_gaps_or_overlaps():
    ns = run_example("land_use")
    a, b = ns["aligned"].values()

    assert ns["block"].difference(union_all([a, b])).area == pytest.approx(0, abs=1e-6)
    assert a.intersection(b).area == pytest.approx(0, abs=1e-6)


def test_environmental_boundary_follows_lines():
    ns = run_example("environmental_boundaries")
    candidates = ns["predictions"]["site-IE0001"]
    assert sorted(candidates) == [0, 10]
    aligned = candidates[10]["result"]
    x0, y0 = ns["X0"], ns["Y0"]
    # The middle hedge runs across the site and is not used as its border
    # (away from where it meets the river and the north hedge).
    hedge_inside = LineString([(x0 + 110, y0 + 20), (x0 + 110, y0 + 140)])
    assert aligned.boundary.intersection(hedge_inside.buffer(0.5)).length < 1
    # The outer hedges are.
    north = ns["features"]["hedge-north"]
    assert aligned.boundary.intersection(north.buffer(0.1)).length > 200


def test_permits_triage():
    ns = run_example("permits")
    labels = {
        f["properties"]["brdr_id"]: f["properties"]["brdr_evaluation"]
        for f in ns["evaluated"]["features"]
    }
    assert labels["PRM-001"] == Evaluation.PREDICTION_UNIQUE_AND_FULL_REFERENCE
    assert labels["PRM-001"] in ns["AUTO_ACCEPT"]
    assert labels["PRM-002"] not in ns["AUTO_ACCEPT"]
    assert labels["PRM-003"] not in ns["AUTO_ACCEPT"]


def test_asset_management():
    ns = run_example("asset_management")
    predictions = ns["predictions"]
    buildings = ns["buildings"]
    school = predictions["school-A"][max(predictions["school-A"])]["result"]
    assert school.symmetric_difference(buildings["way/1"]).area < 0.01
    hall = predictions["sports-hall-B"][max(predictions["sports-hall-B"])]["result"]
    assert hall.geom_type == "MultiPolygon"
    assert hall.area == pytest.approx(
        buildings["way/2"].area + buildings["way/3"].area, abs=0.01
    )
    meter = predictions["meter-7"]
    assert sorted(meter) == [0, 1.5]
    assert meter[1.5]["result"].distance(buildings["way/1"].exterior) < 0.01
