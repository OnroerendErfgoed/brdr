"""Reuse of the result for consecutive relevant distances that give the same
result (`AlignerConfig.reuse_equal_results`, Dieussaert and the default
processor for polygons): same results as processing every distance."""

import numpy as np
import pytest
import shapely
from shapely import box

from brdr.aligner import Aligner
from brdr.configs import AlignerConfig, ProcessorConfig
from brdr.enums import OpenDomainStrategy
from brdr.loader import DictLoader
from brdr.processor import (
    AlignerGeometryProcessor,
    DieussaertGeometryProcessor,
    NetworkGeometryProcessor,
)

DISTANCES = [round(x, 2) for x in np.arange(0, 310, 10) / 100]


def _reference():
    # A grid of 10 m parcels with a 1.2 m wide strip in between
    parcels = {}
    for i in range(4):
        for j in range(3):
            parcels[f"r{i}{j}"] = box(i * 10, j * 10, i * 10 + 10, j * 10 + 10)
    parcels["strip"] = box(0, 30, 40, 31.2)
    return parcels


def _thematic():
    return {
        # two parcels, slightly too wide: stable over long stretches
        "a": box(0.3, 0.4, 20.6, 9.7),
        # overlaps the strip and a bit of the next row: changes decision
        "b": box(10.2, 20.5, 29.4, 31.9),
        # multipolygon, processed part by part
        "c": shapely.MultiPolygon([box(0, 10.3, 9.5, 19.6), box(30.4, 10, 40, 20.5)]),
    }


def _predict(processor, reuse, workers=-1):
    aligner = Aligner(
        crs="EPSG:31370",
        processor=processor,
        config=AlignerConfig(reuse_equal_results=reuse, max_workers=workers),
    )
    aligner.load_thematic_data(DictLoader(_thematic()))
    aligner.load_reference_data(DictLoader(_reference()))
    return aligner.predict(relevant_distances=DISTANCES).results


def _assert_same(results, expected):
    assert results.keys() == expected.keys()
    for theme_id, by_rd in expected.items():
        assert by_rd.keys() == results[theme_id].keys()
        for rd, process_result in by_rd.items():
            other = results[theme_id][rd]
            assert other.keys() == process_result.keys(), (theme_id, rd)
            for key, value in process_result.items():
                if isinstance(value, shapely.geometry.base.BaseGeometry):
                    assert shapely.equals(value, other[key]) or (
                        value.is_empty and other[key].is_empty
                    ), (theme_id, rd, key)
                else:
                    assert value == other[key], (theme_id, rd, key)


@pytest.mark.parametrize(
    "processor_cls", [AlignerGeometryProcessor, DieussaertGeometryProcessor]
)
@pytest.mark.parametrize(
    "od_strategy",
    [
        OpenDomainStrategy.SNAP_ALL_SIDE,
        OpenDomainStrategy.EXCLUDE,
        OpenDomainStrategy.SNAP_PREFER_VERTICES,
    ],
)
def test_same_results_as_processing_every_distance(processor_cls, od_strategy):
    config = ProcessorConfig(od_strategy=od_strategy)
    expected = _predict(processor_cls(config), reuse=False)
    _assert_same(_predict(processor_cls(config), reuse=True), expected)
    _assert_same(_predict(processor_cls(config), reuse=True, workers=4), expected)


def test_plan_groups_consecutive_distances():
    processor = DieussaertGeometryProcessor(ProcessorConfig())
    aligner = Aligner(crs="EPSG:31370", processor=processor)
    aligner.load_reference_data(DictLoader(_reference()))
    groups = processor.plan_distance_groups(
        input_geometry=_thematic()["a"],
        reference_data=aligner.reference_data,
        relevant_distances=DISTANCES,
        mitre_limit=aligner.mitre_limit,
        correction_distance=aligner.correction_distance,
    )
    assert groups is not None
    assert [rd for group in groups for rd in group] == DISTANCES
    assert groups[0] == [0.0]  # distance 0 is never grouped
    assert len(groups) < len(DISTANCES)


def test_no_plan_for_other_processors_and_lines():
    aligner = Aligner(crs="EPSG:31370")
    aligner.load_reference_data(DictLoader(_reference()))
    kwargs = dict(
        reference_data=aligner.reference_data,
        relevant_distances=DISTANCES,
        mitre_limit=aligner.mitre_limit,
        correction_distance=aligner.correction_distance,
    )
    network = NetworkGeometryProcessor(ProcessorConfig())
    assert (
        network.plan_distance_groups(input_geometry=_thematic()["a"], **kwargs) is None
    )
    default = AlignerGeometryProcessor(ProcessorConfig())
    line = _thematic()["a"].boundary
    assert default.plan_distance_groups(input_geometry=line, **kwargs) is None


def _open_domain_case():
    # A dossier from examples/input/dossiers.geojson and the GRB parcels
    # around it: covered by the parcels up to a sliver of numerical noise,
    # with open domain (the street) next to it.
    import json
    import os

    path = os.path.join(
        os.path.dirname(__file__), "testdata", "reuse_open_domain_case.json"
    )
    with open(path, encoding="utf-8") as f:
        case = json.load(f)
    thematic = {"5": shapely.from_wkt(case["thematic"])}
    reference = {k: shapely.from_wkt(v) for k, v in case["reference"].items()}
    return thematic, reference


def test_open_domain_around_the_geometry_is_planned():
    # With SNAP_ALL_SIDE the open domain around the geometry is a virtual
    # reference: at 4 m the result takes in part of the street, so 4 m may
    # not reuse the result of 3 m.
    thematic, reference = _open_domain_case()
    results = {}
    for reuse in (False, True):
        aligner = Aligner(
            crs="EPSG:31370",
            config=AlignerConfig(reuse_equal_results=reuse, max_workers=-1),
        )
        aligner.load_thematic_data(DictLoader(thematic))
        aligner.load_reference_data(DictLoader(reference))
        results[reuse] = aligner.process(relevant_distances=[3.0, 3.1, 4.0]).results
    _assert_same(results[True], results[False])
    by_rd = results[False]["5"]
    assert by_rd[4.0]["result"].area > by_rd[3.0]["result"].area + 1
