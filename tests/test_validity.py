"""Validity guarantees: intermediate geometries may be invalid, outputs never are."""

import gc

import pytest
from shapely import from_wkt, make_valid
from shapely.geometry.base import BaseGeometry

from brdr.aligner import Aligner
from brdr.configs import ProcessorConfig
from brdr.enums import OpenDomainStrategy
from brdr.geometry_utils import (
    _VALIDITY_CACHE,
    ensure_valid,
    ensure_valid_output,
    is_valid_cached,
    safe_difference,
    safe_intersection,
    safe_intersects,
    safe_unary_union,
)
from brdr.loader import DictLoader
from brdr.processor import (
    AlignerGeometryProcessor,
    DieussaertGeometryProcessor,
    NetworkGeometryProcessor,
    SnapGeometryProcessor,
)

# Self-intersecting "bowtie": invalid.
BOWTIE = "POLYGON ((0 0, 10 10, 10 0, 0 10, 0 0))"
SQUARE = "POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0))"


def test_is_valid_cached_matches_is_valid():
    bowtie = from_wkt(BOWTIE)
    square = from_wkt(SQUARE)
    assert is_valid_cached(bowtie) is False
    assert is_valid_cached(bowtie) is False  # cached answer
    assert is_valid_cached(square) is True


def test_validity_cache_entry_dropped_on_garbage_collection():
    geometry = from_wkt(SQUARE)
    key = id(geometry)
    is_valid_cached(geometry)
    assert key in _VALIDITY_CACHE
    del geometry
    gc.collect()
    assert key not in _VALIDITY_CACHE


def test_ensure_valid_repairs_and_keeps_valid_input():
    square = from_wkt(SQUARE)
    assert ensure_valid(square) is square
    repaired = ensure_valid(from_wkt(BOWTIE))
    assert repaired.is_valid
    assert repaired.area == pytest.approx(make_valid(from_wkt(BOWTIE)).area)
    assert ensure_valid(None) is None


def test_ensure_valid_output_repairs_invalid():
    assert ensure_valid_output(from_wkt(BOWTIE)).is_valid
    square = from_wkt(SQUARE)
    assert ensure_valid_output(square) is square


def test_safe_operations_accept_invalid_input():
    bowtie = from_wkt(BOWTIE)
    square = from_wkt(SQUARE)
    for result in (
        safe_intersection(bowtie, square),
        safe_intersection(square, bowtie),
        safe_difference(square, bowtie),
        safe_difference(bowtie, square),
        safe_unary_union([bowtie, square]),
        safe_unary_union(bowtie),
    ):
        assert result.is_valid
    assert safe_intersects(bowtie, square)
    assert safe_intersection(bowtie, square).area == pytest.approx(50.0)


@pytest.mark.parametrize(
    "processor_cls",
    [
        DieussaertGeometryProcessor,
        SnapGeometryProcessor,
        NetworkGeometryProcessor,
        AlignerGeometryProcessor,
    ],
)
@pytest.mark.parametrize(
    "od_strategy",
    [OpenDomainStrategy.EXCLUDE, OpenDomainStrategy.SNAP_ALL_SIDE],
)
def test_process_outputs_are_valid_with_invalid_inputs(processor_cls, od_strategy):
    config = ProcessorConfig()
    config.od_strategy = od_strategy
    aligner = Aligner(crs="EPSG:31370", processor=processor_cls(config=config))
    aligner.load_thematic_data(
        DictLoader(
            {
                "bowtie": from_wkt("POLYGON ((0 0, 9 9.5, 9 0.5, 0 9.5, 0 0))"),
                "spike": from_wkt(
                    "POLYGON ((0.5 0.5, 4 0.5, 4 4, 2 4, 2 12, 2.0001 4, 0.5 4, 0.5 0.5))"
                ),
            }
        )
    )
    aligner.load_reference_data(
        DictLoader(
            {
                "ref_a": from_wkt("POLYGON ((0 0, 5 0, 5 10, 0 10, 0 0))"),
                # Ring touching itself in a point: invalid.
                "ref_b": from_wkt(
                    "POLYGON ((5 0, 10 0, 10 10, 5 10, 7 5, 5 0), (7 5, 8 4, 8 6, 7 5))"
                ),
            }
        )
    )
    result = aligner.process(relevant_distances=[0.5, 2.0])
    geometries = [
        value
        for per_distance in result.results.values()
        for process_result in per_distance.values()
        if process_result is not None
        for value in process_result.values()
        if isinstance(value, BaseGeometry)
    ]
    assert geometries
    assert all(g.is_valid for g in geometries)
