"""Input validation of Aligner.process and configuration errors."""

import math

import numpy as np
import pytest
from shapely import LineString, box, hausdorff_distance

from brdr.aligner import Aligner
from brdr.configs import AlignerConfig
from brdr.configs import ProcessorConfig
from brdr.errors import BrdrConfigError
from brdr.loader import DictLoader
from brdr.processor import AlignerGeometryProcessor
from brdr.processor import DieussaertGeometryProcessor


def _aligner(processor=None, reference=None, max_workers=-1):
    aligner = Aligner(
        crs="EPSG:31370",
        config=AlignerConfig(max_workers=max_workers),
        processor=processor,
    )
    aligner.load_thematic_data(
        DictLoader({"a": box(0, 0, 10, 10), "b": box(20, 0, 22, 2)})
    )
    aligner.load_reference_data(
        DictLoader(
            reference or {"r": box(0.5, 0.5, 10.5, 10.5), "r2": box(20, 0, 22, 2.3)}
        )
    )
    return aligner


@pytest.mark.parametrize(
    "relevant_distances",
    [None, [], [-1], [math.nan], [math.inf], ["2"], [True], "2"],
)
def test_invalid_relevant_distances_are_rejected(relevant_distances):
    with pytest.raises(ValueError):
        _aligner().process(relevant_distances=relevant_distances)


def test_relevant_distances_are_sorted_and_deduplicated():
    results = _aligner().process(relevant_distances=[2, 1, 1]).results
    assert list(results["a"]) == [1, 2]


def test_relevant_distances_accept_numpy_and_a_single_number():
    results = _aligner().process(relevant_distances=np.arange(0, 1.5, 0.5)).results
    assert list(results["a"]) == [0, 0.5, 1.0]
    assert list(_aligner().process(relevant_distances=1).results["a"]) == [1]


LINE_REFERENCE = {
    "r": box(0.5, 0.5, 10.5, 10.5),
    "line": LineString([(-1, 5), (25, 5)]),
}


@pytest.mark.parametrize("max_workers", [-1, 2])
def test_dieussaert_with_line_reference_raises_once(max_workers):
    aligner = _aligner(
        processor=DieussaertGeometryProcessor(ProcessorConfig()),
        reference=LINE_REFERENCE,
        max_workers=max_workers,
    )
    with pytest.raises(BrdrConfigError, match="reference 'line' is a LineString"):
        aligner.process(relevant_distances=[1, 2])


def test_default_processor_still_falls_back_for_line_reference():
    """The default processor falls back for a line reference instead of raising.

    A result that is valid, non-empty and within the relevant distance of the
    input (Hausdorff) rules out an empty or wildly displaced fallback; the
    ``BrdrConfigError`` of the Dieussaert processor (test above) must not occur.
    """
    aligner = _aligner(
        processor=AlignerGeometryProcessor(ProcessorConfig()), reference=LINE_REFERENCE
    )
    relevant_distance = 1
    results = aligner.process(relevant_distances=[relevant_distance]).results
    result = results["a"][relevant_distance]["result"]
    assert result.is_valid and not result.is_empty
    assert hausdorff_distance(result, box(0, 0, 10, 10)) <= relevant_distance
