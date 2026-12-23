"""Refactor safety net (#497, #454): every processor survives pickle and deepcopy.

Processes run in worker threads and brdrQ copies processors, so a processor
must round-trip through `pickle` and `copy.deepcopy` (DieussaertGeometryProcessor
drops its lock and caches in `__getstate__`). Splitting a processor module must
not move a class to a path pickle cannot find.
"""

import copy
import inspect
import pickle

import pytest
from shapely import Polygon, box

import brdr.processor as processor_package
from brdr.aligner import Aligner
from brdr.configs import AlignerConfig, ProcessorConfig
from brdr.loader import DictLoader
from brdr.processor import BaseProcessor

PROCESSOR_CLASSES = sorted(
    (
        cls
        for _, cls in inspect.getmembers(processor_package, inspect.isclass)
        if issubclass(cls, BaseProcessor) and cls is not BaseProcessor
    ),
    key=lambda cls: cls.__name__,
)

THEMATIC = {"a": Polygon([(0, 0), (10.4, 0.3), (10.2, 10.6), (-0.3, 9.8)])}
REFERENCE = {"r1": box(0, 0, 10, 10), "r2": box(10, 0, 22, 10)}


def _align(processor):
    aligner = Aligner(
        crs="EPSG:31370",
        config=AlignerConfig(max_workers=-1),
        processor=processor,
    )
    aligner.load_thematic_data(DictLoader(THEMATIC))
    aligner.load_reference_data(DictLoader(REFERENCE))
    result = aligner.process(relevant_distances=[1, 2]).results["a"]
    return {rd: r["result"].wkb for rd, r in result.items()}


def test_all_processors_are_found():
    # The parametrization must not silently shrink to nothing.
    assert len(PROCESSOR_CLASSES) >= 8  # the 8 concrete processors


@pytest.mark.parametrize("cls", PROCESSOR_CLASSES, ids=lambda c: c.__name__)
@pytest.mark.parametrize(
    "clone",
    [
        lambda p: pickle.loads(pickle.dumps(p)),
        copy.deepcopy,
        copy.copy,
    ],
    ids=["pickle", "deepcopy", "copy"],
)
def test_processor_round_trip_gives_the_same_results(cls, clone):
    config = ProcessorConfig(buffer_multiplication_factor=2.0)
    original = cls(config)
    expected = _align(original)  # a used processor holds caches and locks

    restored = clone(original)

    assert type(restored) is cls
    assert restored.config == original.config
    assert _align(restored) == expected
    assert _align(cls(config)) == expected


@pytest.mark.parametrize("cls", PROCESSOR_CLASSES, ids=lambda c: c.__name__)
def test_fresh_processor_pickles(cls):
    restored = pickle.loads(pickle.dumps(cls(ProcessorConfig())))
    assert type(restored) is cls
