"""Caches in processors must not change results."""

import copy
import pickle

import pytest
from shapely import Polygon, box

from brdr.aligner import Aligner
from brdr.configs import AlignerConfig
from brdr.configs import ProcessorConfig
from brdr.loader import DictLoader
from brdr.processor import AlignerGeometryProcessor
from brdr.processor import DieussaertGeometryProcessor
from brdr.processor import NetworkGeometryProcessor

THEMATIC = {
    "a": Polygon([(0, 0), (10.4, 0.3), (10.2, 10.6), (-0.3, 9.8)]),
    "b": Polygon([(12, 0.2), (21.6, -0.4), (22.3, 10.1), (11.7, 10.4)]),
}
REFERENCE = {
    "r1": box(0, 0, 10, 10),
    "r2": box(10, 0, 22, 10),
    "r3": box(0, 10, 22, 20),
    "r4": box(-10, -10, 32, 0),
}
DISTANCES = [0.5, 1, 1.5, 2, 3]


def _results(processor_factory, max_workers=-1):
    """Each relevant distance with a fresh processor, or all with one."""
    aligner = Aligner(
        crs="EPSG:31370",
        config=AlignerConfig(max_workers=max_workers),
        processor=processor_factory(),
    )
    aligner.load_thematic_data(DictLoader(THEMATIC))
    aligner.load_reference_data(DictLoader(REFERENCE))
    results = aligner.process(relevant_distances=DISTANCES).results
    return {
        (tid, rd): r["result"].wkb for tid, d in results.items() for rd, r in d.items()
    }


def _results_fresh_processor_per_distance(processor_class):
    out = {}
    for rd in DISTANCES:
        aligner = Aligner(
            crs="EPSG:31370",
            config=AlignerConfig(max_workers=-1),
            processor=processor_class(ProcessorConfig()),
        )
        aligner.load_thematic_data(DictLoader(THEMATIC))
        aligner.load_reference_data(DictLoader(REFERENCE))
        for tid, d in aligner.process(relevant_distances=[rd]).results.items():
            out[(tid, rd)] = d[rd]["result"].wkb
    return out


@pytest.mark.parametrize(
    "processor_class", [DieussaertGeometryProcessor, AlignerGeometryProcessor]
)
@pytest.mark.parametrize("max_workers", [-1, 4])
def test_reused_processor_gives_same_results(processor_class, max_workers):
    reused = _results(lambda: processor_class(ProcessorConfig()), max_workers)
    fresh = _results_fresh_processor_per_distance(processor_class)
    assert reused == fresh


def test_overlay_cache_is_reused_between_distances():
    processor = DieussaertGeometryProcessor(ProcessorConfig())
    _results(lambda: processor)
    # Performance guard on the private cache: one outer geometry per feature (it
    # does not depend on the distance). Rewrite together with any cache redesign.
    assert len(processor._overlay_caches) == len(THEMATIC)


def test_overlay_cache_ignores_other_reference_data():
    processor = DieussaertGeometryProcessor(ProcessorConfig())
    first = _results(lambda: processor)
    global REFERENCE
    original = REFERENCE
    try:
        REFERENCE = {k: g.buffer(0.3, join_style="mitre") for k, g in original.items()}
        changed_reused = _results(lambda: processor)
        changed_fresh = _results(lambda: DieussaertGeometryProcessor(ProcessorConfig()))
    finally:
        REFERENCE = original
    assert changed_reused == changed_fresh
    assert changed_reused != first


def test_delegate_is_reused_and_follows_config():
    processor = AlignerGeometryProcessor(ProcessorConfig())
    first = processor._delegate(NetworkGeometryProcessor)
    assert processor._delegate(NetworkGeometryProcessor) is first
    processor.config = ProcessorConfig(area_limit=5)
    second = processor._delegate(NetworkGeometryProcessor)
    assert second is not first and second.config is processor.config


def test_processor_with_cache_can_be_copied_and_pickled():
    processor = AlignerGeometryProcessor(ProcessorConfig())
    _results(lambda: processor)
    for clone in (copy.deepcopy(processor), pickle.loads(pickle.dumps(processor))):
        assert _results(lambda clone=clone: clone) == _results(
            lambda: AlignerGeometryProcessor(ProcessorConfig())
        )


def _reference_usage_diff(result, original, reference_union):
    from brdr.enums import DiffMetric
    from brdr.utils import metrics as utils

    return utils.get_geometry_difference_metrics_from_processresult(
        {"result": result, "result_diff": result.symmetric_difference(original)},
        original,
        reference_union,
        diff_metric=DiffMetric.REFERENCE_USAGE,
    )


def test_reference_usage_metric_matches_full_buffer():
    from brdr.geometry_utils import buffer_pos
    from brdr.geometry_utils import safe_intersection
    from shapely import unary_union

    reference_union = unary_union(list(REFERENCE.values()))
    original = THEMATIC["a"]
    for result in (box(0, 0, 10, 10), box(-1, -1, 4, 25), Polygon()):
        expected = (
            0
            if result.is_empty
            else safe_intersection(
                buffer_pos(result, 0.01), buffer_pos(reference_union, 0.01)
            ).area
        )
        diff = _reference_usage_diff(result, original, reference_union)
        # the metric is rounded to 0.1: compare with a tolerance, so a value
        # near a rounding boundary cannot flip the test
        assert diff == pytest.approx(expected, abs=0.051)


def test_reference_usage_cache_is_released_with_the_reference_union():
    """The buffer cache of the metric must not keep the reference union alive
    (memory leak guard); it asserts on the private module global on purpose."""
    import gc

    from brdr.utils import metrics as utils
    from shapely import unary_union

    reference_union = unary_union(list(REFERENCE.values()))
    _reference_usage_diff(box(0, 0, 10, 10), THEMATIC["a"], reference_union)
    del reference_union
    gc.collect()
    assert utils._REFERENCE_UNION_BUFFER_CACHE is None
