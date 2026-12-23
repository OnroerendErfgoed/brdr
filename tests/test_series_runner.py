"""The series runner behind `Aligner.process` (#503, #454 item 2d).

Behaviour that must stay the same when `Aligner.process` is refactored: how
failures of single calculations are reported, what a `BrdrConfigError` stops,
when the feedback object is called, how results of equal distances are reused,
and that the runner works without an Aligner.
"""

import copy
import threading
from types import SimpleNamespace

import pytest
from shapely import Polygon, box

from brdr.aligner import Aligner
from brdr.configs import AlignerConfig, ProcessorConfig
from brdr.descriptor import AlignerDescriptor
from brdr.errors import BrdrConfigError
from brdr.loader import DictLoader
from brdr.logger import Logger
from brdr.processor import AlignerGeometryProcessor
from brdr.series_runner import SeriesRunner

CRS = "EPSG:31370"
DISTANCES = [0.5, 1, 2]
WORKERS = [-1, 3]  # serial, threaded

THEMATIC = {f"t{i}": box(i * 10, 0, i * 10 + 10.3, 9.8) for i in range(4)}
REFERENCE = {f"r{i}": box(i * 10, 0, i * 10 + 10, 10) for i in range(5)}


class RecordingFeedback:
    """Remembers messages and the thread that delivered them."""

    def __init__(self):
        self.messages = []

    def pushInfo(self, text):
        self.messages.append((threading.get_ident(), text))

    @property
    def texts(self):
        return [text for _, text in self.messages]


class FailingProcessor(AlignerGeometryProcessor):
    """Raises `error` for thematic id `fail_id` from `fail_from` on, and says
    which calculations ran (from the worker thread, see `RecordingFeedback`)."""

    fail_id = "t1"
    fail_from = 1
    error = ValueError("boom")

    def _process_core(self, **kwargs):
        rd = kwargs["relevant_distance"]
        self.logger.feedback_warning(f"core {kwargs['thematic_id']} {rd}")
        if kwargs["thematic_id"] == self.fail_id and rd >= self.fail_from:
            raise self.error
        return super()._process_core(**kwargs)


def _aligner(processor=None, feedback=None, config=None, descriptor=None):
    aligner = Aligner(
        crs=CRS,
        feedback=feedback,
        processor=processor,
        config=config or AlignerConfig(),
        descriptor=descriptor,
    )
    aligner.load_thematic_data(DictLoader(THEMATIC))
    aligner.load_reference_data(DictLoader(REFERENCE))
    return aligner


def _failing(feedback, **attrs):
    processor = FailingProcessor(ProcessorConfig(), feedback=feedback)
    for name, value in attrs.items():
        setattr(processor, name, value)
    return processor


def _warnings(feedback):
    return [t for t in feedback.texts if t.startswith("error for thematic id")]


@pytest.mark.parametrize("max_workers", WORKERS)
def test_failed_calculation_gives_none_and_one_warning(max_workers):
    """A ValueError of one (id, distance) only loses that result."""
    feedback = RecordingFeedback()
    aligner = _aligner(
        _failing(feedback, fail_from=1),
        feedback,
        AlignerConfig(reuse_equal_results=False),
    )

    results = aligner.process(DISTANCES, max_workers=max_workers).results

    assert list(results) == list(THEMATIC)
    for thematic_id, by_rd in results.items():
        assert list(by_rd) == DISTANCES
        for rd, process_result in by_rd.items():
            if thematic_id == "t1" and rd >= 1:
                assert process_result is None
            else:
                assert process_result["result"].is_valid
                assert not process_result["result"].is_empty
    assert sorted(_warnings(feedback)) == [
        "error for thematic id t1 processed with relevant distance (m) 1: boom",
        "error for thematic id t1 processed with relevant distance (m) 2: boom",
    ]
    # the series always ends with its summary, after all other messages
    assert feedback.texts[-1] == f"End of processing series: {DISTANCES}"


@pytest.mark.parametrize("max_workers", WORKERS)
def test_feedback_is_only_called_from_the_calling_thread(max_workers):
    feedback = RecordingFeedback()
    aligner = _aligner(
        _failing(feedback, fail_from=1),
        feedback,
        AlignerConfig(reuse_equal_results=False),
    )

    aligner.process(DISTANCES, max_workers=max_workers)

    assert {thread for thread, _ in feedback.messages} == {threading.get_ident()}
    # the messages of the worker threads were delivered, none stays queued
    assert len([t for t in feedback.texts if t.startswith("core")]) == 12
    assert aligner.logger._pending == []
    assert aligner.processor.logger._pending == []


@pytest.mark.parametrize("max_workers", WORKERS)
def test_config_error_stops_the_run_without_per_feature_warnings(max_workers):
    """Regression #467: a BrdrConfigError affects every feature, so it is
    raised once (a threaded run first stops the calculations not yet started)
    and is not reported as a failure of one feature."""
    feedback = RecordingFeedback()
    aligner = _aligner(
        _failing(feedback, fail_from=0, error=BrdrConfigError("bad config")),
        feedback,
        AlignerConfig(reuse_equal_results=False),
    )

    with pytest.raises(BrdrConfigError, match="bad config"):
        aligner.process(DISTANCES, max_workers=max_workers)

    assert _warnings(feedback) == []
    assert not any(t.startswith("End of processing series") for t in feedback.texts)
    # messages of calculations that did run were delivered, from this thread
    assert {thread for thread, _ in feedback.messages} == {threading.get_ident()}
    assert aligner.processor.logger._pending == []


@pytest.mark.parametrize("max_workers", WORKERS)
def test_unexpected_error_is_raised_as_is_after_flushing(max_workers):
    feedback = RecordingFeedback()
    aligner = _aligner(
        _failing(feedback, fail_from=0, error=RuntimeError("unexpected")),
        feedback,
        AlignerConfig(reuse_equal_results=False),
    )

    with pytest.raises(RuntimeError, match="unexpected"):
        aligner.process(DISTANCES, max_workers=max_workers)

    assert _warnings(feedback) == []  # not turned into a warning
    assert any(t.startswith("core") for t in feedback.texts)
    assert {thread for thread, _ in feedback.messages} == {threading.get_ident()}
    assert aligner.processor.logger._pending == []


class GroupingProcessor(AlignerGeometryProcessor):
    """Treats all distances as one group, so the others are derived from the
    first one; records what it is asked to do."""

    fail_first = False

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.processed = []
        self.derived = []

    def plan_distance_groups(self, *, relevant_distances, **kwargs):
        return [list(relevant_distances)]

    def _process_core(self, **kwargs):
        self.processed.append((kwargs["thematic_id"], kwargs["relevant_distance"]))
        if self.fail_first:
            raise ValueError("first distance failed")
        return super()._process_core(**kwargs)

    def derive_process_result(self, base_result, **kwargs):
        # what the base looked like when it was handed over
        self.derived.append(
            (
                kwargs["thematic_id"],
                kwargs["relevant_distance"],
                copy.deepcopy(base_result),
            )
        )
        return dict(base_result, properties=copy.deepcopy(base_result["properties"]))


class MarkingDescriptor(AlignerDescriptor):
    """Changes the properties of what it describes, and remembers its context."""

    def __init__(self):
        super().__init__()
        self.contexts = []

    def describe(self, *, aligner, process_result, **kwargs):
        self.contexts.append(aligner)
        process_result["properties"]["described"] = True
        return process_result


@pytest.mark.parametrize("max_workers", WORKERS)
def test_equal_results_are_derived_from_the_raw_result_of_the_first_distance(
    max_workers,
):
    """The base of a derived result is the result of the first distance as the
    processor returned it, not as the descriptor changed it."""
    processor = GroupingProcessor(ProcessorConfig())
    descriptor = MarkingDescriptor()
    aligner = _aligner(processor, descriptor=descriptor)

    results = aligner.process(DISTANCES, max_workers=max_workers).results

    # one calculation per feature, the other distances are derived from it
    assert sorted(processor.processed) == sorted((t, DISTANCES[0]) for t in THEMATIC)
    assert sorted((t, rd) for t, rd, _ in processor.derived) == sorted(
        (t, rd) for t in THEMATIC for rd in DISTANCES[1:]
    )
    for _, _, base in processor.derived:
        assert "described" not in base["properties"]
    for by_rd in results.values():
        assert all(r["properties"]["described"] for r in by_rd.values())


@pytest.mark.parametrize("max_workers", WORKERS)
def test_failed_first_distance_fails_the_derived_distances_with_one_warning(
    max_workers,
):
    feedback = RecordingFeedback()
    processor = GroupingProcessor(ProcessorConfig(), feedback=feedback)
    processor.fail_first = True
    aligner = _aligner(processor, feedback)

    results = aligner.process(DISTANCES, max_workers=max_workers).results

    assert all(r is None for by_rd in results.values() for r in by_rd.values())
    assert processor.derived == []
    # one warning per feature, for the distance that failed
    assert sorted(_warnings(feedback)) == sorted(
        f"error for thematic id {t} processed with relevant distance (m) "
        f"{DISTANCES[0]}: first distance failed"
        for t in THEMATIC
    )


def test_reuse_equal_results_off_processes_every_distance():
    processor = GroupingProcessor(ProcessorConfig())
    aligner = _aligner(processor, config=AlignerConfig(reuse_equal_results=False))

    aligner.process(DISTANCES, max_workers=-1)

    # no planning without reuse: every (feature, distance) is processed
    assert len(processor.processed) == len(THEMATIC) * len(DISTANCES)
    assert processor.derived == []


def test_a_single_distance_is_not_planned():
    processor = GroupingProcessor(ProcessorConfig())
    aligner = _aligner(processor)

    aligner.process(1, max_workers=-1)

    assert len(processor.processed) == len(THEMATIC)
    assert processor.derived == []


def test_descriptor_receives_the_aligner():
    """`BaseDescriptor.describe(aligner=...)` is a public extension point."""
    descriptor = MarkingDescriptor()
    aligner = _aligner(descriptor=descriptor)

    aligner.process(DISTANCES, max_workers=-1)

    assert len(descriptor.contexts) == len(THEMATIC) * len(DISTANCES)
    assert all(context is aligner for context in descriptor.contexts)


@pytest.mark.parametrize("max_workers", WORKERS)
def test_profile_performance_counts_the_calculations(max_workers):
    aligner = _aligner(
        config=AlignerConfig(profile_performance=True, reuse_equal_results=False)
    )

    performance = aligner.process(DISTANCES, max_workers=max_workers).metadata[
        "performance"
    ]

    assert performance["aligner.process.total"]["count"] == 1
    assert performance["aligner.process.single_rd_total"]["count"] == 12
    assert performance["aligner.process.reference_preselection"]["count"] == 4
    assert "aligner.process.distance_planning" not in performance  # no reuse


def test_no_performance_metadata_by_default():
    result = _aligner().process(DISTANCES, max_workers=-1)

    assert "performance" not in (result.metadata or {})


def _runner(feedback=None, processor=None, **kwargs):
    """A runner built from parts, without an Aligner."""
    logger = Logger(feedback)
    thematic = DictLoader(THEMATIC).load_data()
    reference = DictLoader(REFERENCE).load_data()
    reference.is_reference = True
    context = SimpleNamespace(
        add_observations=False, log_metadata=False, describe_calls=[]
    )
    runner = SeriesRunner(
        processor=processor or AlignerGeometryProcessor(ProcessorConfig()),
        descriptor=kwargs.pop("descriptor", None) or AlignerDescriptor(),
        thematic_data=thematic,
        reference_data=reference,
        correction_distance=0.01,
        mitre_limit=10,
        reuse_equal_results=True,
        logger=logger,
        describe_context=context,
        **kwargs,
    )
    return runner, context


def test_runner_works_without_an_aligner():
    """Same results as `Aligner.process`, from parts only; the describe context
    is handed to the descriptor unchanged."""
    descriptor = MarkingDescriptor()
    runner, context = _runner(descriptor=descriptor)

    out = runner.run(DISTANCES, list(THEMATIC), max_workers=-1)

    assert descriptor.contexts and all(c is context for c in descriptor.contexts)
    expected = _aligner().process(DISTANCES, max_workers=-1).results
    assert list(out) == list(expected)
    for thematic_id, by_rd in expected.items():
        assert list(out[thematic_id]) == list(by_rd)
        for rd, process_result in by_rd.items():
            assert out[thematic_id][rd]["result"].equals(process_result["result"])


@pytest.mark.parametrize("max_workers", WORKERS)
def test_a_runner_can_run_twice_without_sharing_state(max_workers):
    runner, _ = _runner()

    first = runner.run(DISTANCES, list(THEMATIC), max_workers=max_workers)
    first["t0"][0.5] = "changed"
    second = runner.run(DISTANCES, ["t1"], max_workers=max_workers)

    assert list(second) == ["t1"]
    assert second["t1"][0.5]["result"].is_valid
    assert first["t0"][0.5] == "changed"


def test_runner_subset_and_empty_selection():
    runner, _ = _runner()

    assert runner.run(DISTANCES, [], max_workers=-1) == {}
    out = runner.run(DISTANCES, ["t2", "t0"], max_workers=-1)
    assert list(out) == ["t2", "t0"]  # in the order given


def test_processing_area_that_is_empty_is_ignored():
    """An empty processing area means: no area (the whole geometry)."""
    runner, _ = _runner()

    whole = runner.run([1.0], ["t0"], max_workers=-1)["t0"][1.0]["result"]
    empty_area = runner.run([1.0], ["t0"], max_workers=-1, processing_area=Polygon())
    assert empty_area["t0"][1.0]["result"].equals(whole)
