"""The feedback object (a Qt object in QGIS) is only called from the thread
that runs Aligner.process, never from its worker threads."""

import threading
from concurrent.futures import ThreadPoolExecutor

from shapely import box

from brdr.aligner import Aligner
from brdr.configs import AlignerConfig, ProcessorConfig
from brdr.loader import DictLoader
from brdr.logger import Logger, in_worker_thread, mark_worker_thread
from brdr.processor import AlignerGeometryProcessor


class RecordingFeedback:
    def __init__(self):
        self.messages = []

    def pushInfo(self, text):
        self.messages.append((threading.get_ident(), text))


class WarningProcessor(AlignerGeometryProcessor):
    def _process_core(self, **kwargs):
        self.logger.feedback_warning(f"warn {kwargs['relevant_distance']}")
        return super()._process_core(**kwargs)


def test_worker_messages_are_pushed_from_the_calling_thread():
    feedback = RecordingFeedback()
    aligner = Aligner(
        crs="EPSG:31370",
        feedback=feedback,
        processor=WarningProcessor(ProcessorConfig(), feedback=feedback),
        # every distance processed (no reuse), so every call warns
        config=AlignerConfig(reuse_equal_results=False),
    )
    thematic = {f"t{i}": box(i * 10, 0, i * 10 + 10.3, 9.8) for i in range(6)}
    reference = {f"r{i}": box(i * 10, 0, i * 10 + 10, 10) for i in range(7)}
    aligner.load_thematic_data(DictLoader(thematic))
    aligner.load_reference_data(DictLoader(reference))

    aligner.process(relevant_distances=[0.5, 1, 2], max_workers=4)

    caller = threading.get_ident()
    assert {thread for thread, _ in feedback.messages} == {caller}
    warnings = [text for _, text in feedback.messages if text.startswith("warn")]
    # one warning per feature (6) x distance (3): exactly this because
    # reuse_equal_results=False above; with reuse, equal results are not recomputed
    assert len(warnings) == 6 * 3


def test_logger_queues_in_worker_threads_and_flushes_in_order():
    feedback = RecordingFeedback()
    logger = Logger(feedback)
    with ThreadPoolExecutor(1, initializer=mark_worker_thread) as executor:
        assert executor.submit(in_worker_thread).result()
        executor.submit(logger.feedback_warning, "a").result()
        executor.submit(logger.feedback_info, "b").result()
        executor.submit(logger.flush).result()  # no-op in a worker
    assert feedback.messages == []
    assert not in_worker_thread()
    logger.feedback_info("c")
    assert [text for _, text in feedback.messages] == ["a", "b", "c"]


def test_logger_can_be_copied_and_pickled():
    import copy
    import pickle

    logger = Logger(None)
    assert pickle.loads(pickle.dumps(logger)).feedback is None
    feedback = RecordingFeedback()
    clone = copy.deepcopy(Logger(feedback))
    clone.feedback_info("x")
    assert [text for _, text in clone.feedback.messages] == ["x"]


class WarningAwareFeedback(RecordingFeedback):
    def __init__(self):
        super().__init__()
        self.warnings = []

    def pushWarning(self, text):
        self.warnings.append(text)


def test_warning_goes_to_push_warning_when_available():
    """Regression #512: warnings use pushWarning, info stays on pushInfo."""
    feedback = WarningAwareFeedback()
    logger = Logger(feedback)
    logger.feedback_info("info")
    logger.feedback_warning("warn")
    logger.feedback_debug("debug")
    assert [m for _, m in feedback.messages] == ["info"]
    assert feedback.warnings == ["warn"]


def test_warning_falls_back_to_push_info_without_push_warning():
    """Regression #512: old feedback objects keep getting warnings on pushInfo."""
    feedback = RecordingFeedback()
    logger = Logger(feedback)
    logger.feedback_info("info")
    logger.feedback_warning("warn")
    assert [m for _, m in feedback.messages] == ["info", "warn"]


def test_queued_worker_messages_keep_their_level_and_order():
    """Regression #512: the level survives the queue of worker threads."""
    order = []

    class Ordered:
        def pushInfo(self, text):
            order.append(("info", text))

        def pushWarning(self, text):
            order.append(("warning", text))

    logger = Logger(Ordered())

    def work():
        mark_worker_thread()
        logger.feedback_info("a")
        logger.feedback_warning("b")
        logger.feedback_info("c")

    with ThreadPoolExecutor(1) as pool:
        pool.submit(work).result()
    assert order == []
    logger.flush()
    assert order == [("info", "a"), ("warning", "b"), ("info", "c")]


def test_report_sends_warning_level_to_push_warning():
    """Regression #512: report() inside feedback_scope uses pushWarning."""
    import logging

    from brdr.logger import feedback_scope, get_logger, report

    feedback = WarningAwareFeedback()
    with feedback_scope(Logger(feedback)):
        report(get_logger("x"), logging.WARNING, "w %s", 1)
        report(get_logger("x"), logging.INFO, "i")
    assert feedback.warnings == ["w 1"]
    assert [m for _, m in feedback.messages] == ["i"]


def test_feedback_exception_propagates():
    class Broken:
        def pushWarning(self, text):
            raise RuntimeError("boom")

    import pytest

    with pytest.raises(RuntimeError):
        Logger(Broken()).feedback_warning("x")
