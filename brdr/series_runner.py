"""The series runner behind `Aligner.process` (#503, #454).

`SeriesRunner` processes a series of relevant distances for a set of thematic
features: it preselects the references, plans groups of distances with the same
result, runs the tasks serially or in worker threads, describes every result
with the descriptor and collects them per thematic id and relevant distance.

It depends on a processor, a descriptor, the thematic and reference data and
the numbers of the configuration, and not on the Aligner: `brdr.aligner`
validates the input, builds a runner and wraps its output in an
`AlignerResult` (see `tests/test_layering.py`).
"""

import copy
import threading
import time
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from concurrent.futures import as_completed
from dataclasses import dataclass
from dataclasses import field
from typing import Iterable
from typing import Optional

from shapely.geometry.base import BaseGeometry

from brdr.descriptor import BaseDescriptor
from brdr.errors import BrdrConfigError
from brdr.feature_data import AlignerFeatureCollection
from brdr.geometry.normalize import drop_fixed_precision
from brdr.geometry.validity import ensure_valid
from brdr.geometry.validity import ensure_valid_output
from brdr.logger import Logger
from brdr.logger import mark_worker_thread
from brdr.processor import BaseProcessor
from brdr.strategy_context import AlignerContext
from brdr.typings import InputId
from brdr.typings import ProcessResult

# (thematic_id, relevant_distance, reference_context, base_relevant_distance):
# `base_relevant_distance` is the first distance of the group to derive the
# result from (None: process the distance itself).
Task = tuple


class _PerfCollector:
    """Thread-safe lightweight performance accumulator."""

    def __init__(self):
        self._lock = threading.Lock()
        self._timings: dict[str, float] = defaultdict(float)
        self._counts: dict[str, int] = defaultdict(int)

    def add(self, key: str, seconds: float) -> None:
        with self._lock:
            self._timings[key] += float(seconds)
            self._counts[key] += 1

    def snapshot(self) -> dict[str, dict[str, float | int]]:
        with self._lock:
            keys = sorted(set(self._timings.keys()) | set(self._counts.keys()))
            return {
                key: {
                    "seconds_total": round(self._timings.get(key, 0.0), 6),
                    "count": int(self._counts.get(key, 0)),
                    "seconds_avg": round(
                        self._timings.get(key, 0.0) / max(1, self._counts.get(key, 0)),
                        6,
                    ),
                }
                for key in keys
            }


def flush_feedback(logger: Logger, processor: BaseProcessor) -> None:
    """Push the queued feedback messages of worker threads (of the logger and
    of the processor) to the feedback object, from the calling thread."""
    logger.flush()
    processor_logger = getattr(processor, "logger", None)
    if processor_logger is not None and processor_logger is not logger:
        processor_logger.flush()


@dataclass
class SeriesRunState:
    """The mutable state of one `SeriesRunner.run` call."""

    relevant_distances: list[float]
    #: validated once, shared (read-only) by the worker threads
    processing_area: Optional[BaseGeometry] = None
    process_results: dict[InputId, dict[float, Optional[ProcessResult]]] = field(
        default_factory=dict
    )
    #: raw results of the first distance of the groups with more than one
    #: distance (the base of the others), by (id, rd)
    raw_results: dict[tuple, ProcessResult] = field(default_factory=dict)
    #: the (id, rd) keys whose raw result is kept in `raw_results`
    keep_raw: set[tuple] = field(default_factory=set)


class SeriesRunner:
    """
    Process a series of relevant distances for thematic features.

    Parameters
    ----------
    processor : BaseProcessor
        Aligns one geometry for one relevant distance (and plans / derives the
        results of groups of distances).
    descriptor : BaseDescriptor
        Describes every result (observations, metadata).
    thematic_data, reference_data : AlignerFeatureCollection
        The loaded data.
    correction_distance, mitre_limit : float
        Buffer parameters passed to the processor.
    reuse_equal_results : bool
        Derive the results of equal-result distances from the first one.
    logger : Logger
        Receives the feedback of the run. Worker threads only queue messages;
        they are flushed from the calling thread.
    describe_context : AlignerContext
        Passed unchanged as ``aligner=`` to `BaseDescriptor.describe` (a
        documented extension point whose implementations read the Aligner's
        data and configuration, see `brdr.strategy_context`). The runner does
        not use it otherwise.
    perf_collector : _PerfCollector, optional
        Collects timings when given.
    """

    def __init__(
        self,
        *,
        processor: BaseProcessor,
        descriptor: BaseDescriptor,
        thematic_data: AlignerFeatureCollection,
        reference_data: AlignerFeatureCollection,
        correction_distance: float,
        mitre_limit: float,
        reuse_equal_results: bool,
        logger: Logger,
        describe_context: AlignerContext,
        perf_collector: Optional[_PerfCollector] = None,
    ):
        self.processor = processor
        self.descriptor = descriptor
        self.thematic_data = thematic_data
        self.reference_data = reference_data
        self.correction_distance = correction_distance
        self.mitre_limit = mitre_limit
        self.reuse_equal_results = reuse_equal_results
        self.logger = logger
        self.describe_context = describe_context
        self.perf_collector = perf_collector

    ##########RUN##############################
    ###########################################

    def run(
        self,
        relevant_distances: list[float],
        thematic_ids: Iterable[InputId],
        *,
        max_workers: Optional[int],
        processing_area: Optional[BaseGeometry] = None,
    ) -> dict[InputId, dict[float, Optional[ProcessResult]]]:
        """
        Process every thematic id for every relevant distance.

        Parameters
        ----------
        relevant_distances : list[float]
            Validated, sorted, without duplicates.
        thematic_ids : Iterable[InputId]
            Ids that exist in the thematic data.
        max_workers : int, optional
            -1: serial. Otherwise the size of the thread pool (None: the
            `ThreadPoolExecutor` default).
        processing_area : BaseGeometry, optional
            Only the part of each geometry inside this area is processed.

        Returns
        -------
        dict
            ``{thematic_id: {relevant_distance: ProcessResult or None}}``; None
            for a failed calculation (a warning is given).

        Raises
        ------
        BrdrConfigError
            When the processor cannot work with the configuration or the data:
            a threaded run stops the remaining calculations first.
        """
        self.logger.feedback_debug("Process series" + str(relevant_distances))

        processing_area_valid = None
        if processing_area is not None:
            # shared by the worker threads: see `drop_fixed_precision`
            processing_area_valid = ensure_valid(
                drop_fixed_precision(processing_area, context="processing")
            )
            if processing_area_valid is None or processing_area_valid.is_empty:
                processing_area_valid = None

        state = SeriesRunState(
            relevant_distances=relevant_distances,
            processing_area=processing_area_valid,
        )
        if max_workers == -1:
            self._run_series(state, list(thematic_ids))
        else:
            # Worker threads never call the feedback object (not thread-safe
            # in QGIS); their messages are flushed here, in this thread.
            with ThreadPoolExecutor(
                max_workers, initializer=mark_worker_thread
            ) as executor:
                self._run_series(state, list(thematic_ids), executor)

        self._flush_feedback()
        self.logger.feedback_info(
            "End of processing series: " + str(relevant_distances)
        )
        return state.process_results

    def _flush_feedback(self) -> None:
        flush_feedback(self.logger, self.processor)

    def _run_series(
        self,
        state: SeriesRunState,
        ids: list[InputId],
        executor: Optional[ThreadPoolExecutor] = None,
    ) -> None:
        """Plan the tasks of all ids and run them: first the first distance of
        every group, then the distances derived from them."""
        relevant_distances = state.relevant_distances
        preselections = {}
        if len(relevant_distances) > 1:
            # Build the lazy spatial index once, before threads use it.
            _ = self.reference_data.tree, self.reference_data.items
            if executor:
                preselections = dict(
                    zip(ids, executor.map(lambda i: self._preselect(state, i), ids))
                )
            else:
                preselections = {i: self._preselect(state, i) for i in ids}
        first_tasks: list[Task] = []
        derived_tasks: list[Task] = []
        for thematic_id in ids:
            self.logger.feedback_debug(
                f"thematic id {str(thematic_id)} processed with "
                f"relevant distances (m) [{str(relevant_distances)}]"
            )
            state.process_results[thematic_id] = {rd: None for rd in relevant_distances}
            reference_context, groups = preselections.get(thematic_id, (None, None))
            if groups is None:
                groups = [[rd] for rd in relevant_distances]
            for group in groups:
                first_tasks.append((thematic_id, group[0], reference_context, None))
                if len(group) > 1:
                    state.keep_raw.add((thematic_id, group[0]))
                for rd in group[1:]:
                    derived_tasks.append((thematic_id, rd, reference_context, group[0]))
        if executor:
            self.logger.feedback_debug("processing started RD calculations")
        self._run_tasks(state, first_tasks, executor)
        self._run_tasks(state, derived_tasks, executor)
        state.raw_results.clear()

    def _preselect(self, state: SeriesRunState, thematic_id: InputId):
        """Reference preselection for one thematic feature, reused for all
        relevant distances, and the groups of distances with the same
        result (or None). Runs in the worker threads when available."""
        relevant_distances = state.relevant_distances
        # With a processing area the processor works on the area plus a
        # context band (including whole nearby reference polygons), which
        # a preselection based on the geometry could miss: let the
        # processor query the references itself.
        if len(relevant_distances) <= 1 or state.processing_area is not None:
            return None, None
        t_pre = time.perf_counter()
        geometry = self.thematic_data.features.get(thematic_id).geometry
        context = self.processor.build_reference_context(
            self.reference_data,
            geometry,
            max(relevant_distances),
            self.correction_distance,
            self.mitre_limit,
        )
        if self.perf_collector is not None:
            self.perf_collector.add(
                "aligner.process.reference_preselection",
                time.perf_counter() - t_pre,
            )
        groups = None
        if self.reuse_equal_results:
            t_plan = time.perf_counter()
            groups = self.processor.plan_distance_groups(
                input_geometry=geometry,
                reference_data=self.reference_data,
                relevant_distances=relevant_distances,
                mitre_limit=self.mitre_limit,
                correction_distance=self.correction_distance,
            )
            if self.perf_collector is not None:
                self.perf_collector.add(
                    "aligner.process.distance_planning",
                    time.perf_counter() - t_plan,
                )
        return context, groups

    ##########TASKS############################
    ###########################################

    def _run_tasks(
        self,
        state: SeriesRunState,
        tasks: list[Task],
        executor: Optional[ThreadPoolExecutor] = None,
    ) -> None:
        """Run (thematic_id, rd, reference_context, base_rd) tasks; base_rd is
        the first distance of the group to derive the result from."""
        if executor is None:
            for task in tasks:
                try:
                    self._store(state, task, self._call(state, *task))
                except BrdrConfigError:
                    raise
                except ValueError as e:
                    self._record_failure(state, task[0], task[1], e)
            return
        futures = {executor.submit(self._call, state, *task): task for task in tasks}
        for future in as_completed(futures):
            self._flush_feedback()
            task = futures[future]
            thematic_id, rd = task[0], task[1]
            try:
                self._store(state, task, future.result())
            except BrdrConfigError:
                # Affects every feature: stop instead of one warning
                # per feature and distance.
                executor.shutdown(wait=True, cancel_futures=True)
                self._flush_feedback()
                raise
            except ValueError as e:
                self._record_failure(state, thematic_id, rd, e)
            except BaseException:
                # Unexpected error (or KeyboardInterrupt): do not start
                # the remaining calculations before raising it.
                executor.shutdown(wait=True, cancel_futures=True)
                self._flush_feedback()
                raise

    def _call(
        self,
        state: SeriesRunState,
        thematic_id: InputId,
        rd: float,
        reference_context,
        base_rd: Optional[float],
    ):
        """One task (in a worker thread when threaded): (described, raw)."""
        geom = self.thematic_data.features.get(thematic_id).geometry
        base = None
        if base_rd is not None:
            base = state.raw_results.get((thematic_id, base_rd))
            if base is None:
                # The first distance failed: so does this one.
                return None, None
        return self._process_one(state, thematic_id, geom, rd, reference_context, base)

    def _store(self, state: SeriesRunState, task: Task, value) -> None:
        thematic_id, rd = task[0], task[1]
        described, raw = value
        state.process_results[thematic_id][rd] = described
        if raw is not None and (thematic_id, rd) in state.keep_raw:
            state.raw_results[(thematic_id, rd)] = raw

    def _record_failure(
        self, state: SeriesRunState, thematic_id: InputId, rd: float, error: ValueError
    ) -> None:
        # Same handling in serial and threaded runs: warn and keep None.
        self.logger.feedback_warning(
            f"error for thematic id {str(thematic_id)} processed with "
            f"relevant distance (m) {rd}: {error}"
        )
        state.process_results[thematic_id][rd] = None

    def _process_one(
        self,
        state: SeriesRunState,
        thematic_id: InputId,
        geometry: BaseGeometry,
        relevant_distance: float,
        reference_context=None,
        base_result: Optional[ProcessResult] = None,
    ):
        """Process one distance and describe the result. With `base_result`
        (the raw result of the first distance of its group) the result is
        derived from it instead. Returns (described result, raw result); the
        raw result is a copy kept before the descriptor changes it."""
        perf_collector = self.perf_collector
        t0 = time.perf_counter()
        processor_kwargs = dict(
            correction_distance=self.correction_distance,
            reference_data=self.reference_data,
            mitre_limit=self.mitre_limit,
            input_geometry=geometry,
            thematic_id=thematic_id,
            relevant_distance=relevant_distance,
            thematic_data=self.thematic_data,
            reference_context=reference_context,
            perf_collector=perf_collector,
        )
        if base_result is not None:
            result = self.processor.derive_process_result(
                base_result, **processor_kwargs
            )
        else:
            result = self.processor.process(
                processing_area=state.processing_area, **processor_kwargs
            )
        # Final guard with a real (uncached) validity check: whatever path a
        # processor took, every output geometry is valid.
        if result is not None:
            for key, value in result.items():
                if isinstance(value, BaseGeometry):
                    result[key] = ensure_valid_output(value)
        raw = None
        if result is not None:
            raw = dict(result)
            if "properties" in raw:
                raw["properties"] = copy.deepcopy(raw["properties"])
        if perf_collector is not None:
            perf_collector.add(
                "aligner.process.single_rd_total", time.perf_counter() - t0
            )
        described = self.descriptor.describe(
            aligner=self.describe_context,
            thematic_id=thematic_id,
            geometry=geometry,
            relevant_distance=relevant_distance,
            process_result=result,
        )
        return described, raw
