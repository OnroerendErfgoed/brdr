import copy
import math
import numbers
import threading
import time
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from concurrent.futures import as_completed
from datetime import datetime
from typing import Any
from typing import Dict
from typing import Iterable
from typing import List
from typing import Optional
from typing import Union

import numpy as np
from shapely import GeometryCollection
from shapely import to_geojson
from shapely.geometry.base import BaseGeometry

from brdr import __version__
from brdr.configs import AlignerConfig
from brdr.configs import ProcessorConfig
from brdr.constants import METADATA_FIELD_NAME
from brdr.constants import DATE_FORMAT
from brdr.constants import LAST_VERSION_DATE
from brdr.constants import VERSION_DATE
from brdr.descriptor import AlignerDescriptor
from brdr.descriptor import BaseDescriptor
from brdr.enums import DiffMetric
from brdr.enums import FullReferenceStrategy
from brdr.evaluator import AlignerEvaluator
from brdr.evaluator import BaseEvaluator
from brdr.feature_data import AlignerFeatureCollection
from brdr.geometry_utils import buffer_neg
from brdr.geometry_utils import buffer_pos
from brdr.geometry_utils import ensure_valid
from brdr.geometry_utils import drop_fixed_precision
from brdr.geometry_utils import ensure_valid_output
from brdr.geometry_utils import safe_difference
from brdr.geometry_utils import safe_intersection
from brdr.geometry_utils import safe_unary_union
from brdr.geometry_utils import to_crs
from brdr.loader import Loader
from brdr.errors import BrdrConfigError
from brdr.logger import Logger
from brdr.logger import feedback_scope
from brdr.logger import mark_worker_thread
from brdr.metadata import (
    get_metadata_observations_from_process_result as _get_metadata_observations_core,
)
from brdr.metadata import (
    reverse_metadata_observations_to_brdr_observation as _reverse_metadata_observations_core,
)
from brdr.predictor import AlignerPredictor
from brdr.predictor import BasePredictor
from brdr.processor import AlignerGeometryProcessor
from brdr.processor import BaseProcessor
from brdr.typings import InputId
from brdr.typings import ProcessResult
from brdr.utils.metrics import get_geometry_difference_metrics_from_processresults
from brdr.result import AlignerResult  # noqa: F401 (re-exported)
from brdr.result import RESULT_GEOMETRY_NAMES  # noqa: F401 (re-exported)
from brdr.utils.common import _warn_deprecated

###################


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


def _get_metadata_observations_from_process_result(
    processResult: ProcessResult,
    reference_lookup: Dict[any, any],
) -> List[Dict]:
    _warn_deprecated(
        "brdr.aligner._get_metadata_observations_from_process_result()",
        "brdr.metadata.get_metadata_observations_from_process_result()",
    )
    return _get_metadata_observations_core(processResult, reference_lookup)


def _reverse_metadata_observations_to_brdr_observation(metadata: Dict) -> Dict:
    """
    Reconstruct a BRDR observation dictionary from a list of Linked Data observations.

    This function performs a reverse transformation by aggregating individual
    SOSA-based observations back into a nested BRDR-structured dictionary.
    It maps RDF-style 'observed_property' URIs back to their original JSON keys
    and reconstructs the reference features and actuation metadata.

    Parameters
    ----------
    metadata : List[Dict]
        A list containing observation dictionaries. Expected to have a key
        "observations" which holds a list of dictionaries following the
        SOSA (Sensor, Observation, Sample, and Actuator) ontology.

    Returns
    -------
    Dict
        A dictionary representing the reconstructed BRDR observation,
        including 'reference_features' and global observation metrics.

    Raises
    ------
    ValueError
        If the reconstructed dictionary does not pass the `is_brdr_observation`
        validation check.

    Notes
    -----
    The function handles the de-duplication of reference geometries by tracking
    unique IDs in the 'used' field of the observations. It distinguishes
    between root-level properties and reference-specific properties by
    checking for the presence of a 'ref_id' that differs from the primary
    result interest ID.
    """
    _warn_deprecated(
        "brdr.aligner._reverse_metadata_observations_to_brdr_observation()",
        "brdr.metadata.reverse_metadata_observations_to_brdr_observation() or "
        "descriptor.get_base_observation()",
    )
    return _reverse_metadata_observations_core(metadata)


def _validate_relevant_distances(relevant_distances) -> list:
    """Check the relevant distances and return them sorted and without duplicates.

    Raises
    ------
    ValueError
        If there are none, or one is not a finite number >= 0.
    """
    if relevant_distances is None or isinstance(relevant_distances, (str, bytes)):
        raise ValueError("provide at least 1 relevant distance")
    if isinstance(relevant_distances, numbers.Real):
        relevant_distances = [relevant_distances]
    relevant_distances = list(relevant_distances)
    if len(relevant_distances) == 0:
        raise ValueError("provide at least 1 relevant distance")
    invalid = [
        rd
        for rd in relevant_distances
        if isinstance(rd, bool)
        or not isinstance(rd, numbers.Real)
        or not math.isfinite(rd)
        or rd < 0
    ]
    if invalid:
        raise ValueError(
            "relevant distances must be finite numbers >= 0 (in metres); "
            f"invalid: {invalid!r}"
        )
    return sorted(dict.fromkeys(relevant_distances))


class Aligner:
    """
    Compares and aligns thematic geospatial data against a set of reference data.

    The Aligner manages the loading of both thematic and reference data, configures
    the geometric processing rules, and executes the alignment, prediction, and
    evaluation logic across a series of relevant distances.

    Attributes
    ----------
    logger : Logger
        Instance for logging feedback and information.
    log_metadata : bool
        If True, metadata about the actuation is logged in the results.
    add_observations: bool
        If True, process result observations will be computed by default.
    processor : BaseProcessor or AlignerGeometryProcessor
        The geometric processor used for alignment calculations.
    predictor : BasePredictor or AlignerPredictor
        The predictor strategy used to assign prediction scores on process results.
    evaluator : BaseEvaluator or AlignerEvaluator
        The evaluator strategy used to evaluate predicted candidates.
    descriptor : BaseDescriptor or AlignerDescriptor
        Strategy used to enrich process results with observations and metadata.
    correction_distance : float
        Distance used in buffer operations to remove slivers (technical correction).
    mitre_limit : float
        Parameter for the buffer operation to control the maximum length of join corners.
    max_workers : int, optional
        The maximum number of workers for parallel execution (ThreadPoolExecutor).
    crs : pyproj.CRS
        The Coordinate Reference System of the data (e.g. EPSG:3812).
    name_thematic_id : str
        Name of the identifier field for thematic data.
    diff_metric : DiffMetric
        The metric used to measure differences between geometries (e.g. area change).
    reference_data : AlignerFeatureCollection, optional
        Loaded collection of reference features.
    thematic_data : AlignerFeatureCollection, optional
        Loaded collection of thematic features.

    Notes
    -----
    The Aligner acts as the central orchestrator of the `brdr` package. It connects
    data loaders with geometric processors.

    ```{mermaid}
    graph LR
        T[Thematic Data] --> Aligner
        R[Reference Data] --> Aligner
        Aligner --> P{Processor}
        P --> Res[AlignerResult]
    ```

    Examples
    --------
    >>> from brdr.aligner import Aligner
    >>> aligner = Aligner(crs="EPSG:31370")
    >>> aligner.load_thematic_data(...)
    >>> aligner.load_reference_data(...)
    >>> results = aligner.process(relevant_distances=[0, 0.5, 1.0])
    """

    def __init__(
        self,
        *,
        processor: Optional[BaseProcessor] = None,
        predictor: Optional[BasePredictor] = None,
        evaluator: Optional[BaseEvaluator] = None,
        descriptor: Optional[BaseDescriptor] = None,
        crs: str,
        config: Optional[AlignerConfig] = None,
        feedback: Any = None,
    ):
        """
        Initializes the Aligner object.

        Parameters
        ----------
        processor : BaseProcessor, optional
            The geometric processor instance. If None, AlignerGeometryProcessor is used.
        predictor : BasePredictor, optional
            The prediction strategy instance. If None, AlignerPredictor is used.
        evaluator : BaseEvaluator, optional
            The evaluation strategy instance. If None, AlignerEvaluator is used.
        descriptor : BaseDescriptor, optional
            The descriptor strategy instance. If None, AlignerDescriptor is used.
        crs : str
            Coordinate Reference System of the data (required, no default), e.g.
            "EPSG:3812" (Belgian Lambert 2008) or "EPSG:31370" (Belgian Lambert72).
            Expected to be a projected CRS with units in meters. brdr does not
            reproject: thematic and reference data must be in this CRS.
        config : AlignerConfig, optional
            Configuration object containing parameters like correction_distance,
            diff_metric, and max_workers.
        feedback : object, optional
            Feedback object used for logging (e.g., in a QGIS environment).
            Defaults to None.

        Notes
        -----
        If a `config` object is provided, its values will override the default
        settings for internal attributes like `correction_distance` and `mitre_limit`.
        """
        if config is None:
            config = AlignerConfig()
        self.config = config
        self.logger = Logger(feedback)
        self.log_metadata = config.log_metadata
        self.add_observations = config.add_observations
        self.processor = (
            processor
            if processor
            else AlignerGeometryProcessor(ProcessorConfig(), feedback)
        )
        self.predictor = predictor if predictor else AlignerPredictor(feedback)
        self.evaluator = evaluator if evaluator else AlignerEvaluator(feedback)
        self.descriptor = descriptor if descriptor else AlignerDescriptor()
        self.correction_distance = config.correction_distance
        self.mitre_limit = config.mitre_limit
        self.max_workers = config.max_workers

        # PROCESSING DEFAULTS (Internal state variables)

        # The CRS is the working CRS for all calculations (assumed to be projected/in meters)
        self.crs = to_crs(crs)

        self.diff_metric = config.diff_metric
        self.line_stability_tolerance = config.line_stability_tolerance
        self.logger.feedback_info("Aligner initialized")

        self.reference_data: AlignerFeatureCollection | None = None
        self.thematic_data: AlignerFeatureCollection | None = None

    ##########LOADERS##########################
    ###########################################

    def load_thematic_data(self, loader: Loader):
        """
        Loads the thematic features into the aligner using a specific loader.

        This method executes the loader's data retrieval logic and ensures that
        the resulting feature collection is tagged with the Aligner's CRS.

        Parameters
        ----------
        loader : Loader
            An instance of a Loader class (e.g., GeoJsonLoader or WFSReferenceLoader)
            that implements the `load_data` interface.

        Notes
        -----
        The method automatically synchronizes the CRS of the loaded data with
        the `self.crs` attribute of the Aligner instance.

        Warnings of the load (e.g. Z/M values dropped, geometries repaired)
        go to the Aligner's feedback object when it has one, like the
        Aligner's other messages; otherwise to the "BRDR" logger.

        Examples
        --------
        >>> from brdr.loader import GeoJsonFileLoader
        >>> loader = GeoJsonFileLoader("data/themes.geojson", id_property="id")
        >>> aligner.load_thematic_data(loader)
        """

        self._check_loader_crs(loader)
        with feedback_scope(self.logger):
            self.thematic_data = loader.load_data()
        self.thematic_data.crs = self.crs
        self.thematic_data.is_reference = False

    def load_reference_data(self, loader: Loader):
        """
        Loads the reference features into the aligner and prepares them for processing.

        This method retrieves data via the provided loader, synchronizes the CRS,
        and marks the feature collection as a reference dataset to enable
        spatial indexing and comparison logic.

        Parameters
        ----------
        loader : Loader
            An instance of a Loader class (e.g., WFSReferenceLoader) that implements
            the `load_data` interface.

        Notes
        -----
        Setting `is_reference = True` on the resulting dataset is essential for
        the internal alignment logic, as it distinguishes the 'anchor' geometries
        from the thematic geometries that need to be shifted.

        Warnings of the load go to the Aligner's feedback object when it has
        one (see `load_thematic_data`).

        Examples
        --------
        >>> from brdr.be.grb.loader import GRBActualLoader
        >>> from brdr.be.grb.enums import GRBType
        >>> ref_loader = GRBActualLoader(grb_type=GRBType.ADP, aligner=aligner)
        >>> aligner.load_reference_data(ref_loader)
        >>> print(aligner.reference_data.is_reference)
        True
        """

        self._check_loader_crs(loader)
        with feedback_scope(self.logger):
            self.reference_data = loader.load_data()
        self.reference_data.crs = self.crs
        self.reference_data.is_reference = True

    def _flush_feedback(self) -> None:
        """Pushes the queued feedback messages of worker threads (of the
        Aligner and its processor) to the feedback object, from this thread."""
        self.logger.flush()
        processor_logger = getattr(self.processor, "logger", None)
        if processor_logger is not None and processor_logger is not self.logger:
            processor_logger.flush()

    def _check_loader_crs(self, loader: Loader) -> None:
        """
        Align a loader that has its own ``crs`` (e.g. OnroerendErfgoedLoader)
        with the Aligner: an unset ``crs`` takes the Aligner's CRS, a different
        one raises. brdr never reprojects.
        """
        if not hasattr(loader, "crs"):
            return
        if loader.crs is None:
            loader.crs = self.crs
        elif to_crs(loader.crs) != self.crs:
            raise ValueError(
                f"CRS mismatch: {type(loader).__name__} uses "
                f"{to_crs(loader.crs).to_string()} but the Aligner uses "
                f"{self.crs.to_string()}. brdr does not reproject: give the "
                "loader the same crs as the Aligner, or leave it out."
            )

    def process(
        self,
        relevant_distances: Iterable[float] = None,
        *,
        thematic_ids: List[InputId] = None,
        max_workers: int = None,
        processing_area: BaseGeometry = None,
    ) -> AlignerResult:
        """
        Executes the alignment process across multiple relevant distances.

        This method iterates through the specified thematic features and calculates
        the alignment for each provided 'relevant distance'. It can utilize
        parallel processing via a ThreadPoolExecutor to speed up calculations.

        Parameters
        ----------
        relevant_distances : Iterable[float]
            A series of distances (in meters) to use for the alignment logic.
            This parameter is mandatory. Each must be a finite number >= 0;
            they are processed sorted and without duplicates.
        thematic_ids : List[InputId], optional
            A specific list of IDs to process. If None, all thematic features
            currently loaded in the aligner will be processed.
        max_workers : int, optional
            The number of threads for parallel execution. If -1, execution is
            serial. If None, the Aligner's default `max_workers` is used.
        processing_area : BaseGeometry, optional
            Optional scope geometry. When provided, only the part of each thematic
            geometry intersecting this area is processed/aligned. The remainder is
            kept unchanged and merged back into the final result (for polygons
            the seam is cleaned of holes and slivers narrower than
            `correction_distance`; a line running along the area boundary is
            processed there too).

        Returns
        -------
        [AlignerResult][]
            An object containing the structured results, accessible by thematic ID
            and relevant distance.

        Raises
        ------
        ValueError
            If `relevant_distances` is None, empty or holds a value that is
            not a finite number >= 0.
            If any provided `thematic_ids` are not found in the loaded thematic data.
        BrdrConfigError
            If the processor cannot work with this configuration or reference
            data (e.g. the Dieussaert processor with linear references). A
            subclass of ValueError, raised once instead of per feature.

        Notes
        -----
        The processing flow involves distributing geometry-distance pairs across
        available worker threads:

        ```{mermaid}
        graph TD
            Start[Process Call] --> Check{Valid IDs?}
            Check -- Yes --> Parallel{max_workers > 0?}
            Parallel -- Yes --> Workers[ThreadPoolExecutor]
            Parallel -- No --> Serial[Single Thread]
            Workers --> Proc[Geometry Processor]
            Serial --> Proc
            Proc --> Result[AlignerResult]
        ```

        Examples
        --------
        >>> aligner.process(relevant_distances=[0, 0.5, 1.0], max_workers=4)
        <brdr.aligner.AlignerResult object at ...>
        """
        relevant_distances = _validate_relevant_distances(relevant_distances)
        if thematic_ids is None:
            thematic_ids = self.thematic_data.features.keys()
        if any(
            id_to_process not in self.thematic_data.features.keys()
            for id_to_process in thematic_ids
        ):
            raise ValueError("not all ids are found in the thematic data")
        if max_workers is None:
            max_workers = self.max_workers
        perf_collector = _PerfCollector() if self.config.profile_performance else None
        t_process_start = time.perf_counter()

        self.logger.feedback_debug("Process series" + str(relevant_distances))

        processing_area_valid = None
        if processing_area is not None:
            # shared by the worker threads: see `drop_fixed_precision`
            processing_area_valid = ensure_valid(
                drop_fixed_precision(processing_area, context="processing")
            )
            if processing_area_valid is None or processing_area_valid.is_empty:
                processing_area_valid = None

        process_results: dict[InputId, dict[float, ProcessResult | None]] = {}

        def process_geom_for_rd(
            thematic_id,
            geometry,
            relevant_distance,
            aligner=self,
            reference_context=None,
            base_result=None,
        ):
            """Process one distance and describe the result. With
            `base_result` (the raw result of the first distance of its group)
            the result is derived from it instead. Returns (described result,
            raw result); the raw result is a copy kept before the descriptor
            changes it."""
            t0 = time.perf_counter()
            processor_kwargs = dict(
                correction_distance=aligner.correction_distance,
                reference_data=aligner.reference_data,
                mitre_limit=aligner.mitre_limit,
                input_geometry=geometry,
                thematic_id=thematic_id,
                relevant_distance=relevant_distance,
                thematic_data=aligner.thematic_data,
                reference_context=reference_context,
                perf_collector=perf_collector,
            )
            if base_result is not None:
                result = aligner.processor.derive_process_result(
                    base_result, **processor_kwargs
                )
            else:
                result = aligner.processor.process(
                    processing_area=processing_area_valid, **processor_kwargs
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
            described = aligner.descriptor.describe(
                aligner=aligner,
                thematic_id=thematic_id,
                geometry=geometry,
                relevant_distance=relevant_distance,
                process_result=result,
            )
            return described, raw

        def preselect(thematic_id):
            """Reference preselection for one thematic feature, reused for all
            relevant distances, and the groups of distances with the same
            result (or None). Runs in the worker threads when available."""
            # With a processing area the processor works on the area plus a
            # context band (including whole nearby reference polygons), which
            # a preselection based on the geometry could miss: let the
            # processor query the references itself.
            if len(relevant_distances) <= 1 or processing_area_valid is not None:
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
            if perf_collector is not None:
                perf_collector.add(
                    "aligner.process.reference_preselection",
                    time.perf_counter() - t_pre,
                )
            groups = None
            if self.config.reuse_equal_results:
                t_plan = time.perf_counter()
                groups = self.processor.plan_distance_groups(
                    input_geometry=geometry,
                    reference_data=self.reference_data,
                    relevant_distances=relevant_distances,
                    mitre_limit=self.mitre_limit,
                    correction_distance=self.correction_distance,
                )
                if perf_collector is not None:
                    perf_collector.add(
                        "aligner.process.distance_planning",
                        time.perf_counter() - t_plan,
                    )
            return context, groups

        def process_failed(thematic_id, rd, error: ValueError):
            # Same handling in serial and threaded runs: warn and keep None.
            self.logger.feedback_warning(
                f"error for thematic id {str(thematic_id)} processed with "
                f"relevant distance (m) {rd}: {error}"
            )
            process_results[thematic_id][rd] = None

        # raw results of the first distance of the groups with more than one
        # distance (the base of the others), by (id, rd)
        raw_results = {}
        keep_raw = set()

        def run_tasks(tasks, executor: ThreadPoolExecutor = None):
            """Run (thematic_id, rd, reference_context, base_rd) tasks; base_rd
            is the first distance of the group to derive the result from."""

            def call(thematic_id, rd, reference_context, base_rd):
                geom = self.thematic_data.features.get(thematic_id).geometry
                base = None
                if base_rd is not None:
                    base = raw_results.get((thematic_id, base_rd))
                    if base is None:
                        # The first distance failed: so does this one.
                        return None, None
                return process_geom_for_rd(
                    thematic_id, geom, rd, self, reference_context, base
                )

            def store(task, value):
                thematic_id, rd, _, base_rd = task
                described, raw = value
                process_results[thematic_id][rd] = described
                if raw is not None and (thematic_id, rd) in keep_raw:
                    raw_results[(thematic_id, rd)] = raw

            if executor is None:
                for task in tasks:
                    try:
                        store(task, call(*task))
                    except BrdrConfigError:
                        raise
                    except ValueError as e:
                        process_failed(task[0], task[1], e)
                return
            futures = {executor.submit(call, *task): task for task in tasks}
            for future in as_completed(futures):
                self._flush_feedback()
                task = futures[future]
                thematic_id, rd = task[0], task[1]
                try:
                    store(task, future.result())
                except BrdrConfigError:
                    # Affects every feature: stop instead of one warning
                    # per feature and distance.
                    executor.shutdown(wait=True, cancel_futures=True)
                    self._flush_feedback()
                    raise
                except ValueError as e:
                    process_failed(thematic_id, rd, e)
                except BaseException:
                    # Unexpected error (or KeyboardInterrupt): do not start
                    # the remaining calculations before raising it.
                    executor.shutdown(wait=True, cancel_futures=True)
                    self._flush_feedback()
                    raise

        def run_process(executor: ThreadPoolExecutor = None):
            ids = list(thematic_ids)
            preselections = {}
            if len(relevant_distances) > 1:
                # Build the lazy spatial index once, before threads use it.
                _ = self.reference_data.tree, self.reference_data.items
                if executor:
                    preselections = dict(zip(ids, executor.map(preselect, ids)))
                else:
                    preselections = {i: preselect(i) for i in ids}
            first_tasks, derived_tasks = [], []
            for thematic_id in ids:
                self.logger.feedback_debug(
                    f"thematic id {str(thematic_id)} processed with "
                    f"relevant distances (m) [{str(relevant_distances)}]"
                )
                process_results[thematic_id] = {rd: None for rd in relevant_distances}
                reference_context, groups = preselections.get(thematic_id, (None, None))
                if groups is None:
                    groups = [[rd] for rd in relevant_distances]
                for group in groups:
                    first_tasks.append((thematic_id, group[0], reference_context, None))
                    if len(group) > 1:
                        keep_raw.add((thematic_id, group[0]))
                    for rd in group[1:]:
                        derived_tasks.append(
                            (thematic_id, rd, reference_context, group[0])
                        )
            if executor:
                self.logger.feedback_debug("processing started RD calculations")
            run_tasks(first_tasks, executor)
            run_tasks(derived_tasks, executor)
            raw_results.clear()

        if max_workers == -1:
            run_process()
        else:
            # Worker threads never call the feedback object (not thread-safe
            # in QGIS); their messages are flushed here, in this thread.
            with ThreadPoolExecutor(
                max_workers, initializer=mark_worker_thread
            ) as executor:
                run_process(executor)

        self._flush_feedback()
        self.logger.feedback_info(
            "End of processing series: " + str(relevant_distances)
        )

        aligner_result = AlignerResult(process_results)
        if perf_collector is not None:
            perf_collector.add(
                "aligner.process.total", time.perf_counter() - t_process_start
            )
            aligner_result.metadata = aligner_result.metadata or {}
            aligner_result.metadata["performance"] = perf_collector.snapshot()
        return aligner_result

    def predict(
        self,
        relevant_distances: Optional[Union[List[float], np.ndarray]] = None,
        *,
        thematic_ids: Optional[List[InputId]] = None,
        diff_metric: Optional[DiffMetric] = None,
        processing_area: BaseGeometry = None,
    ) -> AlignerResult:
        """
        Predicts the 'most interesting' relevant distances for changes in thematic
        elements.

        This method analyzes the stability of geometric differences across a range
        of distances. It identifies "breakpoints" where changes occur and
        "zero-streaks" where the geometry remains stable. Based on this, a
        prediction score is assigned to specific results.

        Parameters
        ----------
        relevant_distances : List[float] or np.ndarray, optional
            A series of distances (in meters) to be analyzed.
            Defaults to a range from 0.0 to 3.0 meters with steps of 0.1m.
        thematic_ids : List[InputId], optional
            Specific thematic IDs to process. If None, all loaded thematic
            geometries are used.
        diff_metric : DiffMetric, optional
            The metric used to determine differences (e.g., area change).
            If None, the Aligner's default `diff_metric` is used.
        processing_area : BaseGeometry, optional
            Optional scope geometry. When provided, only the intersecting part of
            each thematic geometry is processed during prediction.

        Returns
        -------
        AlignerResult
            A result object containing the process results enriched with
            stability properties and prediction scores.

        Raises
        ------
        ValueError
            If provided `thematic_ids` are not found in the loaded data.

        Notes
        -----
        The prediction logic follows a four-step process:
        1. **Series Processing**: Calculates results for all specified distances.
        2. **Metric Calculation**: Computes the difference between original and
           result for each step.
        3. **Stability Analysis**: Identifies streaks where the change is minimal
           (zero-streaks) or where the metric flips sign (breakpoints).
        4. **Scoring**: Assigns a `PREDICTION_SCORE` to results that fall within
           a significant stability window.

        ```{mermaid}
        graph TD
            A[Input Distances] --> B[Process Series]
            B --> C[Calculate Diffs]
            C --> D[Stability Analysis]
            D --> E{Stable?}
            E -- Yes --> F[Assign Prediction Score]
            E -- No --> G[Mark unstable]
            F --> H[AlignerResult]
            G --> H
        ```

        Examples
        --------
        >>> aligner = Aligner(crs="EPSG:31370")
        >>> # Predict using default distance range
        >>> prediction_results = aligner.predict(thematic_ids=["id_1", "id_2"])
        """
        return self.predictor.predict(
            aligner=self,
            relevant_distances=relevant_distances,
            thematic_ids=thematic_ids,
            diff_metric=diff_metric,
            processing_area=processing_area,
        )

    def evaluate(
        self,
        relevant_distances: Optional[Iterable[float]] = None,
        *,
        thematic_ids: Optional[List[InputId]] = None,
        metadata_field: str = METADATA_FIELD_NAME,
        full_reference_strategy: FullReferenceStrategy = FullReferenceStrategy.NO_FULL_REFERENCE,
        max_predictions: int = -1,
        multi_to_best_prediction: bool = True,
        processing_area: BaseGeometry = None,
    ) -> AlignerResult:
        """
        Evaluates input geometries against predictions using observation matching
        and selection strategies.

        This method identifies the best candidate geometries for alignment by
        comparing predicted geometries against the original attributes and
        reference data. It tags results with evaluation labels (e.g.,
        PREDICTION_UNIQUE) to facilitate decision-making.

        Parameters
        ----------
        relevant_distances : Iterable[float], optional
            Distances to evaluate. Defaults to 0.0m to 3.0m (step 0.1m).
        thematic_ids : List[InputId], optional
            List of IDs to evaluate. If None, all loaded thematic features
            are processed. Features not in this list are marked as NOT_EVALUATED.
        metadata_field : str, optional
            The field name containing the metadata of the input geometry.
            Defaults to METADATA_FIELD_NAME.
        full_reference_strategy : FullReferenceStrategy, optional
            Strategy to prioritize predictions based on their 'fullness'
            relative to reference data. Defaults to NO_FULL_REFERENCE.
        max_predictions : int, optional
            Maximum number of predictions to return per feature.
            -1 returns all candidates. Defaults to -1.
        multi_to_best_prediction : bool, optional
            If True and `max_predictions=1`, returns the candidate with the
            highest score. If False, returns the original geometry when
            multiple candidates exist. Defaults to True.
        processing_area : BaseGeometry, optional
            Optional scope geometry. When provided, evaluation uses predictions
            computed with scoped processing.

        Returns
        -------
        AlignerResult
            An object containing evaluated results with detailed metadata and
            evaluation status tags.

        Raises
        ------
        ValueError
            If provided `thematic_ids` are not present in the thematic data.

        Notes
        -----
        The evaluation logic follows a specific priority tree:
        1. **observation Match**: If a prediction matches the base observation exactly,
           it is prioritized (score 100).
        2. **Fullness**: If a strategy is set, 'full' predictions get a score boost.
        3. **Scoring**: Candidates are ranked by their prediction score.
        4. **Selection**: Based on `max_predictions`, the best candidates are selected.



        ```{mermaid}
        graph TD
            Start[Start Evaluation] --> Pred[Generate Predictions]
            Pred --> Match{observation Match?}
            Match -- Yes --> HighScore[Prioritize & Score 100]
            Match -- No --> Full{Full Reference?}
            Full -- Yes --> Strategy[Apply Fullness Strategy]
            Full -- No --> Rank[Rank by Prediction Score]
            Strategy --> Rank
            HighScore --> Rank
            Rank --> Select{Max Predictions?}
            Select --> Final[Return AlignerResult]
        ```

        Examples
        --------
        >>> aligner = Aligner(crs="EPSG:3812")
        >>> # Evaluate with a limit of 1 best prediction per feature
        >>> results = aligner.evaluate(thematic_ids=["id_01"],full_reference_strategy=FullReferenceStrategy.ONLY_FULL_REFERENCE,max_predictions=1)
        """
        return self.evaluator.evaluate(
            aligner=self,
            relevant_distances=relevant_distances,
            thematic_ids=thematic_ids,
            metadata_field=metadata_field,
            full_reference_strategy=full_reference_strategy,
            max_predictions=max_predictions,
            multi_to_best_prediction=multi_to_best_prediction,
            processing_area=processing_area,
        )

    def compare_to_reference(
        self, geometry: BaseGeometry, with_geom: bool = False
    ) -> Dict[str, Any]:
        """
        Calculates observation-related information based on the input geometry.

        This method performs a spatial analysis to determine how much of the input
        geometry is covered by reference features and identifies which specific
        reference elements are involved. It also detects "OD" (Onbekend Terrein/Open
        Space) areas that are not covered by any reference data.

        Parameters
        ----------
        geometry : BaseGeometry
            The input geometry to be analyzed against the reference dataset.
        with_geom : bool, optional
            If True, includes the GeoJSON representation of each intersection
            and the OD-area in the output. Defaults to False.

        Returns
        -------
        Dict[str, Any]
            A dictionary containing the alignment analysis:

            - **alignment_date** (str): Timestamp of the calculation.
            - **brdr_version** (str): Version of the package used.
            - **full** (bool): True if the geometry is entirely composed of
              complete reference features.
            - **area** (float): Total area of the input geometry.
            - **last_version_date** (str, optional): The most recent version date
              found among the intersected reference features.
            - **reference_features** (dict): A mapping of reference IDs to:
                - *full* (bool): True if the reference feature is fully contained.
                - *area* (float): Area of the intersection.
                - *percentage* (float): Coverage percentage relative to the reference.
                - *geometry* (str, optional): GeoJSON string (if with_geom is True).
            - **reference_od** (dict, optional): Description of areas not covered
              by reference features, containing 'area' and optionally 'geometry'.

        Notes
        -----
        The method uses a spatial index (R-tree) to efficiently find intersecting
        reference features. A correction distance is applied to the "OD" calculation
        to filter out insignificant slivers.



        ```{mermaid}
        graph TD
            In[Input Geometry] --> Query[Spatial Index Query]
            Query --> Intersect[Calculate Intersections]
            Intersect --> Stats[Compute Area & %]
            In --> Diff[Difference with Union of Refs]
            Diff --> OD[Identify Unknown Area / OD]
            Stats --> Dict[Final observation Dictionary]
            OD --> Dict
        ```

        Examples
        --------
        >>> info = aligner.compare_to_reference(my_geom, with_geom=True)
        >>> print(info["full"])
        >>> print(info["reference_features"].keys())  # IDs of intersected refs
        """

        def _count_points(geom: BaseGeometry) -> float:
            if geom is None or geom.is_empty:
                return 0.0
            if geom.geom_type == "Point":
                return 1.0
            if geom.geom_type == "MultiPoint":
                return float(len(geom.geoms))
            if geom.geom_type == "GeometryCollection":
                return float(sum(_count_points(g) for g in geom.geoms))
            return 0.0

        def _measure_type_for_geom(geom: BaseGeometry) -> str:
            if geom.geom_type in {"Point", "MultiPoint"}:
                return "count"
            if geom.geom_type in {"LineString", "LinearRing", "MultiLineString"}:
                return "length"
            return "area"

        def _reference_metric_for_pair(
            thematic_geom: BaseGeometry,
            reference_geom: BaseGeometry,
            intersection_geom: BaseGeometry,
        ) -> tuple[str, float, float]:
            thematic_type = _measure_type_for_geom(thematic_geom)
            reference_type = _measure_type_for_geom(reference_geom)

            # Polygon thematic geometry:
            # - polygon refs: area overlap over reference area (existing behavior)
            # - line refs: boundary coverage length over reference length
            # - point refs: intersecting points over reference point count
            if thematic_type == "area":
                if reference_type == "area":
                    return (
                        "area",
                        float(intersection_geom.area),
                        float(reference_geom.area),
                    )
                if reference_type == "length":
                    return (
                        "length",
                        float(intersection_geom.length),
                        float(reference_geom.length),
                    )
                return (
                    "count",
                    _count_points(intersection_geom),
                    _count_points(reference_geom),
                )

            # Line thematic geometry:
            # - line/area refs: overlapping line length over thematic length
            # - point refs: touched reference points over reference point count
            if thematic_type == "length":
                if reference_type == "count":
                    return (
                        "count",
                        _count_points(intersection_geom),
                        _count_points(reference_geom),
                    )
                return (
                    "length",
                    float(intersection_geom.length),
                    float(thematic_geom.length),
                )

            # Point thematic geometry:
            # - always point counts over thematic point count
            return (
                "count",
                _count_points(intersection_geom),
                _count_points(thematic_geom),
            )

        def _measure_value(geom: BaseGeometry, measure_type: str) -> float:
            if geom is None or geom.is_empty:
                return 0.0
            if measure_type == "count":
                return _count_points(geom)
            if measure_type == "length":
                return float(geom.length)
            return float(geom.area)

        measure_type = _measure_type_for_geom(geometry)

        dict_observation = {
            "alignment_date": datetime.now().strftime(DATE_FORMAT),
            "brdr_version": str(__version__),
            "reference_source": self.reference_data.source,
            "full": True,
            "area": round(geometry.area, 2),
            "length": round(geometry.length, 2),
            "count": round(_count_points(geometry), 2),
            "measure_type": measure_type,
            "reference_features": {},
            "reference_od": None,
        }

        full_total = True
        last_version_date = None
        # The intersects test is done by the tree query (with a temporary
        # prepared geometry). Never prepare `geometry` itself: it can be the
        # input geometry, shared with the threads of the other distances.
        ref_intersections = self.reference_data.items.take(
            self.reference_data.tree.query(geometry, predicate="intersects")
        ).tolist()
        intersected = []
        for key_ref in ref_intersections:
            geom = None
            version_date = None
            geom_reference = self.reference_data[key_ref].geometry
            geom_intersection = ensure_valid(
                safe_intersection(geometry, geom_reference)
            )
            if geom_intersection is None or geom_intersection.is_empty:
                continue
            intersected.append(geom_intersection)

            (
                feature_measure_type,
                intersection_measure,
                denominator,
            ) = _reference_metric_for_pair(
                thematic_geom=geometry,
                reference_geom=geom_reference,
                intersection_geom=geom_intersection,
            )
            if denominator > 0:
                perc = round(intersection_measure * 100 / denominator, 2)
            else:
                perc = 0
            if perc < 0.01:
                continue
            # Add a last_version_date if available in properties
            reference_feature = self.reference_data.features.get(key_ref)
            if (
                not reference_feature is None
                and VERSION_DATE in reference_feature.properties
            ):
                str_version_date = reference_feature.properties[VERSION_DATE]
                version_date = datetime.strptime(str_version_date, DATE_FORMAT)
                if last_version_date is None and version_date is not None:
                    last_version_date = version_date
                if version_date is not None and version_date > last_version_date:
                    last_version_date = version_date

            if perc > 99.99:
                full = True
                area = round(
                    (
                        geom_reference.area
                        if measure_type == "area"
                        else geom_intersection.area
                    ),
                    2,
                )
                perc = 100
                if with_geom:
                    geom = geom_reference
            else:
                full = False
                full_total = False
                area = round(geom_intersection.area, 2)
                if with_geom:
                    geom = geom_intersection

            dict_observation["reference_features"][key_ref] = {
                "full": full,
                "area": area,
                "measure_type": feature_measure_type,
                feature_measure_type: round(intersection_measure, 2),
                "percentage": perc,
                "de9im": geometry.relate(geom_reference),
            }
            if version_date is not None:
                dict_observation["reference_features"][key_ref][VERSION_DATE] = (
                    version_date.strftime(DATE_FORMAT)
                )
            if with_geom:
                dict_observation["reference_features"][key_ref]["geometry"] = (
                    to_geojson(geom)
                )

        dict_observation["full"] = full_total
        if last_version_date is not None:
            dict_observation[LAST_VERSION_DATE] = last_version_date.strftime(
                DATE_FORMAT
            )
        if intersected:
            intersected_union = safe_unary_union(intersected)
        else:
            intersected_union = GeometryCollection()
        if measure_type == "area":
            geom_od = buffer_pos(
                buffer_neg(
                    safe_difference(geometry, intersected_union),
                    self.correction_distance,
                    mitre_limit=self.mitre_limit,
                ),
                self.correction_distance,
                mitre_limit=self.mitre_limit,
            )
        else:
            geom_od = safe_difference(geometry, intersected_union)
        if geom_od is not None:
            area_od = round(geom_od.area, 2)
            metric_od = round(_measure_value(geom_od, measure_type), 2)
            if area_od > 0 or metric_od > 0:
                dict_observation["reference_od"] = {"area": area_od}
                if measure_type != "area":
                    dict_observation["reference_od"][measure_type] = metric_od
                if with_geom:
                    dict_observation["reference_od"]["geometry"] = to_geojson(geom_od)
            if measure_type != "area":
                dict_observation["full"] = metric_od == 0 and bool(
                    dict_observation["reference_features"]
                )
        self.logger.feedback_debug(str(dict_observation))
        return dict_observation

    def get_difference_metrics_for_thematic_data(
        self,
        dict_processresults: Dict[InputId, Dict[float, Optional[ProcessResult]]] = None,
        thematic_data: AlignerFeatureCollection = None,
        diff_metric: Optional[DiffMetric] = None,
    ) -> Dict[InputId, Dict[float, float]]:
        """
        Calculates difference metrics for thematic elements across a series of distances.

        This method iterates through the processed results and compares the resulting
        geometries against their original thematic counterparts. It uses the
        spatial context of the reference data to calculate metrics like area
        change or symmetrical difference.

        Parameters
        ----------
        dict_processresults : Dict[InputId, Dict[float, Optional[ProcessResult]]], optional
            A nested dictionary where keys are thematic IDs and values are dictionaries
            mapping relevant distances to `ProcessResult` objects. Required.
        thematic_data : AlignerFeatureCollection, optional
            The collection containing the original thematic geometries.
            Defaults to `self.thematic_data`.
        diff_metric : DiffMetric, optional
            The metric used to quantify the geometric change. Defaults to the
            aligner's `diff_metric` (`AlignerConfig.diff_metric`).

        Returns
        -------
        Dict[InputId, Dict[float, float]]
            A nested dictionary where each thematic ID maps to a dictionary of
            distances and their corresponding calculated metric values.

        Raises
        ------
        ValueError
            If `dict_processresults` is not provided.

        Notes
        -----
        The calculation compares the original geometry with the result geometry
        at each distance. Only `DiffMetric.REFERENCE_USAGE` also uses the
        union of the reference data.

        ```{mermaid}
        graph LR
            PR[Process Results] --> Calc[Metric Calculator]
            Orig[Original Geometries] --> Calc
            Ref[Reference Union] --> Calc
            Calc --> Output[Distance-Metric Map]
        ```

        Examples
        --------
        >>> metrics = aligner.get_difference_metrics_for_thematic_data(
        ...     dict_processresults=my_results,
        ...     diff_metric=DiffMetric.AREA_CHANGE
        ... )
        >>> # Get area change for feature 'A' at distance 0.5
        >>> print(metrics['A'][0.5])
        """
        if dict_processresults is None:
            raise ValueError("dict_processresults is required")
        if thematic_data is None:
            thematic_data = self.thematic_data
        if diff_metric is None:
            diff_metric = self.diff_metric
        diffs = {}
        # Only REFERENCE_USAGE needs the union of the complete reference layer.
        reference_union = (
            self.reference_data.union
            if diff_metric == DiffMetric.REFERENCE_USAGE
            else None
        )
        for key, dict_processresult in dict_processresults.items():
            feat = thematic_data.features.get(key)
            if feat is None:
                continue
            diffs[key] = get_geometry_difference_metrics_from_processresults(
                dict_processresult=dict_processresult,
                geom_thematic=feat.geometry,
                reference_union=reference_union,
                diff_metric=diff_metric,
                line_stability_tolerance=self.line_stability_tolerance,
            )

        return diffs

    def get_observation_properties(
        self,
        process_result,
    ):
        """
        Build observation properties for the current process result.

        Parameters
        ----------
        process_result : ProcessResult
            Processing output containing at least a `result` geometry.

        Returns
        -------
        dict
            Dictionary with derived observation flags, currently containing
            `FULL_ACTUAL_FIELD_NAME`.
        """
        return self.evaluator.get_observation_properties(
            aligner=self,
            process_result=process_result,
        )
