"""The `BaseProcessor` class: `process`, `_process_core` and the shared template."""

from abc import ABC
from typing import Any

from shapely.geometry.base import BaseGeometry

from brdr.configs import ProcessorConfig
from brdr.feature_data import AlignerFeatureCollection
from brdr.logger import Logger
from brdr.typings import NO_REFERENCE_CONTEXT
from brdr.typings import ProcessResult
from brdr.processor.base.reference import ReferenceMixin
from brdr.processor.base.processing_area import ProcessingAreaMixin
from brdr.processor.base.postprocess import PostprocessMixin


class BaseProcessor(ReferenceMixin, ProcessingAreaMixin, PostprocessMixin, ABC):
    """
    Abstract base class for geometric alignment processors.

    The processor is responsible for the core alignment logic between thematic
    geometries and reference data. It provides a standardized pipeline for
    processing, cleaning, and validating resulting geometries.

    Attributes
    ----------
    config : ProcessorConfig
        Configuration object containing thresholds and strategy settings.
    feedback : Any, optional
        Feedback mechanism for reporting progress or logs.
    logger : Logger
        Internal logger for debugging and user feedback.
    """

    def __init__(self, config: ProcessorConfig, feedback: Any = None):
        """
        Initializes the BaseProcessor.

        Parameters
        ----------
        config : ProcessorConfig
            Configuration settings for the alignment engine.
        feedback : Any, optional
            Optional feedback handler for the processing status.
        """
        self.feedback = feedback
        self.logger = Logger(feedback)
        self.config = config
        self._polygonal_reference_union_cache = None
        self._delegates = {}

    def _delegate(self, processor_class):
        """
        A reused instance of a processor this one delegates to, so that its
        caches survive between calls. Recreated when this processor's config
        or feedback was replaced.
        """
        delegates = self.__dict__.setdefault("_delegates", {})
        delegate = delegates.get(processor_class)
        if (
            delegate is None
            or delegate.config is not self.config
            or delegate.feedback is not self.feedback
        ):
            delegate = processor_class(self.config, self.feedback)
            delegates[processor_class] = delegate
        return delegate

    def process(
        self,
        *,
        correction_distance: float,
        reference_data: AlignerFeatureCollection,
        input_geometry: BaseGeometry,
        mitre_limit: float,
        relevant_distance: float,
        **kwargs: Any,
    ) -> ProcessResult:
        """
        Align a single geometry to the reference layer.

        Handles what is common to all processors (validating the input and
        scoping to an optional ``processing_area``) and delegates the
        alignment itself to `_process_core`, which subclasses implement.

        Parameters
        ----------
        correction_distance : float
            Small buffer distance used to filter out geometric noise.
        reference_data : AlignerFeatureCollection
            The collection of reference geometries (the 'target').
        input_geometry : BaseGeometry
            The thematic geometry to be aligned.
        mitre_limit : float
            The mitre limit used for buffering operations.
        relevant_distance : float
            The maximum distance within which alignment should occur.
        **kwargs
            Passed on to `_process_core`, e.g. ``thematic_data``,
            ``thematic_id`` and ``perf_collector``.
            ``reference_context`` is the `ReferenceContext` preselected by
            the Aligner (see `build_reference_context`); processors query the
            reference data themselves for what it does not hold.
            ``processing_area`` limits the alignment to that area; the rest
            of the geometry is kept unchanged.

        Returns
        -------
        ProcessResult
            A dictionary containing the resulting geometry and difference metrics.
        """
        self._validate_input(input_geometry)
        processing_area = self._normalize_processing_area(
            kwargs.pop("processing_area", None)
        )
        # Set by processors of brdr <= 0.18 when calling themselves; ignored.
        kwargs.pop("_processing_area_applied", None)
        kwargs["reference_context"] = (
            kwargs.pop("reference_context", None) or NO_REFERENCE_CONTEXT
        )

        def core(geometry: BaseGeometry) -> ProcessResult:
            return self._process_core(
                correction_distance=correction_distance,
                reference_data=reference_data,
                input_geometry=geometry,
                mitre_limit=mitre_limit,
                relevant_distance=relevant_distance,
                **kwargs,
            )

        if processing_area is None:
            return core(input_geometry)
        return self._process_with_processing_area(
            input_geometry=input_geometry,
            processing_area=processing_area,
            reference_data=reference_data,
            relevant_distance=relevant_distance,
            mitre_limit=mitre_limit,
            correction_distance=correction_distance,
            scoped_processor=core,
        )

    def _process_core(
        self,
        *,
        correction_distance: float,
        reference_data: AlignerFeatureCollection,
        input_geometry: BaseGeometry,
        mitre_limit: float,
        relevant_distance: float,
        **kwargs: Any,
    ) -> ProcessResult:
        """
        The alignment of one geometry (already scoped to the processing
        area, if any). Subclasses implement this; see `process` for the
        parameters.
        """
        raise NotImplementedError(
            f"{type(self).__name__} must implement _process_core (or process)"
        )

    def _validate_input(self, input_geometry: BaseGeometry) -> None:
        """Hook to reject unsupported input before any processing."""

    def plan_distance_groups(
        self,
        *,
        input_geometry: BaseGeometry,
        reference_data: AlignerFeatureCollection,
        relevant_distances: list[float],
        mitre_limit: float,
        correction_distance: float,
    ) -> list[list[float]] | None:
        """
        Optional hook: groups of consecutive relevant distances (sorted, as
        given) that give the same result for `input_geometry`. The Aligner
        processes the first distance of each group and derives the others
        with `derive_process_result`. None (the default): every distance is
        processed.
        """
        return None

    def derive_process_result(
        self,
        base_result: ProcessResult,
        *,
        input_geometry: BaseGeometry,
        reference_data: AlignerFeatureCollection,
        relevant_distance: float,
        mitre_limit: float,
        correction_distance: float,
        **kwargs: Any,
    ) -> ProcessResult:
        """
        The result for `relevant_distance` from `base_result`, the result of
        the first distance of its group (see `plan_distance_groups`).
        """
        raise NotImplementedError(
            f"{type(self).__name__} plans distance groups but does not "
            "implement derive_process_result"
        )

    def check_area_limit(self, input_geometry: BaseGeometry):
        if self.config.area_limit and input_geometry.area > self.config.area_limit:
            message = f"The input polygon is too large to process: input area {str(input_geometry.area)} m², limit area: {str(self.config.area_limit)} m²."
            raise ValueError(message)
