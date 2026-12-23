"""
The Aligner as seen by strategies: the contract of ``aligner=`` (#504).

`BasePredictor.predict`, `BaseEvaluator.evaluate` (and its helper methods) and
`BaseDescriptor.describe` / `get_actual_observation` receive the `Aligner` as
the keyword argument ``aligner``. That keyword is a **supported public
extension API**: a custom strategy may rely on the members described here, and
only on those. The protocols below name them, so a strategy (and the built-in
`AlignerPredictor`, `AlignerEvaluator` and `AlignerDescriptor`) does not depend
on the `Aligner` class itself, and `brdr.aligner` is not imported by the
strategy modules.

`Aligner.predict`, `Aligner.evaluate` and `Aligner.process` pass the `Aligner`
itself, so a strategy written against the ``aligner=`` keyword keeps working
unchanged. Members of the `Aligner` that are not listed here are not part of
the contract and may change.

The protocols are narrow on purpose: each built-in strategy only needs the
members of its own protocol (`PredictionContext`, `EvaluationContext`,
`DescriptionContext`). `AlignerContext` is the union that the `Aligner`
implements, i.e. what a custom strategy may rely on.
"""

from __future__ import annotations

from typing import Iterable
from typing import List
from typing import Optional
from typing import Protocol
from typing import TYPE_CHECKING
from typing import Union
from typing import runtime_checkable

if TYPE_CHECKING:
    import numpy as np
    import pyproj
    from shapely.geometry.base import BaseGeometry

    from brdr.descriptor import BaseDescriptor
    from brdr.enums import DiffMetric
    from brdr.feature_data import AlignerFeatureCollection
    from brdr.logger import Logger
    from brdr.processor import BaseProcessor
    from brdr.result import AlignerResult
    from brdr.typings import InputId

__all__ = [
    "ReferenceContext",
    "PredictionContext",
    "EvaluationContext",
    "DescriptionContext",
    "AlignerContext",
]


@runtime_checkable
class ReferenceContext(Protocol):
    """What is needed to compare a geometry with the reference data."""

    #: The loaded reference features.
    reference_data: AlignerFeatureCollection | None
    #: Buffer distance (m) that removes slivers (``AlignerConfig.correction_distance``).
    correction_distance: float
    #: Buffer join limit (``AlignerConfig.mitre_limit``).
    mitre_limit: float
    #: Receives feedback and warnings.
    logger: Logger


@runtime_checkable
class PredictionContext(Protocol):
    """
    The members of the `Aligner` that a predictor may use.

    `AlignerPredictor` (and so `ConservativeAlignerPredictor`) needs nothing
    else, so a test can drive it with any object that has these members.
    """

    #: The loaded thematic features (``features`` maps id to feature).
    thematic_data: AlignerFeatureCollection | None
    #: The loaded reference features.
    reference_data: AlignerFeatureCollection | None
    #: The metric used when ``diff_metric`` is not given
    #: (``AlignerConfig.diff_metric``).
    diff_metric: DiffMetric
    #: Tolerance (m) for the stability of lines
    #: (``AlignerConfig.line_stability_tolerance``, default 0.5). Always
    #: present on the `Aligner`: there is no fallback in the predictor.
    line_stability_tolerance: float

    def process(
        self,
        relevant_distances: Iterable[float] = None,
        *,
        thematic_ids: List[InputId] = None,
        max_workers: int = None,
        processing_area: BaseGeometry = None,
    ) -> AlignerResult:
        """Align the thematic features for a series of relevant distances."""
        ...


@runtime_checkable
class DescriptionContext(ReferenceContext, Protocol):
    """The members of the `Aligner` that a descriptor may use."""

    #: The loaded thematic features.
    thematic_data: AlignerFeatureCollection | None
    #: Whether to add observations to every process result.
    add_observations: bool
    #: Whether to add actuation metadata to every process result.
    log_metadata: bool
    #: The processor that produced the result (its ``processor_id`` is logged).
    processor: BaseProcessor


@runtime_checkable
class EvaluationContext(ReferenceContext, Protocol):
    """
    The members of the `Aligner` that an evaluator may use.

    The evaluator also hands this object to the descriptor
    (`BaseDescriptor.get_actual_observation`), hence `ReferenceContext`.
    """

    #: The loaded thematic features.
    thematic_data: AlignerFeatureCollection | None
    #: The metric that `predict` uses (``AlignerConfig.diff_metric``).
    diff_metric: DiffMetric
    #: The descriptor that decodes and computes observations.
    descriptor: BaseDescriptor

    def process(
        self,
        relevant_distances: Iterable[float] = None,
        *,
        thematic_ids: List[InputId] = None,
        max_workers: int = None,
        processing_area: BaseGeometry = None,
    ) -> AlignerResult:
        """Align the thematic features for a series of relevant distances."""
        ...

    def predict(
        self,
        relevant_distances: Optional[Union[List[float], np.ndarray]] = None,
        *,
        thematic_ids: Optional[List[InputId]] = None,
        diff_metric: Optional[DiffMetric] = None,
        processing_area: BaseGeometry = None,
    ) -> AlignerResult:
        """Predict the interesting relevant distances (runs the predictor)."""
        ...


@runtime_checkable
class AlignerContext(
    PredictionContext, EvaluationContext, DescriptionContext, Protocol
):
    """
    The documented contract of the ``aligner=`` argument of custom strategies.

    A custom `BasePredictor`, `BaseEvaluator` or `BaseDescriptor` may use these
    members of the `Aligner` it receives. The `Aligner` implements them all (a
    test in the suite checks this), so existing strategies keep working.
    """

    #: The working CRS (projected, in meters); brdr does not reproject.
    crs: pyproj.CRS

    def compare_to_reference(
        self, geometry: BaseGeometry, with_geom: bool = False
    ) -> dict:
        """Observation of `geometry` against the reference data."""
        ...
