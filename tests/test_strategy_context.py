"""#504: the ``aligner=`` argument of custom strategies is a supported API.

`brdr.strategy_context` names the members of the Aligner that predictors,
evaluators and descriptors may use. These tests check that

- the Aligner implements the contract (so the protocols cannot drift),
- a custom strategy written against the old ``aligner=`` keyword still works
  and receives the Aligner itself,
- the built-in predictor, evaluator and descriptor only use the protocol
  members: an object that has just those gives the same results as the Aligner.
"""

from shapely import Polygon
from shapely import box

from brdr.aligner import Aligner
from brdr.constants import EVALUATION_FIELD_NAME
from brdr.constants import METADATA_FIELD_NAME
from brdr.constants import PREDICTION_COUNT
from brdr.constants import PREDICTION_SCORE
from brdr.constants import STABILITY
from brdr.descriptor import AlignerDescriptor
from brdr.descriptor import BaseDescriptor
from brdr.evaluator import AlignerEvaluator
from brdr.loader import DictLoader
from brdr.predictor import AlignerPredictor
from brdr.predictor import BasePredictor
from brdr.strategy_context import AlignerContext
from brdr.strategy_context import DescriptionContext
from brdr.strategy_context import EvaluationContext
from brdr.strategy_context import PredictionContext
from brdr.strategy_context import ReferenceContext

# 0 .. 3 m in steps of 0.1: dense enough for the predictor to score
DISTANCES = [round(k / 10, 1) for k in range(31)]


def _data():
    reference = {"r1": box(0, 0, 10, 10), "r2": box(10, 0, 20, 10)}
    thematic = {
        "t1": Polygon([(0.2, 0.1), (10.4, 0.3), (10.2, 10.6), (-0.3, 9.8)]),
        "t2": Polygon([(10.3, 0.2), (19.7, 0.4), (19.9, 9.6), (10.1, 10.2)]),
    }
    return thematic, reference


def _aligner(properties=None, **kwargs):
    thematic, reference = _data()
    aligner = Aligner(crs="EPSG:31370", **kwargs)
    aligner.load_thematic_data(DictLoader(thematic, data_dict_properties=properties))
    aligner.load_reference_data(DictLoader(reference))
    return aligner


def _with_base_observation():
    """An aligner whose thematic features hold the observation of an earlier result."""
    base = _aligner()
    results = base.process(relevant_distances=[1.0]).results
    properties = {
        tid: {METADATA_FIELD_NAME: base.compare_to_reference(by_rd[1.0]["result"])}
        for tid, by_rd in results.items()
    }
    return properties


def _summary(results):
    """The parts of a result that a strategy decides (no timestamps)."""
    props = (STABILITY, PREDICTION_SCORE, PREDICTION_COUNT, EVALUATION_FIELD_NAME)
    return {
        tid: {
            rd: (pr["result"].wkt, {k: pr["properties"].get(k) for k in props})
            for rd, pr in by_rd.items()
        }
        for tid, by_rd in results.items()
    }


# --- the Aligner implements the documented contract --------------------------


def test_aligner_implements_every_context_protocol():
    aligner = _aligner()
    for protocol in (
        ReferenceContext,
        PredictionContext,
        EvaluationContext,
        DescriptionContext,
        AlignerContext,
    ):
        assert isinstance(aligner, protocol), protocol.__name__


def test_the_protocol_check_can_fail():
    class NotAnAligner:
        thematic_data = None

    assert not isinstance(NotAnAligner(), PredictionContext)


# --- a custom strategy written against the old `aligner=` contract -----------


class LegacyPredictor(BasePredictor):
    """Old-style predictor: only ``aligner=`` and the Aligner's members."""

    def predict(
        self,
        *,
        aligner,
        relevant_distances=None,
        thematic_ids=None,
        diff_metric=None,
        processing_area=None,
    ):
        self.received = aligner
        ids = thematic_ids or list(aligner.thematic_data.features)
        result = aligner.process(
            relevant_distances=relevant_distances or [0, 1],
            thematic_ids=ids,
            processing_area=processing_area,
        )
        for by_rd in result.results.values():
            for pr in by_rd.values():
                pr["properties"]["legacy_predictor"] = aligner.diff_metric.name
        return result


class LegacyEvaluator(AlignerEvaluator):
    """Old-style evaluator: ``evaluate(self, **kwargs)`` as in the examples."""

    def evaluate(self, **kwargs):
        self.received = kwargs["aligner"]
        result = super().evaluate(**kwargs)
        for by_rd in result.results.values():
            for pr in by_rd.values():
                pr["properties"]["legacy_evaluator"] = True
        return result


class LegacyDescriptor(AlignerDescriptor):
    """Old-style descriptor: reads the Aligner's data in ``describe``."""

    def describe(
        self, *, aligner, thematic_id, geometry, relevant_distance, process_result
    ):
        self.received = aligner
        process_result = super().describe(
            aligner=aligner,
            thematic_id=thematic_id,
            geometry=geometry,
            relevant_distance=relevant_distance,
            process_result=process_result,
        )
        process_result["properties"]["n_reference"] = len(
            aligner.reference_data.features
        )
        return process_result


class NoopDescriptor(BaseDescriptor):
    """The descriptor of the getting-started guide."""

    def describe(
        self, *, aligner, thematic_id, geometry, relevant_distance, process_result
    ):
        return process_result

    def get_base_observation(
        self, *, feature_properties, metadata_field, cache_key=None
    ):
        return None

    def get_actual_observation(self, *, aligner, process_result, cache_key=None):
        return None


def test_legacy_predictor_receives_the_aligner_itself():
    predictor = LegacyPredictor()
    aligner = _aligner(predictor=predictor)
    result = aligner.predict(relevant_distances=[0, 1, 2])
    assert predictor.received is aligner
    assert {
        pr["properties"]["legacy_predictor"]
        for by_rd in result.results.values()
        for pr in by_rd.values()
    } == {aligner.diff_metric.name}


def test_legacy_evaluator_and_descriptor_receive_the_aligner_itself():
    evaluator = LegacyEvaluator()
    descriptor = LegacyDescriptor()
    aligner = _aligner(
        _with_base_observation(), evaluator=evaluator, descriptor=descriptor
    )
    result = aligner.evaluate(relevant_distances=DISTANCES)
    assert evaluator.received is aligner
    assert descriptor.received is aligner
    properties = [
        pr["properties"] for by_rd in result.results.values() for pr in by_rd.values()
    ]
    assert properties
    assert all(p["legacy_evaluator"] is True for p in properties)
    assert all(p["n_reference"] == 2 for p in properties)


def test_legacy_strategies_give_the_same_results_as_the_defaults():
    properties = _with_base_observation()
    default = _aligner(properties)
    legacy = _aligner(
        properties,
        evaluator=LegacyEvaluator(),
        descriptor=LegacyDescriptor(),
    )
    assert _summary(legacy.evaluate(relevant_distances=DISTANCES).results) == _summary(
        default.evaluate(relevant_distances=DISTANCES).results
    )


def test_descriptor_of_the_getting_started_guide_still_works():
    aligner = _aligner(descriptor=NoopDescriptor())
    result = aligner.process(relevant_distances=[1])
    assert set(result.results) == {"t1", "t2"}
    assert aligner.evaluate(relevant_distances=DISTANCES).results


# --- the built-ins only use the protocol members -----------------------------


class _PredictionOnly:
    """Has the members of `PredictionContext` and nothing else."""

    def __init__(self, aligner):
        self.thematic_data = aligner.thematic_data
        self.reference_data = aligner.reference_data
        self.diff_metric = aligner.diff_metric
        self.line_stability_tolerance = aligner.line_stability_tolerance
        self._process = aligner.process

    def process(self, *args, **kwargs):
        return self._process(*args, **kwargs)


class _EvaluationOnly:
    """Has the members of `EvaluationContext` and nothing else."""

    def __init__(self, aligner):
        self.thematic_data = aligner.thematic_data
        self.reference_data = aligner.reference_data
        self.correction_distance = aligner.correction_distance
        self.mitre_limit = aligner.mitre_limit
        self.logger = aligner.logger
        self.diff_metric = aligner.diff_metric
        self.descriptor = aligner.descriptor
        self.process = aligner.process
        self.predict = aligner.predict


def test_context_stand_ins_satisfy_only_their_protocol():
    aligner = _aligner()
    assert isinstance(_PredictionOnly(aligner), PredictionContext)
    assert not isinstance(_PredictionOnly(aligner), AlignerContext)
    assert isinstance(_EvaluationOnly(aligner), EvaluationContext)
    assert not isinstance(_EvaluationOnly(aligner), AlignerContext)


def test_default_predictor_needs_only_the_prediction_context():
    aligner = _aligner()
    expected = aligner.predict(relevant_distances=DISTANCES)
    actual = AlignerPredictor().predict(
        aligner=_PredictionOnly(aligner), relevant_distances=DISTANCES
    )
    assert _summary(actual.results) == _summary(expected.results)
    # The predictions are real, so the comparison is not between empty results.
    assert any(
        PREDICTION_SCORE in pr["properties"]
        for by_rd in actual.results.values()
        for pr in by_rd.values()
    )


def test_default_evaluator_needs_only_the_evaluation_context():
    aligner = _aligner(_with_base_observation())
    expected = aligner.evaluate(relevant_distances=DISTANCES)
    actual = AlignerEvaluator().evaluate(
        aligner=_EvaluationOnly(aligner), relevant_distances=DISTANCES
    )
    assert _summary(actual.results) == _summary(expected.results)
    assert any(
        pr["properties"].get(EVALUATION_FIELD_NAME) is not None
        for by_rd in actual.results.values()
        for pr in by_rd.values()
    )


def test_default_descriptor_needs_only_the_description_context():
    aligner = _aligner()

    class DescriptionOnly:
        def __init__(self):
            self.thematic_data = aligner.thematic_data
            self.reference_data = aligner.reference_data
            self.correction_distance = aligner.correction_distance
            self.mitre_limit = aligner.mitre_limit
            self.logger = aligner.logger
            self.add_observations = True
            self.log_metadata = False
            self.processor = aligner.processor

    context = DescriptionOnly()
    assert isinstance(context, DescriptionContext)
    geometry = aligner.thematic_data.features["t1"].geometry
    described = AlignerDescriptor().describe(
        aligner=context,
        thematic_id="t1",
        geometry=geometry,
        relevant_distance=0,
        process_result={"result": geometry, "properties": {}},
    )
    assert described["observations"]["full"] is not None
    assert described["observations"]["reference_features"]
