"""Regression #502: the descriptor must not call back into the aligner/evaluator."""

from shapely import wkt

from brdr.aligner import Aligner
from brdr.configs import AlignerConfig
from brdr.constants import FULL_ACTUAL_FIELD_NAME
from brdr.constants import OBSERVATION_FIELD_NAME
from brdr.loader import DictLoader


def _aligner():
    aligner = Aligner(
        crs="EPSG:31370",
        config=AlignerConfig(add_observations=True, log_metadata=True),
    )
    aligner.load_thematic_data(
        DictLoader(
            {"t": wkt.loads("POLYGON((0.5 0.5,10.8 0.4,10.7 9.6,0.3 9.8,0.5 0.5))")}
        )
    )
    aligner.load_reference_data(
        DictLoader({"r": wkt.loads("POLYGON((0 0,10 0,10 10,0 10,0 0))")})
    )
    return aligner


def test_descriptor_does_not_use_observation_properties_delegates(monkeypatch):
    aligner = _aligner()

    def boom(*args, **kwargs):
        raise AssertionError("descriptor must not call get_observation_properties")

    monkeypatch.setattr(Aligner, "get_observation_properties", boom)
    monkeypatch.setattr(type(aligner.evaluator), "get_observation_properties", boom)
    result = aligner.process(relevant_distances=[1])
    props = result.results["t"][1]["properties"]
    assert props[FULL_ACTUAL_FIELD_NAME] is True
    assert props[OBSERVATION_FIELD_NAME]["full"] is True


def test_delegates_still_work_and_agree_with_descriptor():
    aligner = _aligner()
    result = aligner.process(relevant_distances=[1])
    process_result = result.results["t"][1]
    delegated = aligner.get_observation_properties(process_result)
    assert delegated == {
        FULL_ACTUAL_FIELD_NAME: process_result["properties"][FULL_ACTUAL_FIELD_NAME]
    }
