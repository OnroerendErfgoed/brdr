"""AlignerGeometryProcessor must not swallow BrdrConfigError (#467)."""

import pytest
from shapely.geometry import box

from brdr.aligner import Aligner
from brdr.configs import ProcessorConfig
from brdr.constants import REMARK_FIELD_NAME
from brdr.enums import ProcessRemark
from brdr.errors import BrdrConfigError
from brdr.loader import DictLoader
from brdr.processor import AlignerGeometryProcessor
from brdr.processor import DieussaertGeometryProcessor

THEMATIC = {"t": box(0, 0, 10, 10)}
REFERENCE = {"r": box(0.5, 0.5, 10.5, 10.5)}


def _aligner():
    aligner = Aligner(
        crs="EPSG:31370", processor=AlignerGeometryProcessor(ProcessorConfig())
    )
    aligner.load_thematic_data(DictLoader(THEMATIC))
    aligner.load_reference_data(DictLoader(REFERENCE))
    return aligner


def _raise(exc):
    def fake(self, **kwargs):
        raise exc

    return fake


def test_config_error_of_dieussaert_is_not_swallowed(monkeypatch):
    """Regression #467: a BrdrConfigError (a ValueError) used to be caught by
    the dispatcher and silently replaced by a Network result."""
    monkeypatch.setattr(
        DieussaertGeometryProcessor, "process", _raise(BrdrConfigError("bad config"))
    )
    with pytest.raises(BrdrConfigError, match="bad config"):
        _aligner().process([2.0])


def test_other_value_error_falls_back_with_remark(monkeypatch):
    """Regression #467: the fallback to Network is recorded in the remarks."""
    monkeypatch.setattr(
        DieussaertGeometryProcessor, "process", _raise(ValueError("boom"))
    )
    result = _aligner().process([2.0]).results["t"][2.0]
    assert not result["result"].is_empty
    assert (
        ProcessRemark.DIEUSSAERT_FALLBACK_NETWORK
        in result["properties"][REMARK_FIELD_NAME]
    )
