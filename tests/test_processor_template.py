"""BaseProcessor.process: common handling, subclasses implement _process_core."""

import pytest
from shapely import LineString, box

from brdr.aligner import Aligner
from brdr.configs import AlignerConfig
from brdr.configs import ProcessorConfig
from brdr.loader import DictLoader
from brdr.processor import BaseProcessor
from brdr.processor import DieussaertGeometryProcessor
from brdr.typings import ProcessResult


class _ShiftProcessor(BaseProcessor):
    """Implements only _process_core: moves the geometry 1 m to the right."""

    calls = []

    def _process_core(self, *, input_geometry, **kwargs):
        from shapely import affinity

        _ShiftProcessor.calls.append((input_geometry, kwargs))
        result = ProcessResult()
        result["result"] = affinity.translate(input_geometry, 1, 0)
        return result


def _aligner(processor):
    aligner = Aligner(
        crs="EPSG:31370", config=AlignerConfig(max_workers=-1), processor=processor
    )
    aligner.load_thematic_data(DictLoader({"t": box(0, 0, 20, 10)}))
    aligner.load_reference_data(
        DictLoader({f"r{i}": box(4 * i, 0, 4 * i + 4, 10) for i in range(5)})
    )
    return aligner


def test_subclass_with_only_process_core_gets_processing_area_scoping():
    _ShiftProcessor.calls.clear()
    aligner = _aligner(_ShiftProcessor(ProcessorConfig()))
    area = box(-5, -5, 5, 15)
    result = aligner.process(relevant_distances=[1], processing_area=area).results["t"][
        1
    ]["result"]
    # only the scoped part was given to _process_core, without processing_area
    scoped_geom, kwargs = _ShiftProcessor.calls[-1]
    assert scoped_geom.bounds[2] < 20
    assert "processing_area" not in kwargs
    assert "_processing_area_applied" not in kwargs
    # outside the area the geometry is unchanged
    assert result.covers(box(6, 0, 20, 10))


def test_external_subclass_overriding_process_still_works():
    class Legacy(BaseProcessor):
        def process(self, *, input_geometry, **kwargs):
            result = ProcessResult()
            result["result"] = input_geometry
            return result

    aligner = _aligner(Legacy(ProcessorConfig()))
    result = aligner.process(relevant_distances=[1]).results["t"][1]["result"]
    assert result.equals(box(0, 0, 20, 10))


def test_subclass_without_implementation_raises_clearly():
    class Empty(BaseProcessor):
        pass

    with pytest.raises(NotImplementedError, match="Empty must implement"):
        Empty(ProcessorConfig()).process(
            correction_distance=0.01,
            reference_data=None,
            input_geometry=box(0, 0, 1, 1),
            mitre_limit=5,
            relevant_distance=1,
        )


def test_input_is_validated_before_scoping():
    processor = DieussaertGeometryProcessor(ProcessorConfig())
    with pytest.raises(ValueError, match="polygon"):
        processor.process(
            correction_distance=0.01,
            reference_data=None,
            input_geometry=LineString([(0, 0), (10, 0)]),
            mitre_limit=5,
            relevant_distance=1,
            processing_area=box(100, 100, 101, 101),
        )


def test_legacy_processing_area_flag_is_ignored():
    _ShiftProcessor.calls.clear()
    aligner = _aligner(_ShiftProcessor(ProcessorConfig()))
    processor = aligner.processor
    processor.process(
        correction_distance=0.01,
        reference_data=aligner.reference_data,
        input_geometry=box(0, 0, 20, 10),
        mitre_limit=5,
        relevant_distance=1,
        _processing_area_applied=True,
    )
    assert "_processing_area_applied" not in _ShiftProcessor.calls[-1][1]
