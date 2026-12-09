"""ReferenceContext: the reference preselection passed to processors."""

import warnings

import pytest
from shapely import box

from brdr.aligner import Aligner
from brdr.configs import ProcessorConfig
from brdr.loader import DictLoader
from brdr.processor import AlignerGeometryProcessor
from brdr.processor import DieussaertGeometryProcessor
from brdr.processor import NetworkGeometryProcessor
from brdr.processor import SnapGeometryProcessor
from brdr.typings import NO_REFERENCE_CONTEXT
from brdr.typings import ReferenceContext

PROCESSORS = [
    AlignerGeometryProcessor,
    DieussaertGeometryProcessor,
    NetworkGeometryProcessor,
    SnapGeometryProcessor,
]


def _aligner(processor_class):
    aligner = Aligner(crs="EPSG:31370", processor=processor_class(ProcessorConfig()))
    aligner.load_thematic_data(DictLoader({"t": box(0.4, 0.3, 19.7, 9.6)}))
    aligner.load_reference_data(
        DictLoader({f"r{i}": box(4 * i, 0, 4 * i + 4, 10) for i in range(5)})
    )
    return aligner


def _process(aligner, **kwargs):
    return aligner.processor.process(
        correction_distance=aligner.correction_distance,
        reference_data=aligner.reference_data,
        input_geometry=aligner.thematic_data.features["t"].geometry,
        mitre_limit=aligner.mitre_limit,
        relevant_distance=1,
        **kwargs,
    )["result"]


@pytest.mark.parametrize("processor_class", PROCESSORS)
def test_preselected_context_gives_same_result(processor_class):
    aligner = _aligner(processor_class)
    context = aligner.processor.build_reference_context(
        aligner.reference_data,
        aligner.thematic_data.features["t"].geometry,
        3,
        aligner.correction_distance,
        aligner.mitre_limit,
    )
    assert sorted(context.candidates) == [f"r{i}" for i in range(5)]
    with warnings.catch_warnings():
        warnings.simplefilter("error", DeprecationWarning)
        with_context = _process(aligner, reference_context=context)
    assert with_context.equals(_process(aligner))


def test_empty_geometry_gets_no_preselection():
    aligner = _aligner(NetworkGeometryProcessor)
    context = aligner.processor.build_reference_context(
        aligner.reference_data,
        box(0, 0, 1, 1).intersection(box(5, 5, 6, 6)),
        3,
        0.01,
        5,
    )
    assert context is NO_REFERENCE_CONTEXT


def test_legacy_keyword_arguments_are_deprecated_but_used():
    aligner = _aligner(DieussaertGeometryProcessor)
    expected = _process(aligner, reference_context=ReferenceContext(candidates=["r0"]))
    with pytest.warns(DeprecationWarning, match="reference_context"):
        legacy = _process(aligner, reference_candidates=["r0"])
    assert legacy.equals(expected)
    # only r0 was used: the rest of the geometry stays as it was
    assert not legacy.equals(_process(aligner))


def test_legacy_keyword_arguments_set_to_none_do_not_warn():
    aligner = _aligner(SnapGeometryProcessor)
    with warnings.catch_warnings():
        warnings.simplefilter("error", DeprecationWarning)
        _process(
            aligner,
            reference_candidates=None,
            reference_elements_candidates=None,
            reference_union_candidates=None,
        )
