"""The processor (and its ProcessorConfig) given to the GRB actualisation is
the one used for the alignment (brdrQ AutoUpdateBorders settings)."""

import brdr.be.grb.grb as grb_module
from brdr.aligner import Aligner
from brdr.configs import ProcessorConfig
from brdr.enums import OpenDomainStrategy, ProcessorID, SnapStrategy
from brdr.loader import DictLoader
from brdr.ops import run_grb_actualisation
from brdr.processor import AlignerGeometryProcessor, SnapGeometryProcessor
from shapely import box

FEATURECOLLECTION = {
    "type": "FeatureCollection",
    "features": [
        {
            "type": "Feature",
            "properties": {"id": "a"},
            "geometry": {
                "type": "Polygon",
                "coordinates": [[[0, 0], [10.3, 0], [10.3, 9.8], [0, 9.8], [0, 0]]],
            },
        }
    ],
}


def _offline(monkeypatch):
    """Records the Aligners made and serves a local reference instead of GRB."""
    made = []

    class RecordingAligner(Aligner):
        def __init__(self, *args, **kwargs):
            super().__init__(*args, **kwargs)
            made.append(self)

    monkeypatch.setattr(grb_module, "Aligner", RecordingAligner)
    monkeypatch.setattr(
        grb_module,
        "GRBActualLoader",
        lambda **kwargs: DictLoader(
            {"r1": box(0, 0, 10, 10), "r2": box(10, 0, 20, 10)}
        ),
    )
    return made


def test_update_uses_the_given_processor(monkeypatch):
    made = _offline(monkeypatch)
    config = ProcessorConfig(
        od_strategy=OpenDomainStrategy.AS_IS,
        snap_strategy=SnapStrategy.ONLY_VERTICES,
        threshold_overlap_percentage=30,
    )
    processor = SnapGeometryProcessor(config)

    result = grb_module.update_featurecollection_to_actual_grb(
        FEATURECOLLECTION, "id", crs="EPSG:31370", processor=processor
    )

    assert made[0].processor is processor
    assert made[0].processor.config.threshold_overlap_percentage == 30
    assert result["result"]["features"]


def test_update_default_processor_is_unchanged(monkeypatch):
    made = _offline(monkeypatch)
    grb_module.update_featurecollection_to_actual_grb(
        FEATURECOLLECTION, "id", crs="EPSG:31370"
    )
    assert isinstance(made[0].processor, AlignerGeometryProcessor)
    assert made[0].processor.config == ProcessorConfig()


def test_run_grb_actualisation_passes_processor(monkeypatch):
    made = _offline(monkeypatch)
    config = ProcessorConfig(od_strategy=OpenDomainStrategy.AS_IS)
    run_grb_actualisation(
        FEATURECOLLECTION,
        crs="EPSG:31370",
        processor_id=ProcessorID.SNAP,
        processor_config=config,
    )
    assert isinstance(made[0].processor, SnapGeometryProcessor)
    assert made[0].processor.config.od_strategy == OpenDomainStrategy.AS_IS
