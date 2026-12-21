import copy
import json

import pytest

from brdr.constants import EVALUATION_FIELD_NAME
from brdr.enums import AlignerResultType
from brdr.enums import Evaluation
from brdr.enums import FullReferenceStrategy
from brdr.enums import PredictionStrategy
from brdr.enums import ProcessorID
from brdr.ops import AlignmentRun
from brdr.ops import UnknownReferenceSourceError
from brdr.ops import UnknownThematicSourceError
from brdr.ops import build_processor
from brdr.ops import list_reference_sources
from brdr.ops import prediction_strategy_to_params
from brdr.ops import resolve_reference_loader
from brdr.ops import resolve_thematic_loader
from brdr.ops import run_alignment
from brdr.ops import run_evaluation
from brdr.ops import run_grb_actualisation
from brdr.ops import run_prediction
from brdr.ops import summarize_grb_actualisation
from brdr.aligner import Aligner
from brdr.loader import GeoJsonFileLoader
from brdr.loader import GeoJsonLoader
from brdr.nl.loader import BRKLoader
from brdr.osm.loader import OSMLoader
from brdr.be.be import BeCadastralParcelLoader
from brdr.be.grb.loader import GRBFiscalParcelLoader
from brdr.processor import AlignerGeometryProcessor
from brdr.processor import SnapGeometryProcessor
from tests.base_result_data import ID_PROPERTY
from tests.base_result_data import METADATA_FIELD
from tests.base_result_data import write_base_result

THEMATIC_FC = {
    "type": "FeatureCollection",
    "crs": {"type": "name", "properties": {"name": "urn:ogc:def:crs:EPSG::31370"}},
    "features": [
        {
            "type": "Feature",
            "properties": {"id": "t1"},
            "geometry": {
                "type": "Polygon",
                "coordinates": [[[0, 0], [0, 10], [10, 10], [10, 0], [0, 0]]],
            },
        }
    ],
}

REFERENCE_FC = {
    "type": "FeatureCollection",
    "crs": {"type": "name", "properties": {"name": "urn:ogc:def:crs:EPSG::31370"}},
    "features": [
        {
            "type": "Feature",
            "properties": {"id": "r1"},
            "geometry": {
                "type": "Polygon",
                "coordinates": [
                    [[0.5, 0.5], [0.5, 10.5], [10.5, 10.5], [10.5, 0.5], [0.5, 0.5]]
                ],
            },
        }
    ],
}


def _two_feature_thematic():
    fc = copy.deepcopy(THEMATIC_FC)
    other = copy.deepcopy(fc["features"][0])
    other["properties"] = {"id": "t2"}
    fc["features"].append(other)
    return fc


@pytest.fixture
def spy(monkeypatch):
    """Records the keyword arguments of an `Aligner` method and calls through."""

    def install(method_name):
        calls = []
        original = getattr(Aligner, method_name)

        def wrapper(self, *args, **kwargs):
            calls.append(kwargs)
            return original(self, *args, **kwargs)

        monkeypatch.setattr(Aligner, method_name, wrapper)
        return calls

    return install


@pytest.fixture
def thematic_path(tmp_path):
    path = tmp_path / "thematic.geojson"
    path.write_text(json.dumps(THEMATIC_FC), encoding="utf-8")
    return str(path)


@pytest.fixture
def reference_path(tmp_path):
    path = tmp_path / "reference.geojson"
    path.write_text(json.dumps(REFERENCE_FC), encoding="utf-8")
    return str(path)


def test_resolve_thematic_loader_plain_path(thematic_path):
    loader = resolve_thematic_loader(thematic_path)
    assert isinstance(loader, GeoJsonFileLoader)


def test_resolve_thematic_loader_prefixed_path(thematic_path):
    loader = resolve_thematic_loader(f"geojson:{thematic_path}")
    assert isinstance(loader, GeoJsonFileLoader)


def test_resolve_thematic_loader_empty_spec_raises():
    with pytest.raises(UnknownThematicSourceError):
        resolve_thematic_loader("")


def test_resolve_reference_loader_unknown_prefix_raises():
    aligner = Aligner(crs="EPSG:31370")
    with pytest.raises(UnknownReferenceSourceError, match="geojson:, grb:"):
        resolve_reference_loader("wfs:http://example.com", aligner)


def test_resolve_reference_loader_geojson(reference_path):
    aligner = Aligner(crs="EPSG:31370")
    loader = resolve_reference_loader(f"geojson:{reference_path}", aligner)
    assert isinstance(loader, GeoJsonFileLoader)
    assert loader.is_reference is True


def test_run_alignment_returns_alignment_run(thematic_path, reference_path):
    run = run_alignment(
        thematic_path,
        f"geojson:{reference_path}",
        relevant_distances=[0.1, 1.0],
        crs="EPSG:31370",
    )
    assert isinstance(run, AlignmentRun)

    geojson = run.to_geojson()
    assert "result" in geojson
    assert geojson["result"]["features"]

    summary = run.summarize()
    assert summary["thematic_feature_count"] == 1
    assert summary["relevant_distances"] == [0.1, 1.0]


def test_run_alignment_requires_at_least_one_distance(thematic_path, reference_path):
    with pytest.raises(ValueError):
        run_alignment(
            thematic_path,
            f"geojson:{reference_path}",
            relevant_distances=[],
            crs="EPSG:31370",
        )


def test_run_alignment_writes_output_files(thematic_path, reference_path, tmp_path):
    run = run_alignment(
        thematic_path,
        f"geojson:{reference_path}",
        relevant_distances=[1.0],
        crs="EPSG:31370",
    )
    out_dir = tmp_path / "out"
    run.save(str(out_dir))
    written = list(out_dir.glob("*.geojson"))
    assert written, "expected at least one .geojson file to be written"


def test_resolve_thematic_loader_inline_dict():
    loader = resolve_thematic_loader(THEMATIC_FC)
    assert isinstance(loader, GeoJsonLoader)
    assert loader.input is THEMATIC_FC


def test_resolve_reference_loader_inline_dict():
    aligner = Aligner(crs="EPSG:31370")
    loader = resolve_reference_loader(REFERENCE_FC, aligner)
    assert isinstance(loader, GeoJsonLoader)
    assert loader.is_reference is True


def test_run_alignment_with_inline_geojson_dicts():
    # Mirrors an MCP tool call: data arrives as dicts, not file paths/URLs.
    run = run_alignment(
        THEMATIC_FC, REFERENCE_FC, relevant_distances=[1.0], crs="EPSG:31370"
    )
    assert isinstance(run, AlignmentRun)
    assert run.summarize()["thematic_feature_count"] == 1


def test_run_evaluation_passes_distances_and_default_strategy_to_evaluate(
    thematic_path, reference_path, spy
):
    # Catches: relevant_distances / the documented defaults of
    # full_reference_strategy, max_predictions and multi_to_best_prediction
    # being dropped or changed on the way to Aligner.evaluate.
    calls = spy("evaluate")
    run = run_evaluation(
        thematic_path,
        f"geojson:{reference_path}",
        relevant_distances=[0.0, 0.5, 1.0],
        crs="EPSG:31370",
    )
    assert calls == [
        {
            "relevant_distances": [0.0, 0.5, 1.0],
            "thematic_ids": None,
            "full_reference_strategy": FullReferenceStrategy.NO_FULL_REFERENCE,
            "max_predictions": -1,
            "multi_to_best_prediction": True,
        }
    ]
    geojson = run.to_geojson(result_type=AlignerResultType.EVALUATED_PREDICTIONS)
    assert geojson["result"]["features"]


def test_run_evaluation_passes_max_predictions_and_multi_to_best(
    thematic_path, reference_path, spy
):
    # Catches: the prediction-strategy parameters being silently dropped.
    calls = spy("evaluate")
    run_evaluation(
        thematic_path,
        f"geojson:{reference_path}",
        relevant_distances=[0.0, 0.5, 1.0],
        max_predictions=1,
        multi_to_best_prediction=False,
        full_reference_strategy=FullReferenceStrategy.PREFER_FULL_REFERENCE,
        crs="EPSG:31370",
    )
    assert len(calls) == 1
    assert calls[0]["max_predictions"] == 1
    assert calls[0]["multi_to_best_prediction"] is False
    assert (
        calls[0]["full_reference_strategy"]
        == FullReferenceStrategy.PREFER_FULL_REFERENCE
    )


def test_run_prediction_returns_alignment_run(thematic_path, reference_path):
    run = run_prediction(
        thematic_path,
        f"geojson:{reference_path}",
        relevant_distances=[0.1, 0.5, 1.0],
        crs="EPSG:31370",
    )
    assert isinstance(run, AlignmentRun)
    geojson = run.to_geojson()
    assert "result" in geojson
    summary = run.summarize()
    assert summary["thematic_feature_count"] == 1


def test_run_prediction_default_distances(thematic_path, reference_path, spy):
    # Without distances, run_prediction hands None to Aligner.predict, which
    # falls back to its own range. Catches: a different default (e.g. [])
    # replacing it, which would predict nothing.
    calls = spy("predict")
    run = run_prediction(thematic_path, f"geojson:{reference_path}", crs="EPSG:31370")
    assert calls[0]["relevant_distances"] is None
    assert len(run.result.results["t1"]) > 1


def test_run_alignment_with_processor_id(thematic_path, reference_path):
    run = run_alignment(
        thematic_path,
        f"geojson:{reference_path}",
        relevant_distances=[1.0],
        processor_id=ProcessorID.SNAP,
        crs="EPSG:31370",
    )
    assert isinstance(run, AlignmentRun)
    assert isinstance(run.aligner.processor, SnapGeometryProcessor)


def test_run_alignment_with_thematic_ids(reference_path):
    # Catches: thematic_ids being ignored (all features would be processed).
    run = run_alignment(
        _two_feature_thematic(),
        f"geojson:{reference_path}",
        relevant_distances=[1.0],
        thematic_ids=["t1"],
        crs="EPSG:31370",
    )
    assert set(run.result.results) == {"t1"}


def test_build_processor_default_is_aligner_geometry_processor():
    processor = build_processor()
    assert isinstance(processor, AlignerGeometryProcessor)


def test_build_processor_snap():
    processor = build_processor(ProcessorID.SNAP)
    assert isinstance(processor, SnapGeometryProcessor)


def test_build_processor_unknown_id_raises():
    with pytest.raises(ValueError, match="Unknown processor id"):
        build_processor("not-a-processor-id")


@pytest.mark.parametrize(
    "strategy, expected",
    [
        (PredictionStrategy.BEST, (1, True)),
        (PredictionStrategy.ALL, (-1, False)),
        (PredictionStrategy.ORIGINAL, (1, False)),
    ],
)
def test_prediction_strategy_to_params(strategy, expected):
    assert prediction_strategy_to_params(strategy) == expected


def test_list_reference_sources_includes_all_brdrq_sources():
    prefixes = {src.prefix for src in list_reference_sources()}
    assert prefixes == {
        "geojson:",
        "grb:",
        "grb-fiscal:",
        "be-cadastral",
        "nl-brk:",
        "osm:",
    }


def test_resolve_reference_loader_grb_fiscal():
    aligner = Aligner(crs="EPSG:31370")
    loader = resolve_reference_loader("grb-fiscal:2023", aligner)
    assert isinstance(loader, GRBFiscalParcelLoader)
    assert loader.year == "2023"


def test_resolve_reference_loader_be_cadastral():
    aligner = Aligner(crs="EPSG:31370")
    loader = resolve_reference_loader("be-cadastral", aligner)
    assert isinstance(loader, BeCadastralParcelLoader)


def test_resolve_reference_loader_nl_brk_case_insensitive():
    aligner = Aligner(crs="EPSG:31370")
    loader = resolve_reference_loader("nl-brk:PERCEEL", aligner)
    assert isinstance(loader, BRKLoader)
    assert loader.brk_type.name == "perceel"


def test_resolve_reference_loader_nl_brk_unknown_raises():
    aligner = Aligner(crs="EPSG:31370")
    with pytest.raises(UnknownReferenceSourceError, match="Unknown BRK type"):
        resolve_reference_loader("nl-brk:bogus", aligner)


def test_resolve_reference_loader_osm_preset():
    aligner = Aligner(crs="EPSG:31370")
    loader = resolve_reference_loader("osm:buildings", aligner)
    assert isinstance(loader, OSMLoader)
    assert loader.osm_tags == {"building": True}


def test_resolve_reference_loader_osm_custom_tags():
    aligner = Aligner(crs="EPSG:31370")
    loader = resolve_reference_loader(
        "osm:custom", aligner, osm_tags={"amenity": "school"}
    )
    assert isinstance(loader, OSMLoader)
    assert loader.osm_tags == {"amenity": "school"}


def test_resolve_reference_loader_osm_unknown_preset_raises():
    aligner = Aligner(crs="EPSG:31370")
    with pytest.raises(UnknownReferenceSourceError, match="Unknown OSM preset"):
        resolve_reference_loader("osm:bogus", aligner)


@pytest.mark.network
def test_run_grb_actualisation(tmp_path, callback_grb_response):
    path = write_base_result(tmp_path)

    featurecollections = run_grb_actualisation(
        path,
        id_property=ID_PROPERTY,
        base_metadata_field=METADATA_FIELD,
        crs="EPSG:31370",
    )

    for feature in featurecollections["result"]["features"]:
        assert isinstance(feature["properties"][EVALUATION_FIELD_NAME], Evaluation)

    summary = summarize_grb_actualisation(featurecollections)
    assert summary["feature_count"] == 1
    assert sum(summary["evaluations"].values()) == 1
    assert summary["input_count"] == 1
    assert (
        summary["not_affected"]
        + summary["affected_unchanged"]
        + summary["affected_evaluated"]
        == 1
    )


def test_resolve_reference_loader_be_cadastral_rejects_suffix():
    aligner = Aligner(crs="EPSG:3812")
    with pytest.raises(UnknownReferenceSourceError, match="no suffix"):
        resolve_reference_loader("be-cadastral:foo", aligner)
