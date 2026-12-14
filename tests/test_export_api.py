import importlib.util
import json
import warnings
from types import SimpleNamespace

import pytest
from shapely import from_wkt

from brdr.aligner import RESULT_GEOMETRY_NAMES
from brdr.aligner import Aligner
from brdr.aligner import AlignerResult
from brdr.loader import DictLoader


def _build_feature_collection():
    source_dict = {
        "a": from_wkt("LINESTRING (0 0, 1 1)"),
        "b": from_wkt("POINT (2 3)"),
    }
    source_props = {
        "a": {"name": "alpha", "weight": 1},
        "b": {"name": "beta", "weight": 2},
    }
    return DictLoader(
        data_dict=source_dict,
        data_dict_properties=source_props,
        is_reference=False,
    ).load_data()


def test_feature_collection_export_profiles_and_shortcuts(tmp_path):
    collection = _build_feature_collection()

    gdf_full = collection.to_gdf(profile="full")
    assert collection.id_fieldname in gdf_full.columns
    assert "geometry" in gdf_full.columns
    assert "name" in gdf_full.columns

    gdf_minimal = collection.to_gdf(profile="minimal")
    assert set(gdf_minimal.columns) == {collection.id_fieldname, "geometry"}

    geojson_payload = collection.to_geojson_dict(profile="minimal")
    assert geojson_payload["type"] == "FeatureCollection"

    export_gdf = collection.export("gdf", profile="minimal")
    assert set(export_gdf.columns) == {collection.id_fieldname, "geometry"}

    out_geojson = tmp_path / "collection.geojson"
    info = collection.export("geojson", path=str(out_geojson), profile="full")
    assert info["format"] == "geojson"
    assert out_geojson.exists()
    with out_geojson.open("r", encoding="utf-8") as fp:
        payload = json.load(fp)
    assert payload["type"] == "FeatureCollection"


def test_aligner_result_export_shortcuts_smoke():
    thematic = _build_feature_collection()
    aligner_stub = SimpleNamespace(thematic_data=thematic, crs=thematic.crs)
    process_results = {
        "a": {
            1.0: {
                "result": thematic.features["a"].geometry,
                "result_diff": thematic.features["a"].geometry,
                "properties": {"score": 1.0},
            }
        }
    }
    result = AlignerResult(process_results=process_results)

    gdf = result.to_gdf(aligner_stub, profile="minimal")
    assert thematic.id_fieldname in gdf.columns
    assert "result" in gdf.columns or "geometry" in gdf.columns

    geojson_payload = result.to_geojson(aligner_stub, profile="minimal")
    assert geojson_payload["type"] == "FeatureCollection"

    exported = result.export(aligner_stub, format="gdf", profile="full")
    assert thematic.id_fieldname in exported.columns


# --------------------------------------------------------------------------
# AlignerResult export on a real Aligner
# --------------------------------------------------------------------------


@pytest.fixture
def aligned():
    aligner = Aligner(crs="EPSG:31370")
    aligner.load_thematic_data(
        DictLoader({"t1": from_wkt("POLYGON ((0 0, 0 9, 5 10, 10 0, 0 0))")})
    )
    aligner.load_reference_data(
        DictLoader(
            {"r1": from_wkt("POLYGON ((0 1, 0 10, 8 10, 10 1, 0 1))")},
            is_reference=True,
        )
    )
    return aligner, aligner.process(relevant_distances=[1, 2])


@pytest.mark.parametrize("profile", ["full", "minimal", "analysis"])
def test_to_geojson_always_returns_one_feature_collection(aligned, profile):
    aligner, result = aligned

    with warnings.catch_warnings():
        warnings.simplefilter("error", DeprecationWarning)  # new API: no warnings
        fc = result.to_geojson(aligner, profile=profile)

    assert fc["type"] == "FeatureCollection"
    assert len(fc["features"]) == 2  # one per relevant distance
    json.dumps(fc)  # serializable (the "analysis" profile used to crash)


def test_to_geojson_minimal_keeps_only_id_and_relevant_distance(aligned):
    aligner, result = aligned

    fc = result.to_geojson(aligner, profile="minimal")

    assert set(fc["features"][0]["properties"]) == {"brdr_id", "relevant_distance"}


@pytest.mark.parametrize("geometry", RESULT_GEOMETRY_NAMES)
def test_to_geojson_geometry_selects_result_geometry(aligned, geometry):
    aligner, result = aligned

    fc = result.to_geojson(aligner, geometry=geometry)

    expected = result.results["t1"][1]
    assert fc["type"] == "FeatureCollection"
    assert len(fc["features"]) == 2
    if not expected[geometry].is_empty:
        assert fc["features"][0]["geometry"] is not None


def test_to_geojson_rejects_unknown_geometry(aligned):
    aligner, result = aligned

    with pytest.raises(ValueError, match="Unknown result geometry"):
        result.to_geojson(aligner, geometry="nope")


def test_to_geojson_fields_accepts_flattened_gdf_names(aligned):
    aligner, result = aligned

    fc = result.to_geojson(aligner, fields=["properties__brdr_remark"])

    props = fc["features"][0]["properties"]
    assert "brdr_remark" in props
    assert "brdr_area" not in props


@pytest.mark.parametrize("profile", ["full", "minimal", "analysis"])
def test_geojson_file_export_is_a_valid_feature_collection(aligned, tmp_path, profile):
    aligner, result = aligned
    path = tmp_path / f"{profile}.geojson"

    result.export(aligner=aligner, format="geojson", path=str(path), profile=profile)

    assert json.loads(path.read_text(encoding="utf-8"))["type"] == "FeatureCollection"


@pytest.mark.skipif(
    importlib.util.find_spec("pyarrow") is None, reason="pyarrow is not installed"
)
@pytest.mark.parametrize("profile", ["full", "minimal", "analysis"])
def test_parquet_export_keeps_result_geometries(aligned, tmp_path, profile):
    import geopandas as gpd

    aligner, result = aligned
    path = tmp_path / f"{profile}.parquet"

    result.to_parquet(aligner, str(path), profile=profile)

    back = gpd.read_parquet(path)
    geometry_columns = {c for c in back.columns if back[c].dtype.name == "geometry"}
    assert len(back) == 2
    if profile == "minimal":
        assert geometry_columns == {"result"}
    else:
        assert geometry_columns == set(RESULT_GEOMETRY_NAMES)


def test_parquet_without_pyarrow_explains_how_to_install(
    aligned, monkeypatch, tmp_path
):
    import builtins

    real_import = builtins.__import__

    def fake_import(name, *args, **kwargs):
        if name == "pyarrow" or name.startswith("pyarrow."):
            raise ImportError("No module named 'pyarrow'")
        return real_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", fake_import)
    aligner, result = aligned

    with pytest.raises(ImportError, match=r"brdr\[parquet\]"):
        result.to_parquet(aligner, str(tmp_path / "x.parquet"))


def test_feature_collection_geojson_without_geometry_has_valid_features():
    collection = _build_feature_collection()

    fc = collection.to_geojson_dict(include_geometry=False)

    assert fc["type"] == "FeatureCollection"
    assert all(f["type"] == "Feature" and f["geometry"] is None for f in fc["features"])


# --------------------------------------------------------------------------
# Deprecated methods: still work, but warn
# --------------------------------------------------------------------------


def test_deprecated_result_methods_warn_and_match_new_api(aligned, tmp_path):
    aligner, result = aligned

    with pytest.warns(DeprecationWarning, match="to_geojson"):
        old = result.get_results_as_geojson(aligner)
    for name in RESULT_GEOMETRY_NAMES:
        assert old[name] == result.to_geojson(
            aligner, geometry=name, include_metadata=False
        )

    with pytest.warns(DeprecationWarning, match="to_gdf"):
        old_gdf = result.get_results_as_geodataframe(aligner)
    assert list(old_gdf.columns) == list(result.to_gdf(aligner).columns)

    with pytest.warns(DeprecationWarning, match="to_geojson_file"):
        result.save_results(aligner, str(tmp_path))


def test_deprecated_feature_collection_methods_warn():
    collection = _build_feature_collection()

    with pytest.warns(DeprecationWarning, match="to_geojson_dict"):
        collection.to_geojson()
    with pytest.warns(DeprecationWarning, match="to_gdf"):
        collection.to_geodataframe()


def test_tabular_export_keeps_metadata_in_one_json_column(tmp_path):
    # brdr_metadata (and the observations) are written as one JSON column,
    # so evaluate() can read them back from a GeoPackage.
    import geopandas as gpd

    from brdr.configs import AlignerConfig
    from brdr.constants import EVALUATION_FIELD_NAME
    from brdr.enums import AlignerResultType
    from brdr.enums import Evaluation
    from brdr.loader import GeoDataFrameLoader

    reference = {"r1": from_wkt("POLYGON ((0 1, 0 10, 8 10, 10 1, 0 1))")}
    aligner = Aligner(
        crs="EPSG:31370",
        config=AlignerConfig(add_observations=True, log_metadata=True),
    )
    aligner.load_thematic_data(
        DictLoader({"t1": from_wkt("POLYGON ((0 0, 0 9, 5 10, 10 0, 0 0))")})
    )
    aligner.load_reference_data(DictLoader(reference))
    result = aligner.process(relevant_distances=[2])

    gdf = result.to_gdf(aligner, include_metadata=True)
    assert not [c for c in gdf.columns if c.startswith("brdr_metadata__")]
    metadata = json.loads(gdf.iloc[0]["brdr_metadata"])
    assert set(metadata) == {"actuation", "observations"}
    relevant_distance = metadata["actuation"]["procedure"]["ssn:hasInput"][0]
    assert relevant_distance["input_value"]["type"] == "xsd:decimal"

    path = tmp_path / "aligned.gpkg"
    result.to_gpkg(aligner, str(path), layer="aligned")
    stored = gpd.read_file(path)
    id_field = aligner.thematic_data.id_fieldname
    evaluator = Aligner(crs="EPSG:31370")
    evaluator.load_thematic_data(
        GeoDataFrameLoader(
            id_property=id_field, data=stored[[id_field, "brdr_metadata", "geometry"]]
        )
    )
    evaluator.load_reference_data(DictLoader(reference))
    evaluated = evaluator.evaluate(metadata_field="brdr_metadata").get_results(
        aligner=evaluator, result_type=AlignerResultType.EVALUATED_PREDICTIONS
    )
    assert (
        evaluated["t1"][0.0]["properties"][EVALUATION_FIELD_NAME]
        == Evaluation.EQUALITY_BY_ID
    )
