"""Regression tests for fixes made in the 0.18.0 release review."""

import pytest
from shapely import box

from brdr.aligner import Aligner
from brdr.be.grb.grb import _last_version_date
from brdr.configs import AlignerConfig
from brdr.configs import ProcessorConfig
from brdr.enums import AlignerResultType
from brdr.enums import Evaluation
from brdr.loader import DictLoader
from brdr.loader import GeoDataFrameLoader
from brdr.processor import AlignerGeometryProcessor
from brdr.utils import coverage_ratio
from brdr.utils import write_featurecollection_to_geopackage


def _aligner(max_workers):
    # area_limit makes the processing of the large feature "t" fail.
    aligner = Aligner(
        crs="EPSG:31370",
        config=AlignerConfig(max_workers=max_workers),
        processor=AlignerGeometryProcessor(ProcessorConfig(area_limit=10)),
    )
    aligner.load_thematic_data(
        DictLoader({"t": box(0, 0, 10, 10), "ok": box(20, 0, 22, 2)})
    )
    aligner.load_reference_data(
        DictLoader({"r": box(0.5, 0.5, 10.5, 10.5), "r2": box(20, 0, 22, 2.3)})
    )
    return aligner


@pytest.mark.parametrize("max_workers", [-1, 2])
def test_failed_feature_is_handled_the_same_serial_and_threaded(max_workers):
    aligner = _aligner(max_workers)
    results = aligner.process(relevant_distances=[1]).results
    assert results["t"][1] is None
    assert results["ok"][1] is not None

    # predict and evaluate don't crash on the failed feature
    predictions = aligner.predict(relevant_distances=[0.5, 1]).results
    assert set(predictions["t"]) == {0.5, 1}
    evaluated = aligner.evaluate(relevant_distances=[0, 0.5, 1]).to_geojson(
        aligner, result_type=AlignerResultType.EVALUATED_PREDICTIONS
    )
    labels = {
        f["properties"]["brdr_id"]: f["properties"]["brdr_evaluation"]
        for f in evaluated["features"]
    }
    assert labels["t"] == Evaluation.TO_CHECK_NO_PREDICTION


def test_difference_metrics_for_part_of_the_features():
    aligner = _aligner(-1)
    results = aligner.process(relevant_distances=[1]).results
    metrics = aligner.get_difference_metrics_for_thematic_data(
        dict_processresults={"t": results["t"], "ok": results["ok"]}
    )
    assert set(metrics) == {"t", "ok"}
    assert metrics["t"] == {1: 0}


def test_last_version_date():
    field = "brdr_metadata"
    assert (
        str(_last_version_date({field: '{"last_version_date": "2020-01-02"}'}, field))
        == "2020-01-02"
    )
    assert _last_version_date({field: {"last_version_date": ""}}, field) is None
    assert _last_version_date({field: "not json"}, field) is None
    assert _last_version_date({}, field) is None
    assert _last_version_date({field: {}}, None) is None


def test_coverage_ratio_empty():
    assert coverage_ratio([]) == 0.0


def test_geodataframe_loader_requires_id_property():
    with pytest.raises(ValueError, match="id_property"):
        GeoDataFrameLoader(data=None)


@pytest.mark.parametrize("with_crs", [True, False])
def test_write_empty_featurecollection_to_geopackage(tmp_path, with_crs):
    # E.g. a GRB update that finds no changes: an empty, readable layer.
    import geopandas as gpd

    fc = {"type": "FeatureCollection", "features": []}
    if with_crs:
        fc["crs"] = {"type": "name", "properties": {"name": "EPSG:31370"}}
    path = tmp_path / "empty.gpkg"
    write_featurecollection_to_geopackage(str(path), fc, layer_name="empty")
    gdf = gpd.read_file(path, layer="empty")
    assert len(gdf) == 0
    assert gdf.geometry.name == "geometry"
    assert (gdf.crs is not None) == with_crs


def test_grb_change_dates_default_to_the_day_of_the_call(monkeypatch):
    """date_start/date_end defaulted to the import date (date.today() as a
    default argument), which is stale in a long-running session."""
    import datetime as dt

    import brdr.be.grb.utils as grb_utils

    class _Date(dt.date):
        @classmethod
        def today(cls):
            return cls(2031, 5, 4)

    monkeypatch.setattr(grb_utils, "date", _Date)
    assert grb_utils._date_or_today(grb_utils._TODAY) == dt.date(2031, 5, 4)
    assert grb_utils._date_or_today(None) is None  # explicit None: no filter
    given = dt.date(2020, 1, 1)
    assert grb_utils._date_or_today(given) is given
