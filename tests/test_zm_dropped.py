"""Z and M values are dropped on load, with one warning per load (#213)."""

import logging

import pytest
from shapely import from_wkt
from shapely import has_m
from shapely import has_z

from brdr.geometry_utils import normalize_geometries
from brdr.geometry_utils import normalize_geometry
from brdr.loader import DictLoader

SQUARE_2D = "POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0))"


def _zm_warnings(caplog):
    return [
        r
        for r in caplog.records
        if r.levelno == logging.WARNING and "values dropped" in r.getMessage()
    ]


@pytest.mark.parametrize(
    "wkt, expected",
    [
        ("POLYGON M ((0 0 5, 10 0 5, 10 10 5, 0 10 5, 0 0 5))", SQUARE_2D),
        ("LINESTRING M (0 0 1, 10 0 2, 10 10 3)", "LINESTRING (0 0, 10 0, 10 10)"),
        ("POINT M (1 2 3)", "POINT (1 2)"),
        ("POLYGON Z ((0 0 5, 10 0 5, 10 10 5, 0 10 5, 0 0 5))", SQUARE_2D),
        ("POLYGON ZM ((0 0 5 1, 10 0 5 1, 10 10 5 1, 0 10 5 1, 0 0 5 1))", SQUARE_2D),
    ],
)
def test_z_and_m_geometries_are_normalised_to_2d(wkt, expected):
    geometry = from_wkt(wkt)
    for normalized in (
        normalize_geometry(geometry),
        normalize_geometries([geometry], feature_ids=["a"])[0],
    ):
        assert not has_z(normalized) and not has_m(normalized)
        assert normalized.equals(from_wkt(expected))


def test_one_warning_per_load_for_z_and_m(caplog):
    data = {
        "z1": from_wkt("POLYGON Z ((0 0 1, 10 0 1, 10 10 1, 0 0 1))"),
        "z2": from_wkt("POLYGON Z ((20 0 1, 30 0 1, 30 10 1, 20 0 1))"),
        "m1": from_wkt("LINESTRING M (0 0 1, 10 0 2)"),
        "flat": from_wkt(SQUARE_2D),
    }
    with caplog.at_level(logging.WARNING, logger="BRDR"):
        collection = DictLoader(data).load_data()
    warnings = _zm_warnings(caplog)
    assert len(warnings) == 1
    message = warnings[0].getMessage()
    assert message.startswith("Z and M values dropped during loading")
    assert "2 of 4 geometries had Z values, 1 had M values" in message
    for feature in collection.features.values():
        assert not has_z(feature.geometry) and not has_m(feature.geometry)


def test_m_only_warning_names_m(caplog):
    with caplog.at_level(logging.WARNING, logger="BRDR"):
        normalize_geometries(
            [from_wkt("POINT M (1 2 3)"), from_wkt("POINT M (3 4 5)")],
            feature_ids=[1, 2],
        )
    warnings = _zm_warnings(caplog)
    assert len(warnings) == 1
    assert warnings[0].getMessage().startswith("M values dropped")


def test_2d_load_logs_nothing_and_keeps_geometries(caplog):
    geometry = from_wkt(SQUARE_2D)
    with caplog.at_level(logging.WARNING, logger="BRDR"):
        result = normalize_geometries([geometry], feature_ids=[1])[0]
    assert result is geometry
    assert not _zm_warnings(caplog)


# Load-time warnings reach the Aligner feedback (#393)


class FeedbackStub:
    """Collects messages like a QgsProcessingFeedback (brdrQ) would."""

    def __init__(self):
        self.messages = []

    def pushInfo(self, text):
        self.messages.append(text)


ZM_DATA = {
    "z1": "POLYGON Z ((0 0 1, 10 0 1, 10 10 1, 0 0 1))",
    "z2": "POLYGON Z ((20 0 1, 30 0 1, 30 10 1, 20 0 1))",
    "m1": "POLYGON M ((40 0 1, 50 0 1, 50 10 1, 40 0 1))",
    "flat": SQUARE_2D,
}


def _zm_data():
    return {key: from_wkt(wkt) for key, wkt in ZM_DATA.items()}


def _zm_messages(feedback):
    return [m for m in feedback.messages if "values dropped" in m]


@pytest.mark.parametrize("load", ["load_thematic_data", "load_reference_data"])
def test_zm_warning_reaches_aligner_feedback_once_per_load(load, caplog):
    from brdr.aligner import Aligner

    feedback = FeedbackStub()
    aligner = Aligner(crs="EPSG:31370", feedback=feedback)
    with caplog.at_level(logging.WARNING, logger="BRDR"):
        getattr(aligner, load)(DictLoader(_zm_data()))
    messages = _zm_messages(feedback)
    assert messages == [
        "Z and M values dropped during loading: brdr works in 2D and its output "
        "is always 2D (2 of 4 geometries had Z values, 1 had M values)."
    ]
    # Sent to the feedback instead of the "BRDR" logger, as Logger does.
    assert not _zm_warnings(caplog)

    # A second load gives a second (single) message.
    getattr(aligner, load)(DictLoader(_zm_data()))
    assert len(_zm_messages(feedback)) == 2


def test_zm_warning_without_feedback_goes_to_brdr_logger(caplog):
    from brdr.aligner import Aligner

    aligner = Aligner(crs="EPSG:31370")
    with caplog.at_level(logging.WARNING, logger="BRDR"):
        aligner.load_thematic_data(DictLoader(_zm_data()))
    assert len(_zm_warnings(caplog)) == 1


def test_other_load_warnings_reach_aligner_feedback(caplog):
    from brdr.aligner import Aligner

    feedback = FeedbackStub()
    aligner = Aligner(crs="EPSG:31370", feedback=feedback)
    bowtie = from_wkt("POLYGON ((0 0, 10 10, 10 0, 0 10, 0 0))")
    with caplog.at_level(logging.WARNING, logger="BRDR"):
        aligner.load_thematic_data(DictLoader({"bowtie": bowtie}))
    repaired = [m for m in feedback.messages if "repaired Polygon" in m]
    assert len(repaired) == 1
    assert repaired[0].startswith("Feature 'bowtie' during loading")
    assert not [r for r in caplog.records if "repaired" in r.getMessage()]


def test_feedback_scope_ends_with_the_load(caplog):
    from brdr.aligner import Aligner

    feedback = FeedbackStub()
    Aligner(crs="EPSG:31370", feedback=feedback).load_thematic_data(
        DictLoader(_zm_data())
    )
    # Outside Aligner.load_*_data, brdr logs to the "BRDR" logger again.
    with caplog.at_level(logging.WARNING, logger="BRDR"):
        DictLoader(_zm_data()).load_data()
    assert len(_zm_warnings(caplog)) == 1
    assert len(_zm_messages(feedback)) == 1


# Exports warn once when their input geometries carry Z/M (#394)

Z_SQUARE = "POLYGON Z ((0 0 5, 10 0 5, 10 10 5, 0 10 5, 0 0 5))"
M_SQUARE = "POLYGON M ((20 0 5, 30 0 5, 30 10 5, 20 10 5, 20 0 5))"


def _featurecollection(*wkts):
    return {
        "type": "FeatureCollection",
        "features": [
            {
                "type": "Feature",
                "id": i,
                "properties": {"gid": i},
                "geometry": from_wkt(wkt).__geo_interface__,
            }
            for i, wkt in enumerate(wkts)
        ],
    }


def test_geojson_file_export_warns_once_for_z(tmp_path, caplog):
    import json

    from brdr.utils.features import write_featurecollection_to_geojson

    path = tmp_path / "out.geojson"
    with caplog.at_level(logging.WARNING, logger="BRDR"):
        write_featurecollection_to_geojson(
            str(path), _featurecollection(Z_SQUARE, Z_SQUARE, SQUARE_2D)
        )
    warnings = _zm_warnings(caplog)
    assert len(warnings) == 1
    assert warnings[0].getMessage() == (
        "Z values dropped during GeoJSON file export: brdr works in 2D and its "
        "output is always 2D (2 of 3 geometries had Z values, 0 had M values)."
    )
    written = json.loads(path.read_text(encoding="utf-8"))
    ring = written["features"][0]["geometry"]["coordinates"][0]
    assert all(len(coordinate) == 2 for coordinate in ring)


def test_geopackage_export_warns_once_for_z(tmp_path, caplog):
    import geopandas as gpd

    from brdr.utils.features import write_featurecollection_to_geopackage

    path = tmp_path / "out.gpkg"
    with caplog.at_level(logging.WARNING, logger="BRDR"):
        write_featurecollection_to_geopackage(
            str(path), _featurecollection(Z_SQUARE, SQUARE_2D)
        )
    warnings = _zm_warnings(caplog)
    assert len(warnings) == 1
    assert (
        warnings[0].getMessage().startswith("Z values dropped during GeoPackage export")
    )
    assert not gpd.read_file(path).geometry.has_z.any()


def test_2d_export_logs_no_zm_warning(tmp_path, caplog):
    from brdr.utils.features import write_featurecollection_to_geojson
    from brdr.utils.features import write_featurecollection_to_geopackage

    with caplog.at_level(logging.WARNING, logger="BRDR"):
        write_featurecollection_to_geojson(
            str(tmp_path / "out.geojson"), _featurecollection(SQUARE_2D)
        )
        write_featurecollection_to_geopackage(
            str(tmp_path / "out.gpkg"), _featurecollection(SQUARE_2D)
        )
    assert not _zm_warnings(caplog)


def _collection_with_hand_made_zm():
    collection = DictLoader(
        {"a": from_wkt(SQUARE_2D), "b": from_wkt(SQUARE_2D)}
    ).load_data()
    # Changed after loading, so not 2D any more.
    collection.features["a"].geometry = from_wkt(Z_SQUARE)
    collection.features["b"].geometry = from_wkt(M_SQUARE)
    return collection


@pytest.mark.parametrize(
    "export, context, suffix",
    [
        ("to_geojson_file", "GeoJSON file export", ".geojson"),
        ("to_gpkg", "GeoPackage export", ".gpkg"),
    ],
)
def test_feature_collection_file_export_warns_once(
    tmp_path, caplog, export, context, suffix
):
    collection = _collection_with_hand_made_zm()
    with caplog.at_level(logging.WARNING, logger="BRDR"):
        # to_gpkg calls to_gdf, to_geojson_file calls to_geojson_dict: one
        # export, one warning.
        getattr(collection, export)(str(tmp_path / f"out{suffix}"))
    warnings = _zm_warnings(caplog)
    assert len(warnings) == 1
    assert (
        warnings[0].getMessage().startswith(f"Z and M values dropped during {context}")
    )
    assert "1 of 2 geometries had Z values, 1 had M values" in warnings[0].getMessage()

    caplog.clear()
    with caplog.at_level(logging.WARNING, logger="BRDR"):
        # A second export (from the cached GeoDataFrame) warns again.
        getattr(collection, export)(str(tmp_path / f"out2{suffix}"))
    assert len(_zm_warnings(caplog)) == 1


@pytest.mark.parametrize(
    "export, context, suffix",
    [
        ("to_geojson_file", "GeoJSON file export", ".geojson"),
        ("to_gpkg", "GeoPackage export", ".gpkg"),
    ],
)
def test_result_file_export_warns_once(tmp_path, caplog, export, context, suffix):
    from shapely import force_3d

    from brdr.aligner import Aligner

    aligner = Aligner(crs="EPSG:31370")
    aligner.load_thematic_data(DictLoader({"a": from_wkt(SQUARE_2D)}))
    aligner.load_reference_data(DictLoader({"r": from_wkt(SQUARE_2D)}))
    result = aligner.process(relevant_distances=[1])
    for results_dict in result.results.values():
        for process_result in results_dict.values():
            process_result["result"] = force_3d(process_result["result"], 7)
    with caplog.at_level(logging.WARNING, logger="BRDR"):
        getattr(result, export)(aligner, str(tmp_path / f"out{suffix}"))
    warnings = _zm_warnings(caplog)
    assert len(warnings) == 1
    assert warnings[0].getMessage().startswith(f"Z values dropped during {context}")
