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
