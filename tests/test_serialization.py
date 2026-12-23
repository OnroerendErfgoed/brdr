"""JSON serialization of attribute values in every GeoJSON export path (#114)."""

import base64
import enum
import json
import logging
import uuid
from datetime import date
from datetime import datetime
from datetime import time
from datetime import timedelta
from datetime import timezone
from decimal import Decimal

import numpy as np
import pandas as pd
import pytest
from shapely import from_wkt

from brdr.aligner import Aligner
from brdr.loader import DictLoader
from brdr.utils.features import geojson_serializor
from brdr.utils.features import write_featurecollection_to_geojson
from brdr.utils.serialization import dumps_json
from brdr.utils.serialization import json_default
from brdr.utils.serialization import to_json_compatible


class _Color(enum.Enum):
    RED = "red"


class _FakeQDate:
    """Stand-in for a Qt QDate: no isoformat(), unknown to brdr."""

    def __repr__(self):
        return "FakeQDate(2024, 10, 8)"


CEST = timezone(timedelta(hours=2))

# name -> (value, expected JSON value, warns)
CASES = {
    "date": (date(2024, 10, 8), "2024-10-08", False),
    "datetime_naive": (datetime(2024, 10, 8, 8, 28, 59), "2024-10-08T08:28:59", False),
    "datetime_aware": (
        datetime(2024, 10, 8, 8, 28, 59, tzinfo=CEST),
        "2024-10-08T08:28:59+02:00",
        False,
    ),
    "time": (time(8, 28, 59), "08:28:59", False),
    "pd_Timestamp": (
        pd.Timestamp("2024-10-08 08:28:59"),
        "2024-10-08T08:28:59",
        False,
    ),
    "pd_Timestamp_tz": (
        pd.Timestamp("2024-10-08 08:28:59", tz="Europe/Brussels"),
        "2024-10-08T08:28:59+02:00",
        False,
    ),
    "pd_NaT": (pd.NaT, None, False),
    "pd_NA": (pd.NA, None, False),
    "np_int64": (np.int64(7), 7, False),
    "np_float64": (np.float64(1.5), 1.5, False),
    "np_nan": (np.float64("nan"), None, False),
    "float_nan": (float("nan"), None, False),
    "float_inf": (float("inf"), None, False),
    "np_bool": (np.bool_(True), True, False),
    "np_datetime64": (
        np.datetime64("2024-10-08T08:28:59"),
        "2024-10-08T08:28:59",
        False,
    ),
    "Decimal": (Decimal("1.10"), 1.1, False),
    "uuid": (
        uuid.UUID("12345678-1234-5678-1234-567812345678"),
        "12345678-1234-5678-1234-567812345678",
        False,
    ),
    "set": ({2, 1}, [1, 2], False),
    "Enum": (_Color.RED, "red", False),
    # base64 of the raw bytes (#491), not the Python repr "b'...'"
    "bytes": (b"\x00ab", "AGFi", False),
    "bytearray": (bytearray(b"\x00ab"), "AGFi", False),
    "memoryview": (memoryview(b"\x00ab"), "AGFi", False),
    "np_bytes": (np.bytes_(b"\x00ab"), "AGFi", False),
    "FakeQDate": (_FakeQDate(), "FakeQDate(2024, 10, 8)", True),
    "None": (None, None, False),
    "str": ("abc", "abc", False),
}

GEOM = from_wkt("POLYGON ((0 0, 0 9, 5 10, 10 0, 0 0))")
REF = from_wkt("POLYGON ((0 1, 0 10, 8 10, 10 1, 0 1))")


def _strict_load(path):
    def _reject(constant):
        raise ValueError(f"non-standard JSON constant {constant}")

    with open(path, encoding="utf-8") as f:
        return json.load(f, parse_constant=_reject)


def _aligner(value):
    aligner = Aligner(crs="EPSG:31370")
    aligner.load_thematic_data(
        DictLoader({"t1": GEOM}, data_dict_properties={"t1": {"attr": value}})
    )
    aligner.load_reference_data(DictLoader({"r1": REF}, is_reference=True))
    return aligner


def _fc_full(aligner, result, path):
    aligner.thematic_data.to_geojson_file(str(path))


def _fc_fields(aligner, result, path):
    aligner.thematic_data.to_geojson_file(str(path), fields=["attr"])


def _fc_no_geometry(aligner, result, path):
    aligner.thematic_data.to_geojson_file(
        str(path), fields=["attr"], include_geometry=False
    )


def _write_fc(aligner, result, path):
    write_featurecollection_to_geojson(str(path), aligner.thematic_data._to_geojson())


def _result_orig_attrs(aligner, result, path):
    result.to_geojson_file(aligner, str(path), add_original_attributes=True)


EXPORTS = {
    "FeatureCollection.to_geojson_file": _fc_full,
    "FeatureCollection.to_geojson_file(fields)": _fc_fields,
    "FeatureCollection.to_geojson_file(no geometry)": _fc_no_geometry,
    "write_featurecollection_to_geojson": _write_fc,
    "AlignerResult.to_geojson_file(add_original_attributes)": _result_orig_attrs,
}


@pytest.mark.parametrize("export", list(EXPORTS))
@pytest.mark.parametrize("case", list(CASES))
def test_geojson_export_serializes_attribute(case, export, tmp_path, caplog):
    value, expected, warns = CASES[case]
    aligner = _aligner(value)
    result = aligner.process(relevant_distances=[1])
    path = tmp_path / "out.geojson"

    with caplog.at_level(logging.WARNING, logger="BRDR"):
        EXPORTS[export](aligner, result, path)

    data = _strict_load(path)
    assert data["features"][0]["properties"]["attr"] == expected
    warnings = [r for r in caplog.records if "not JSON serializable" in r.message]
    if warns:
        assert len(warnings) == 1
        assert "'attr'" in warnings[0].message
        assert type(value).__qualname__ in warnings[0].message
    else:
        assert not warnings


@pytest.mark.parametrize("case", list(CASES))
def test_json_default_and_alias(case):
    value, expected, _ = CASES[case]
    assert json.loads(dumps_json({"attr": value}))["attr"] == expected
    if not isinstance(value, (float, str, type(None))) and value is not pd.NA:
        assert json_default(value) == expected
        assert geojson_serializor(value) == expected


def test_unknown_type_warns_once_per_attribute_and_type(caplog):
    features = [
        {
            "type": "Feature",
            "geometry": None,
            "properties": {"a": _FakeQDate(), "b": _FakeQDate(), "c": _FakeQDate()},
        }
        for _ in range(5)
    ]
    with caplog.at_level(logging.WARNING, logger="BRDR"):
        text = dumps_json({"type": "FeatureCollection", "features": features})
    warnings = [
        r.message for r in caplog.records if "not JSON serializable" in r.message
    ]
    assert len(warnings) == 3
    assert any("'a'" in m and "_FakeQDate" in m for m in warnings)
    assert any("'b'" in m and "_FakeQDate" in m for m in warnings)
    assert any("'c'" in m and "_FakeQDate" in m for m in warnings)
    assert json.loads(text)["features"][4]["properties"]["a"] == (
        "FakeQDate(2024, 10, 8)"
    )


def test_bytes_attribute_roundtrips_via_base64(tmp_path):
    """Regression #491: bytes were written as the repr "b'...'"."""
    blob = bytes(range(256))
    aligner = _aligner(blob)
    result = aligner.process(relevant_distances=[1])
    path = tmp_path / "out.geojson"
    result.to_geojson_file(aligner, str(path), add_original_attributes=True)
    value = _strict_load(path)["features"][0]["properties"]["attr"]
    assert isinstance(value, str) and not value.startswith("b'")
    assert base64.b64decode(value, validate=True) == blob


def test_nested_values_and_input_not_modified():
    value = {"d": date(2024, 10, 8), "l": [np.int64(1), float("nan")], (1, 2): "t"}
    original = dict(value)
    assert to_json_compatible(value) == {
        "d": "2024-10-08",
        "l": [1, None],
        "[1, 2]": "t",
    }
    assert value == original


def test_feature_geometry_is_passed_through():
    geometry = {"type": "Point", "coordinates": (1.0, 2.0)}
    feature = {"type": "Feature", "geometry": geometry, "properties": {}}
    assert to_json_compatible(feature)["geometry"] is geometry


def test_nat_in_datetime_column_is_null(tmp_path):
    # mixed column: a datetime and a missing value
    aligner = Aligner(crs="EPSG:31370")
    aligner.load_thematic_data(
        DictLoader(
            {"t1": GEOM, "t2": GEOM},
            data_dict_properties={
                "t1": {"attr": pd.Timestamp("2024-10-08 08:28:59")},
                "t2": {"attr": pd.NaT},
            },
        )
    )
    path = tmp_path / "out.geojson"
    aligner.thematic_data.to_geojson_file(str(path), fields=["attr"])
    values = [f["properties"]["attr"] for f in _strict_load(path)["features"]]
    assert values == ["2024-10-08T08:28:59", None]
