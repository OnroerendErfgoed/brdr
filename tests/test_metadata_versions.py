"""Unreadable base metadata is reported (#510), old/unknown metadata versions give
a clear signal (#511), and a missing last_version_date is visible (#509)."""

import copy
import json
import logging

import pytest
from shapely import box
from shapely import from_wkt

import brdr.be.grb.grb as grb_module
from brdr import metadata as md
from brdr.aligner import Aligner
from brdr.configs import AlignerConfig
from brdr.descriptor import AlignerDescriptor
from brdr.loader import DictLoader
from brdr.utils.common import is_brdr_observation


def _real_metadata():
    config = AlignerConfig(log_metadata=True, add_observations=True)
    aligner = Aligner(crs="EPSG:31370", config=config)
    aligner.load_thematic_data(
        DictLoader({"t": from_wkt("POLYGON ((0 0, 0 10, 10 10, 10 0, 0 0))")})
    )
    aligner.load_reference_data(
        DictLoader({"r": from_wkt("POLYGON ((0 0, 0 10, 10 10, 10 0, 0 0))")})
    )
    return aligner.process([1]).results["t"][1]["metadata"]


@pytest.fixture(scope="module")
def good_metadata():
    return _real_metadata()


def _read(payload, caplog, field="meta"):
    descriptor = AlignerDescriptor()
    caplog.clear()
    with caplog.at_level(logging.DEBUG, logger="BRDR"):
        obs = descriptor.get_base_observation(
            feature_properties={field: payload}, metadata_field=field, cache_key="f42"
        )
    warnings = [r for r in caplog.records if r.levelno >= logging.WARNING]
    return obs, warnings


def test_valid_metadata_is_read_without_warning(good_metadata, caplog):
    obs, warnings = _read(good_metadata, caplog)
    assert is_brdr_observation(obs)
    assert obs["area"] == pytest.approx(100.0)
    assert warnings == []


def test_valid_metadata_json_text_is_read_without_warning(good_metadata, caplog):
    obs, warnings = _read(json.dumps(good_metadata), caplog)
    assert is_brdr_observation(obs)
    assert warnings == []


def _truncated(good_metadata):
    text = json.dumps(good_metadata)
    return text[:254]


@pytest.mark.parametrize(
    "make_payload, expected",
    [
        (lambda m: json.dumps(json.dumps(m)), "double-encoded"),
        (lambda m: repr(m), "single quotes"),
        (_truncated, "254"),
        (lambda m: "this is not json", "not valid JSON"),
        (lambda m: b"\xff\xfe", "bytes"),
        (lambda m: 12.5, "float"),
        (lambda m: {}, "no brdr observation"),
    ],
    ids=[
        "double-encoded",
        "single-quotes",
        "truncated",
        "not-json",
        "bytes",
        "number",
        "empty-dict",
    ],
)
def test_unreadable_metadata_returns_none_and_warns(
    good_metadata, caplog, make_payload, expected
):
    obs, warnings = _read(make_payload(good_metadata), caplog)
    assert obs is None
    assert len(warnings) == 1
    message = warnings[0].getMessage()
    assert "f42" in message and "meta" in message
    assert expected in message


def test_missing_field_is_not_a_warning(caplog):
    obs, warnings = _read(None, caplog)
    assert obs is None
    assert warnings == []


def test_unreadable_metadata_warns_once_per_feature(caplog):
    descriptor = AlignerDescriptor()
    with caplog.at_level(logging.DEBUG, logger="BRDR"):
        for _ in range(3):
            descriptor.get_base_observation(
                feature_properties={"meta": "nope"},
                metadata_field="meta",
                cache_key="f1",
            )
    assert len([r for r in caplog.records if r.levelno >= logging.WARNING]) == 1


# --- #511: versions -----------------------------------------------------------


def _metadata_0_15_1(good_metadata):
    """Nested format of brdr 0.15.1: the feature of interest is a dict."""
    old = copy.deepcopy(good_metadata)
    for obs in old["observations"]:
        obs["has_feature_of_interest"] = {"id": obs["has_feature_of_interest"]}
    return old


def test_old_nested_metadata_raises_unsupported_version(good_metadata):
    with pytest.raises(md.UnsupportedMetadataVersion, match="0.15.3 or older"):
        md.reverse_metadata_observations_to_brdr_observation(
            _metadata_0_15_1(good_metadata)
        )


def test_unsupported_version_is_a_value_error(good_metadata):
    with pytest.raises(ValueError):
        md.reverse_metadata_observations_to_brdr_observation(
            _metadata_0_15_1(good_metadata)
        )


def test_old_metadata_in_descriptor_returns_none_with_version_warning(
    good_metadata, caplog
):
    obs, warnings = _read(_metadata_0_15_1(good_metadata), caplog)
    assert obs is None
    assert len(warnings) == 1
    assert "UnsupportedMetadataVersion" in warnings[0].getMessage()
    assert "0.15.3 or older" in warnings[0].getMessage()


def test_empty_metadata_of_0_15_2_gives_empty_dict():
    assert md.reverse_metadata_observations_to_brdr_observation({}) == {}


def test_current_metadata_is_detected_as_current_version(good_metadata):
    assert md.detect_metadata_version(good_metadata) == md.CURRENT_METADATA_VERSION


def test_unknown_declared_version_raises(good_metadata):
    future = {**good_metadata, md.METADATA_VERSION_KEY: "99"}
    with pytest.raises(md.UnsupportedMetadataVersion, match="99"):
        md.reverse_metadata_observations_to_brdr_observation(future)


@pytest.fixture
def fake_version_2():
    """Registers a fake future version "2" and removes it afterwards."""

    def forward(process_result, reference_lookup):
        return [{"fake": True}]

    def reverse(metadata):
        base = md._reverse_metadata_v1(metadata["v1_payload"])
        base["brdr_version"] = "fake-2"
        return base

    md.register_metadata_converter(
        md.MetadataConverter(version="2", forward=forward, reverse=reverse)
    )
    yield forward
    md._METADATA_CONVERTERS.pop("2", None)


def test_future_version_dispatches_to_its_registered_converter(
    good_metadata, fake_version_2
):
    future = {md.METADATA_VERSION_KEY: 2, "v1_payload": good_metadata}
    back = md.reverse_metadata_observations_to_brdr_observation(
        {**future, "actuation": {}, "observations": []}
    )
    assert back["brdr_version"] == "fake-2"
    assert back["area"] == pytest.approx(100.0)
    assert md.get_metadata_converter("2").forward({}, {}) == [{"fake": True}]


def test_future_version_works_through_the_descriptor(good_metadata, fake_version_2):
    future = {
        md.METADATA_VERSION_KEY: "2",
        "v1_payload": good_metadata,
        "actuation": {},
        "observations": [],
    }
    obs = AlignerDescriptor().get_base_observation(
        feature_properties={"m": future}, metadata_field="m"
    )
    assert is_brdr_observation(obs)
    assert obs["brdr_version"] == "fake-2"


def test_converter_is_gone_after_unregistering(good_metadata):
    with pytest.raises(md.UnsupportedMetadataVersion):
        md.get_metadata_converter("2")


# --- #509: GRB update without last_version_date -------------------------------


def test_grb_update_warns_once_when_last_version_date_is_missing(
    monkeypatch, caplog, good_metadata
):
    monkeypatch.setattr(
        grb_module,
        "GRBActualLoader",
        lambda **kwargs: DictLoader({"r1": box(0, 0, 10, 10)}),
    )
    features = [
        {
            "type": "Feature",
            "properties": {"id": str(i), "brdr_metadata": good_metadata},
            "geometry": {
                "type": "Polygon",
                "coordinates": [[[0, 0], [10, 0], [10, 9.8], [0, 9.8], [0, 0]]],
            },
        }
        for i in range(3)
    ]
    fc = {"type": "FeatureCollection", "features": features}
    with caplog.at_level(logging.DEBUG, logger="BRDR"):
        grb_module.update_featurecollection_to_actual_grb(fc, "id", crs="EPSG:31370")
    msgs = [
        r.getMessage()
        for r in caplog.records
        if r.levelno == logging.WARNING and "last_version_date" in r.getMessage()
    ]
    assert len(msgs) == 1
    assert "3 of 3" in msgs[0]
