import json
import re

import pytest

typer_testing = pytest.importorskip("typer.testing")

from brdr.cli.app import app  # noqa: E402  (import after importorskip)
from brdr.configs import ProcessorConfig  # noqa: E402
from brdr.enums import FullReferenceStrategy  # noqa: E402
from brdr.enums import ProcessorID  # noqa: E402
from tests.base_result_data import ID_PROPERTY  # noqa: E402
from tests.base_result_data import METADATA_FIELD  # noqa: E402
from tests.base_result_data import write_base_result  # noqa: E402

_ANSI_ESCAPE = re.compile(rb"\x1b\[[0-9;]*[A-Za-z]")


class CliRunner(typer_testing.CliRunner):
    """CliRunner whose results contain plain text.

    Typer/rich force colored output when e.g. GITHUB_ACTIONS or FORCE_COLOR is
    set (decided at import time), which puts escape codes in the middle of
    words like ``--crs``. Strip them so the assertions do not depend on the
    environment the tests run in.
    """

    def invoke(self, *args, **kwargs):
        result = super().invoke(*args, **kwargs)
        for attr in ("stdout_bytes", "stderr_bytes", "output_bytes"):
            value = getattr(result, attr, None)
            if value:
                setattr(result, attr, _ANSI_ESCAPE.sub(b"", value))
        return result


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


@pytest.fixture
def runner():
    return CliRunner()


def _summary(stdout):
    """Parses the JSON summary the commands print after their "Wrote ..." lines."""
    start = stdout.index("\n{") + 1 if "\n{" in stdout else 0
    return json.loads(stdout[start:])


@pytest.fixture
def capture_ops(monkeypatch):
    """Replaces an ops function used by the CLI with a recorder that calls
    through, so a test can assert which arguments the command passed on."""
    import brdr.cli.app as cli_app

    def install(name):
        calls = []
        original = getattr(cli_app, name)

        def wrapper(*args, **kwargs):
            calls.append((args, kwargs))
            return original(*args, **kwargs)

        monkeypatch.setattr(cli_app, name, wrapper)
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


def test_sources_command_lists_geojson_and_grb(runner):
    result = runner.invoke(app, ["sources"])
    assert result.exit_code == 0
    assert "geojson:" in result.stdout
    assert "grb:" in result.stdout
    assert "grb-fiscal:" in result.stdout
    assert "be-cadastral" in result.stdout
    assert "nl-brk:" in result.stdout
    assert "osm:" in result.stdout


def test_config_show_lists_processor_and_aligner_sections(runner):
    result = runner.invoke(app, ["config", "show"])
    assert result.exit_code == 0
    assert "[processor]" in result.stdout
    assert "[aligner]" in result.stdout
    assert "od_strategy" in result.stdout


def test_config_init_writes_yaml(runner, tmp_path):
    config_path = tmp_path / "brdr-config.yaml"
    result = runner.invoke(app, ["config", "init", str(config_path)])
    assert result.exit_code == 0
    assert config_path.exists()
    assert "processor:" in config_path.read_text(encoding="utf-8")


def test_config_init_refuses_overwrite_without_force(runner, tmp_path):
    config_path = tmp_path / "brdr-config.yaml"
    config_path.write_text("existing", encoding="utf-8")
    result = runner.invoke(app, ["config", "init", str(config_path)])
    assert result.exit_code != 0
    assert config_path.read_text(encoding="utf-8") == "existing"


def test_align_command_writes_geojson_and_prints_summary(
    runner, thematic_path, reference_path, tmp_path
):
    out_dir = tmp_path / "out"
    result = runner.invoke(
        app,
        [
            "align",
            "--crs",
            "EPSG:31370",
            "--thematic",
            thematic_path,
            "--reference",
            f"geojson:{reference_path}",
            "--relevant-distances",
            "0.1,1",
            "--output",
            str(out_dir),
        ],
    )
    assert result.exit_code == 0, result.stdout
    assert (out_dir / "align_result.geojson").exists()
    summary = _summary(result.stdout)
    assert summary["thematic_feature_count"] == 1
    assert summary["relevant_distances"] == [0.1, 1.0]


def test_align_command_unknown_reference_fails_cleanly(runner, thematic_path, tmp_path):
    result = runner.invoke(
        app,
        [
            "align",
            "--crs",
            "EPSG:31370",
            "--thematic",
            thematic_path,
            "--reference",
            "wfs:http://example.com",
            "--relevant-distances",
            "1",
            "--output",
            str(tmp_path / "out"),
        ],
    )
    assert result.exit_code != 0
    assert "Unknown reference source" in result.output


def test_evaluate_command_writes_geojson(
    runner, thematic_path, reference_path, tmp_path
):
    out_dir = tmp_path / "out"
    result = runner.invoke(
        app,
        [
            "evaluate",
            "--crs",
            "EPSG:31370",
            "--thematic",
            thematic_path,
            "--reference",
            f"geojson:{reference_path}",
            "--relevant-distances",
            "0,0.5,1",
            "--output",
            str(out_dir),
        ],
    )
    assert result.exit_code == 0, result.stdout
    assert (out_dir / "evaluate_result.geojson").exists()


def test_evaluate_command_passes_prediction_strategy_to_ops(
    runner, thematic_path, reference_path, tmp_path, capture_ops
):
    # Catches: --prediction-strategy (and --full-reference-strategy) being
    # dropped between the CLI and brdr.ops.run_evaluation.
    calls = capture_ops("run_evaluation")
    out_dir = tmp_path / "out"
    result = runner.invoke(
        app,
        [
            "evaluate",
            "--crs",
            "EPSG:31370",
            "--thematic",
            thematic_path,
            "--reference",
            f"geojson:{reference_path}",
            "--relevant-distances",
            "0,0.5,1",
            "--prediction-strategy",
            "best",
            "--full-reference-strategy",
            "prefer_full_reference",
            "--output",
            str(out_dir),
        ],
    )
    assert result.exit_code == 0, result.stdout
    assert (out_dir / "evaluate_result.geojson").exists()
    ((_, kwargs),) = calls
    assert kwargs["max_predictions"] == 1
    assert kwargs["multi_to_best_prediction"] is True
    assert (
        kwargs["full_reference_strategy"] == FullReferenceStrategy.PREFER_FULL_REFERENCE
    )


def test_align_command_passes_processor_and_thematic_ids_to_ops(
    runner, thematic_path, reference_path, tmp_path, capture_ops
):
    # Catches: --processor / --thematic-ids not reaching brdr.ops.run_alignment.
    calls = capture_ops("run_alignment")
    out_dir = tmp_path / "out"
    result = runner.invoke(
        app,
        [
            "align",
            "--crs",
            "EPSG:31370",
            "--thematic",
            thematic_path,
            "--reference",
            f"geojson:{reference_path}",
            "--relevant-distances",
            "1",
            "--processor",
            "snap",
            "--thematic-ids",
            "t1",
            "--output",
            str(out_dir),
        ],
    )
    assert result.exit_code == 0, result.stdout
    assert (out_dir / "align_result.geojson").exists()
    ((_, kwargs),) = calls
    assert kwargs["processor_id"] == ProcessorID.SNAP
    assert kwargs["thematic_ids"] == ["t1"]


def test_align_command_unknown_processor_fails_cleanly(
    runner, thematic_path, reference_path, tmp_path
):
    result = runner.invoke(
        app,
        [
            "align",
            "--crs",
            "EPSG:31370",
            "--thematic",
            thematic_path,
            "--reference",
            f"geojson:{reference_path}",
            "--relevant-distances",
            "1",
            "--processor",
            "bogus",
            "--output",
            str(tmp_path / "out"),
        ],
    )
    assert result.exit_code != 0
    assert "not one of" in result.output


def test_predict_command_writes_geojson_and_prints_summary(
    runner, thematic_path, reference_path, tmp_path
):
    out_dir = tmp_path / "out"
    result = runner.invoke(
        app,
        [
            "predict",
            "--crs",
            "EPSG:31370",
            "--thematic",
            thematic_path,
            "--reference",
            f"geojson:{reference_path}",
            "--relevant-distances",
            "0.1,0.5,1",
            "--output",
            str(out_dir),
        ],
    )
    assert result.exit_code == 0, result.stdout
    assert (out_dir / "predict_result.geojson").exists()
    assert _summary(result.stdout)["thematic_feature_count"] == 1


def test_predict_command_default_distances(
    runner, thematic_path, reference_path, tmp_path
):
    # No --relevant-distances: Aligner.predict falls back to its own range.
    out_dir = tmp_path / "out"
    result = runner.invoke(
        app,
        [
            "predict",
            "--crs",
            "EPSG:31370",
            "--thematic",
            thematic_path,
            "--reference",
            f"geojson:{reference_path}",
            "--output",
            str(out_dir),
        ],
    )
    assert result.exit_code == 0, result.stdout
    assert (out_dir / "predict_result.geojson").exists()


@pytest.mark.network
def test_actualize_grb_command_writes_geojson(runner, tmp_path, callback_grb_response):
    path = write_base_result(tmp_path)

    out_dir = tmp_path / "out"
    result = runner.invoke(
        app,
        [
            "actualize-grb",
            "--thematic",
            path,
            "--id-property",
            ID_PROPERTY,
            "--metadata-field",
            METADATA_FIELD,
            "--crs",
            "EPSG:31370",
            "--output",
            str(out_dir),
        ],
    )
    assert result.exit_code == 0, result.stdout
    assert (out_dir / "actualize-grb_result.geojson").exists()
    summary = _summary(result.stdout)
    assert summary["feature_count"] == 1
    assert summary["input_count"] == 1


def _base_args(thematic_path, reference_path, out_dir):
    return [
        "--thematic",
        thematic_path,
        "--reference",
        f"geojson:{reference_path}",
        "--output",
        str(out_dir),
    ]


def test_align_command_requires_crs(runner, thematic_path, reference_path, tmp_path):
    result = runner.invoke(
        app,
        ["align", "--relevant-distances", "1"]
        + _base_args(thematic_path, reference_path, tmp_path / "out"),
    )
    assert result.exit_code == 2
    assert "--crs" in result.output


def test_align_command_missing_thematic_file_fails_cleanly(
    runner, reference_path, tmp_path
):
    result = runner.invoke(
        app,
        ["align", "--relevant-distances", "1", "--crs", "EPSG:31370"]
        + _base_args(str(tmp_path / "nope.geojson"), reference_path, tmp_path),
    )
    assert result.exit_code == 1
    assert "Error:" in result.output
    assert result.exception is None or isinstance(result.exception, SystemExit)


def test_predict_command_exports_predictions_by_default(
    runner, thematic_path, reference_path, tmp_path
):
    out = tmp_path / "out"
    args = ["predict", "--crs", "EPSG:31370"] + _base_args(
        thematic_path, reference_path, out
    )
    default = runner.invoke(app, args)
    assert default.exit_code == 0, default.output
    n_predictions = len(
        json.loads((out / "predict_result.geojson").read_text())["features"]
    )
    full = runner.invoke(app, args + ["--result-type", "processresults"])
    assert full.exit_code == 0, full.output
    n_all = len(json.loads((out / "predict_result.geojson").read_text())["features"])
    assert 0 < n_predictions < n_all


def test_align_command_config_yaml_and_typo(
    runner, thematic_path, reference_path, tmp_path
):
    good = tmp_path / "good.yaml"
    good.write_text("aligner:\n  line_stability_tolerance: 1.0\n", encoding="utf-8")
    args = ["align", "--relevant-distances", "1", "--crs", "EPSG:31370"] + _base_args(
        thematic_path, reference_path, tmp_path / "out"
    )
    assert runner.invoke(app, args + ["--config", str(good)]).exit_code == 0

    typo = tmp_path / "typo.yaml"
    typo.write_text("aligner:\n  line_stabilty_tolerance: 1.0\n", encoding="utf-8")
    result = runner.invoke(app, args + ["--config", str(typo)])
    assert result.exit_code == 1
    assert "line_stabilty_tolerance" in result.output


def test_align_command_attributes_and_metadata_flags(
    runner, thematic_path, reference_path, tmp_path
):
    # Catches: --metadata / --no-attributes having no effect on the output.
    def first_properties(out, *flags):
        args = [
            "align",
            "--relevant-distances",
            "1",
            "--crs",
            "EPSG:31370",
        ] + _base_args(thematic_path, reference_path, out)
        result = runner.invoke(app, args + list(flags))
        assert result.exit_code == 0, result.output
        return json.loads((out / "align_result.geojson").read_text())["features"][0][
            "properties"
        ]

    default = first_properties(tmp_path / "default")
    assert default["id"] == "t1"
    assert "brdr_metadata" not in default

    with_metadata = first_properties(tmp_path / "metadata", "--metadata")
    assert "brdr_metadata" in with_metadata

    without_attributes = first_properties(tmp_path / "plain", "--no-attributes")
    assert "id" not in without_attributes


def test_align_command_gpkg_output(runner, thematic_path, reference_path, tmp_path):
    out = tmp_path / "out"
    result = runner.invoke(
        app,
        ["align", "--relevant-distances", "1", "--crs", "EPSG:31370"]
        + _base_args(thematic_path, reference_path, out)
        + ["--format", "gpkg"],
    )
    assert result.exit_code == 0, result.output
    assert (out / "align.gpkg").exists()


def test_config_show_prints_enum_names(runner):
    result = runner.invoke(app, ["config", "show"])
    assert "OpenDomainStrategy." not in result.stdout
    assert f"'{ProcessorConfig().od_strategy.name}'" in result.stdout


def test_actualize_grb_passes_processor_and_config(runner, tmp_path, monkeypatch):
    import brdr.cli.app as cli_app
    from brdr.enums import OpenDomainStrategy, ProcessorID

    captured = {}

    def fake_run(thematic, **kwargs):
        captured.update(kwargs)
        return {"result": {"type": "FeatureCollection", "features": []}}

    monkeypatch.setattr(cli_app, "run_grb_actualisation", fake_run)
    monkeypatch.setattr(cli_app, "_write", lambda *args, **kwargs: None)
    config = tmp_path / "config.yaml"
    config.write_text("processor:\n  od_strategy: AS_IS\n", encoding="utf-8")
    result = runner.invoke(
        app,
        [
            "actualize-grb",
            "--thematic",
            "x.geojson",
            "--processor",
            "snap",
            "--config",
            str(config),
        ],
    )
    assert result.exit_code == 0, result.output
    assert captured["processor_id"] == ProcessorID.SNAP
    assert captured["processor_config"].od_strategy == OpenDomainStrategy.AS_IS


def test_sources_command_flags_be_cadastral_availability(runner):
    result = runner.invoke(app, ["sources"])
    assert result.exit_code == 0
    assert "warning:" in result.stdout
    assert "#372" in result.stdout


def test_align_be_cadastral_unavailable_names_the_endpoint(runner, thematic_path):
    import responses
    import requests

    from brdr.be.constants import BE_CADASTRAL_BASE_URL

    with responses.RequestsMock(assert_all_requests_are_fired=False) as rsps:
        rsps.add(
            responses.GET,
            re.compile(re.escape(BE_CADASTRAL_BASE_URL) + r".*"),
            body=requests.exceptions.ConnectionError("Failed to establish"),
        )
        result = runner.invoke(
            app,
            [
                "align",
                "--thematic",
                thematic_path,
                "--reference",
                "be-cadastral",
                "--crs",
                "EPSG:31370",
                "--relevant-distances",
                "1",
            ],
        )
    assert result.exit_code == 1
    assert "data source endpoint" in result.stderr
    assert BE_CADASTRAL_BASE_URL in result.stderr
    assert "Traceback" not in result.output
