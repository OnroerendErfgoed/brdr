"""
Typer app for the `brdr` console script.

Every command here is a thin wrapper around `brdr.ops` (which itself is a
thin wrapper around the `Aligner` Python API) plus `brdr.config_schema` for
reading/writing YAML config files. No alignment logic lives in this module.
"""

from __future__ import annotations

import contextlib
import dataclasses
import sys
from enum import Enum
from pathlib import Path
from typing import Iterator
from typing import NoReturn
from typing import Optional
from typing import Tuple

import requests
import typer

from brdr.be.grb.constants import GRB_DEFAULT_CRS
from brdr.cli.io import OutputFormat
from brdr.cli.io import parse_id_list
from brdr.cli.io import parse_relevant_distances
from brdr.cli.io import write_geojson_outputs
from brdr.cli.io import write_gpkg_output
from brdr.config_schema import aligner_config_from_yaml_file
from brdr.config_schema import describe_aligner_config
from brdr.config_schema import describe_processor_config
from brdr.config_schema import generate_example_config_yaml
from brdr.config_schema import processor_config_from_yaml_file
from brdr.configs import AlignerConfig
from brdr.configs import ProcessorConfig
from brdr.constants import METADATA_FIELD_NAME
from brdr.enums import AlignerResultType
from brdr.enums import FullReferenceStrategy
from brdr.enums import PredictionStrategy
from brdr.logger import configure_console_logging
from brdr.ops import DEFAULT_GRB_TYPE
from brdr.ops import DEFAULT_MAX_DISTANCE_FOR_ACTUALISATION
from brdr.ops import DEFAULT_PARTITION
from brdr.ops import ProcessorChoice
from brdr.ops import list_reference_sources
from brdr.ops import prediction_strategy_to_params
from brdr.ops import resolve_processor_id
from brdr.ops import run_alignment
from brdr.ops import run_evaluation
from brdr.ops import run_grb_actualisation
from brdr.ops import run_prediction
from brdr.ops import summarize_grb_actualisation
from brdr.utils.serialization import dumps_json

app = typer.Typer(
    no_args_is_help=True,
    help="Align, predict and evaluate geometries against reference borders with brdr.",
)
config_app = typer.Typer(
    no_args_is_help=True, help="Inspect or scaffold brdr configuration files."
)
app.add_typer(config_app, name="config")


class PredictResultType(str, Enum):
    """What `brdr predict` exports."""

    predictions = AlignerResultType.PREDICTIONS.value
    processresults = AlignerResultType.PROCESSRESULTS.value


# Help texts shared by several commands, so the commands stay in line.
_THEMATIC_HELP = "Thematic source: a GeoJSON file path or http(s) URL."
_REFERENCE_HELP = (
    "Reference source, e.g. 'geojson:ref.geojson' or 'grb:ADP'. "
    "Run `brdr sources` for all supported prefixes."
)
_THEMATIC_IDS_HELP = (
    "Comma-separated thematic ids to process, e.g. 't1,t2'. "
    "If omitted, every loaded thematic feature is processed."
)
_ID_PROPERTY_HELP = "Thematic GeoJSON property used as the feature id."
_REFERENCE_ID_PROPERTY_HELP = (
    "Reference GeoJSON property used as the feature id (ignored by loaders "
    "with their own id, e.g. GRB)."
)
_CRS_HELP = (
    "Required. CRS of the input data, e.g. EPSG:3812 (Lambert 2008) or "
    "EPSG:31370 (Lambert72). No reprojection is done."
)
_PROCESSOR_HELP = (
    "Processor class to use for the geometric alignment: "
    + ", ".join(p.value for p in ProcessorChoice)
    + "."
)
_CONFIG_HELP = "YAML file with 'processor'/'aligner' sections, see `brdr config init`."
_PARTITION_HELP = (
    "Grid cell size (m) used to split the area into separate requests to "
    "web-service reference sources (e.g. GRB); < 1 disables the splitting."
)
_DEFAULT_RANGE_HELP = (
    "Comma-separated distances in meters, e.g. '0,0.5,1,2'. "
    "Defaults to 0.0-3.0m in 0.1m steps if omitted."
)
_PREDICTION_STRATEGY_HELP = (
    "all keeps every candidate, best keeps only the top-scoring one, "
    "original keeps the original geometry when multiple candidates are found."
)
_FULL_REFERENCE_HELP = "How strongly full-reference matches are preferred."
_ATTRIBUTES_HELP = "Include the original thematic attributes in the output."
_METADATA_HELP = (
    "Add the alignment metadata (brdr_metadata) to the output "
    "(sets log_metadata in the aligner config)."
)
_OUTPUT_HELP = "Output directory."
_FORMAT_HELP = (
    "Output format: geojson (one file per result geometry) or gpkg (one file, "
    "one layer per result geometry)."
)


def _fail(message: str) -> NoReturn:
    typer.secho(f"Error: {message}", fg=typer.colors.RED, err=True)
    raise typer.Exit(code=1)


@contextlib.contextmanager
def _user_errors() -> Iterator[None]:
    """Turns the errors a user can cause (bad input, a missing file, a failing
    web service) into a short error message instead of a traceback."""

    try:
        yield
    except (ValueError, OSError, requests.RequestException) as exc:
        _fail(str(exc) or type(exc).__name__)


def _load_configs(
    config: Optional[Path], metadata: bool
) -> Tuple[Optional[ProcessorConfig], Optional[AlignerConfig]]:
    processor_config = processor_config_from_yaml_file(str(config)) if config else None
    aligner_config = aligner_config_from_yaml_file(str(config)) if config else None
    if metadata:
        aligner_config = dataclasses.replace(
            aligner_config or AlignerConfig(), log_metadata=True
        )
    return processor_config, aligner_config


def _write(prefix: str, output: Path, fmt: OutputFormat, feature_collections) -> None:
    if fmt is OutputFormat.geojson:
        written = write_geojson_outputs(str(output), prefix, feature_collections)
    else:
        written = [write_gpkg_output(str(output), prefix, feature_collections)]
    for path in written:
        typer.echo(f"Wrote {path}")


def _write_run(
    run,
    *,
    prefix: str,
    output: Path,
    fmt: OutputFormat,
    result_type: AlignerResultType,
    attributes: bool,
    metadata: bool,
) -> None:
    with _user_errors():
        feature_collections = run.to_geojson(
            result_type=result_type,
            add_metadata=metadata,
            add_original_attributes=attributes,
        )
        _write(prefix, output, fmt, feature_collections)
    typer.echo(dumps_json(run.summarize(result_type=result_type), indent=2))


@app.command()
def align(
    thematic: str = typer.Option(..., "--thematic", help=_THEMATIC_HELP),
    reference: str = typer.Option(..., "--reference", help=_REFERENCE_HELP),
    relevant_distances: str = typer.Option(
        ...,
        "--relevant-distances",
        help="Comma-separated distances in meters, e.g. '1,2,5'.",
    ),
    thematic_ids: Optional[str] = typer.Option(
        None, "--thematic-ids", help=_THEMATIC_IDS_HELP
    ),
    id_property: str = typer.Option("id", help=_ID_PROPERTY_HELP),
    reference_id_property: str = typer.Option("id", help=_REFERENCE_ID_PROPERTY_HELP),
    crs: str = typer.Option(..., "--crs", help=_CRS_HELP),
    processor: ProcessorChoice = typer.Option(
        ProcessorChoice.aligner, "--processor", help=_PROCESSOR_HELP
    ),
    config: Optional[Path] = typer.Option(
        None, "--config", help=_CONFIG_HELP, exists=True, dir_okay=False
    ),
    partition: int = typer.Option(DEFAULT_PARTITION, help=_PARTITION_HELP),
    attributes: bool = typer.Option(True, help=_ATTRIBUTES_HELP),
    metadata: bool = typer.Option(False, help=_METADATA_HELP),
    output: Path = typer.Option(Path("output"), "--output", "-o", help=_OUTPUT_HELP),
    format: OutputFormat = typer.Option(
        OutputFormat.geojson, "--format", help=_FORMAT_HELP
    ),
) -> None:
    """Align thematic geometries to a reference layer at one or more relevant
    distances (`Aligner.process`). Exports the result of every distance."""

    with _user_errors():
        distances = parse_relevant_distances(relevant_distances)
        processor_config, aligner_config = _load_configs(config, metadata)
        run = run_alignment(
            thematic,
            reference,
            distances,
            id_property=id_property,
            reference_id_property=reference_id_property,
            crs=crs,
            thematic_ids=parse_id_list(thematic_ids),
            processor_id=resolve_processor_id(processor),
            processor_config=processor_config,
            aligner_config=aligner_config,
            reference_kwargs={"partition": partition},
        )

    _write_run(
        run,
        prefix="align",
        output=output,
        fmt=format,
        result_type=AlignerResultType.PROCESSRESULTS,
        attributes=attributes,
        metadata=metadata,
    )


@app.command()
def predict(
    thematic: str = typer.Option(..., "--thematic", help=_THEMATIC_HELP),
    reference: str = typer.Option(..., "--reference", help=_REFERENCE_HELP),
    relevant_distances: Optional[str] = typer.Option(
        None, "--relevant-distances", help=_DEFAULT_RANGE_HELP
    ),
    thematic_ids: Optional[str] = typer.Option(
        None, "--thematic-ids", help=_THEMATIC_IDS_HELP
    ),
    id_property: str = typer.Option("id", help=_ID_PROPERTY_HELP),
    reference_id_property: str = typer.Option("id", help=_REFERENCE_ID_PROPERTY_HELP),
    crs: str = typer.Option(..., "--crs", help=_CRS_HELP),
    processor: ProcessorChoice = typer.Option(
        ProcessorChoice.aligner, "--processor", help=_PROCESSOR_HELP
    ),
    config: Optional[Path] = typer.Option(
        None, "--config", help=_CONFIG_HELP, exists=True, dir_okay=False
    ),
    partition: int = typer.Option(DEFAULT_PARTITION, help=_PARTITION_HELP),
    result_type: PredictResultType = typer.Option(
        PredictResultType.predictions,
        "--result-type",
        help="predictions: only the stable candidates (with brdr_prediction_score "
        "and brdr_stability); processresults: the result of every distance.",
    ),
    attributes: bool = typer.Option(True, help=_ATTRIBUTES_HELP),
    metadata: bool = typer.Option(False, help=_METADATA_HELP),
    output: Path = typer.Option(Path("output"), "--output", "-o", help=_OUTPUT_HELP),
    format: OutputFormat = typer.Option(
        OutputFormat.geojson, "--format", help=_FORMAT_HELP
    ),
) -> None:
    """Predict the interesting relevant distances for thematic geometries
    (`Aligner.predict`): aligns over a range of distances and keeps the
    results that stay stable, with a prediction score."""

    with _user_errors():
        distances = (
            parse_relevant_distances(relevant_distances) if relevant_distances else None
        )
        processor_config, aligner_config = _load_configs(config, metadata)
        run = run_prediction(
            thematic,
            reference,
            distances,
            id_property=id_property,
            reference_id_property=reference_id_property,
            crs=crs,
            thematic_ids=parse_id_list(thematic_ids),
            processor_id=resolve_processor_id(processor),
            processor_config=processor_config,
            aligner_config=aligner_config,
            reference_kwargs={"partition": partition},
        )

    _write_run(
        run,
        prefix="predict",
        output=output,
        fmt=format,
        result_type=AlignerResultType(result_type.value),
        attributes=attributes,
        metadata=metadata,
    )


@app.command()
def evaluate(
    thematic: str = typer.Option(..., "--thematic", help=_THEMATIC_HELP),
    reference: str = typer.Option(..., "--reference", help=_REFERENCE_HELP),
    relevant_distances: Optional[str] = typer.Option(
        None, "--relevant-distances", help=_DEFAULT_RANGE_HELP
    ),
    thematic_ids: Optional[str] = typer.Option(
        None, "--thematic-ids", help=_THEMATIC_IDS_HELP
    ),
    id_property: str = typer.Option("id", help=_ID_PROPERTY_HELP),
    reference_id_property: str = typer.Option("id", help=_REFERENCE_ID_PROPERTY_HELP),
    crs: str = typer.Option(..., "--crs", help=_CRS_HELP),
    full_reference_strategy: FullReferenceStrategy = typer.Option(
        FullReferenceStrategy.NO_FULL_REFERENCE, help=_FULL_REFERENCE_HELP
    ),
    prediction_strategy: PredictionStrategy = typer.Option(
        PredictionStrategy.ALL,
        "--prediction-strategy",
        help=_PREDICTION_STRATEGY_HELP,
    ),
    processor: ProcessorChoice = typer.Option(
        ProcessorChoice.aligner, "--processor", help=_PROCESSOR_HELP
    ),
    config: Optional[Path] = typer.Option(
        None, "--config", help=_CONFIG_HELP, exists=True, dir_okay=False
    ),
    partition: int = typer.Option(DEFAULT_PARTITION, help=_PARTITION_HELP),
    attributes: bool = typer.Option(True, help=_ATTRIBUTES_HELP),
    metadata: bool = typer.Option(False, help=_METADATA_HELP),
    output: Path = typer.Option(Path("output"), "--output", "-o", help=_OUTPUT_HELP),
    format: OutputFormat = typer.Option(
        OutputFormat.geojson, "--format", help=_FORMAT_HELP
    ),
) -> None:
    """Evaluate the predictions for thematic geometries (`Aligner.evaluate`):
    every candidate gets an evaluation label (brdr_evaluation) and score."""

    with _user_errors():
        distances = (
            parse_relevant_distances(relevant_distances) if relevant_distances else None
        )
        processor_config, aligner_config = _load_configs(config, metadata)
        max_predictions, multi_to_best_prediction = prediction_strategy_to_params(
            prediction_strategy
        )
        run = run_evaluation(
            thematic,
            reference,
            distances,
            id_property=id_property,
            reference_id_property=reference_id_property,
            crs=crs,
            thematic_ids=parse_id_list(thematic_ids),
            full_reference_strategy=full_reference_strategy,
            max_predictions=max_predictions,
            multi_to_best_prediction=multi_to_best_prediction,
            processor_id=resolve_processor_id(processor),
            processor_config=processor_config,
            aligner_config=aligner_config,
            reference_kwargs={"partition": partition},
        )

    _write_run(
        run,
        prefix="evaluate",
        output=output,
        fmt=format,
        result_type=AlignerResultType.EVALUATED_PREDICTIONS,
        attributes=attributes,
        metadata=metadata,
    )


@app.command("actualize-grb")
def actualize_grb(
    thematic: str = typer.Option(
        ...,
        "--thematic",
        help="Thematic source: a GeoJSON file/URL holding a previous brdr result "
        "(with its alignment observation attribute, see --metadata-field).",
    ),
    grb_type: str = typer.Option(
        DEFAULT_GRB_TYPE,
        "--grb-type",
        help="GRB collection to align against, e.g. ADP, GBG.",
    ),
    id_property: str = typer.Option(
        "id",
        help="Thematic GeoJSON property used as the feature id "
        "(also used as id_theme_fieldname unless --id-theme-fieldname is given).",
    ),
    id_theme_fieldname: Optional[str] = typer.Option(
        None, help="Overrides --id-property for the thematic id field name."
    ),
    metadata_field: str = typer.Option(
        METADATA_FIELD_NAME,
        "--metadata-field",
        help="Attribute field holding the existing alignment observation (JSON).",
    ),
    max_distance: float = typer.Option(
        DEFAULT_MAX_DISTANCE_FOR_ACTUALISATION,
        "--max-distance",
        help="Maximum distance (m) to search for a new alignment, checked in 0.1m steps.",
    ),
    prediction_strategy: PredictionStrategy = typer.Option(
        PredictionStrategy.ALL,
        "--prediction-strategy",
        help=_PREDICTION_STRATEGY_HELP,
    ),
    full_reference_strategy: FullReferenceStrategy = typer.Option(
        FullReferenceStrategy.NO_FULL_REFERENCE, help=_FULL_REFERENCE_HELP
    ),
    crs: str = typer.Option(
        GRB_DEFAULT_CRS,
        "--crs",
        help="CRS of the input data: EPSG:3812 (Lambert 2008, default) or "
        "EPSG:31370 (Lambert72). No reprojection is done.",
    ),
    attributes: bool = typer.Option(True, help=_ATTRIBUTES_HELP),
    max_workers: Optional[int] = typer.Option(
        None, help="Number of parallel threads to use for processing."
    ),
    processor: ProcessorChoice = typer.Option(
        ProcessorChoice.aligner, "--processor", help=_PROCESSOR_HELP
    ),
    config: Optional[Path] = typer.Option(
        None, "--config", help=_CONFIG_HELP, exists=True, dir_okay=False
    ),
    output: Path = typer.Option(Path("output"), "--output", "-o", help=_OUTPUT_HELP),
    format: OutputFormat = typer.Option(
        OutputFormat.geojson, "--format", help=_FORMAT_HELP
    ),
) -> None:
    """Re-evaluate a previous brdr result against the current Flemish GRB:
    detects the features affected by GRB changes since the last alignment and
    proposes new, evaluated alignments for them. Needs network access."""

    with _user_errors():
        processor_config, _ = _load_configs(config, metadata=False)
        featurecollections = run_grb_actualisation(
            thematic,
            id_property=id_property,
            id_theme_fieldname=id_theme_fieldname,
            base_metadata_field=metadata_field,
            grb_type_name=grb_type,
            max_distance_for_actualisation=max_distance,
            prediction_strategy=prediction_strategy,
            full_reference_strategy=full_reference_strategy,
            crs=crs,
            attributes=attributes,
            max_workers=max_workers,
            processor_id=resolve_processor_id(processor),
            processor_config=processor_config,
        )
        _write("actualize-grb", output, format, featurecollections)
    typer.echo(dumps_json(summarize_grb_actualisation(featurecollections), indent=2))


@app.command()
def sources() -> None:
    """List the reference-source specs supported by --reference."""

    for src in list_reference_sources():
        network_note = " (needs network access)" if src.requires_network else ""
        typer.echo(f"{src.prefix:<12} {src.description}{network_note}")
        typer.echo(f"{'':<12} example: {src.example}")
        if src.availability_warning:
            typer.echo(f"{'':<12} warning: {src.availability_warning}")


@config_app.command("init")
def config_init(
    path: Path = typer.Argument(
        Path("brdr-config.yaml"), help="Where to write the example config file."
    ),
    force: bool = typer.Option(
        False, "--force", help="Overwrite the file if it already exists."
    ),
) -> None:
    """Write a fully-commented example YAML config (every processor/aligner field)."""

    if path.exists() and not force:
        _fail(f"{path} already exists. Pass --force to overwrite.")
    path.write_text(generate_example_config_yaml(), encoding="utf-8")
    typer.echo(f"Wrote {path}")


@config_app.command("show")
def config_show() -> None:
    """Print every ProcessorConfig/AlignerConfig field, its default and description."""

    for section_name, describe in (
        ("processor", describe_processor_config),
        ("aligner", describe_aligner_config),
    ):
        typer.secho(f"[{section_name}]", bold=True)
        for info in describe():
            default = (
                info.default.name if isinstance(info.default, Enum) else info.default
            )
            typer.echo(f"  {info.name} ({info.type}) = {default!r}")
            if info.description:
                typer.echo(f"      {info.description}")


def main() -> None:
    # Log to stderr: stdout carries command output (e.g. GeoJSON).
    configure_console_logging()
    app()


if __name__ == "__main__":
    sys.exit(main() or 0)
