"""
Typer app for the `brdr` console script.

Every command here is a thin wrapper around `brdr.ops` (which itself is a
thin wrapper around the `Aligner` Python API) plus `brdr.config_schema` for
reading/writing YAML config files. No alignment logic lives in this module.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import NoReturn
from typing import Optional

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
from brdr.constants import METADATA_FIELD_NAME
from brdr.enums import AlignerResultType
from brdr.enums import FullReferenceStrategy
from brdr.enums import PredictionStrategy
from brdr.ops import UnknownReferenceSourceError
from brdr.ops import UnknownThematicSourceError
from brdr.ops import list_reference_sources
from brdr.ops import run_alignment
from brdr.ops import run_evaluation
from brdr.ops import run_grb_actualisation
from brdr.ops import run_prediction
from brdr.ops import ProcessorChoice
from brdr.ops import resolve_processor_id
from brdr.ops import summarize_grb_actualisation

app = typer.Typer(
    no_args_is_help=True,
    help="Align and evaluate geometries against reference borders with brdr.",
)
config_app = typer.Typer(
    no_args_is_help=True, help="Inspect or scaffold brdr configuration files."
)
app.add_typer(config_app, name="config")

_PROCESSOR_HELP = (
    "Processor class to use for the geometric alignment: "
    + ", ".join(p.value for p in ProcessorChoice)
    + "."
)
_THEMATIC_IDS_HELP = (
    "Comma-separated thematic ids to process, e.g. 't1,t2'. "
    "If omitted, every loaded thematic feature is processed."
)
_REFERENCE_HELP = (
    "Reference source, e.g. 'geojson:ref.geojson' or 'grb:ADP'. "
    "Run `brdr sources` for all supported prefixes."
)


def _fail(message: str) -> NoReturn:
    typer.secho(f"Error: {message}", fg=typer.colors.RED, err=True)
    raise typer.Exit(code=1)


def _write_outputs(
    run,
    *,
    output: Path,
    fmt: OutputFormat,
    result_type: AlignerResultType,
    prefix: str,
) -> None:
    feature_collections = run.to_geojson(result_type=result_type)
    if fmt is OutputFormat.geojson:
        written = write_geojson_outputs(str(output), prefix, feature_collections)
    else:
        written = [write_gpkg_output(str(output), prefix, feature_collections)]
    for path in written:
        typer.echo(f"Wrote {path}")
    typer.echo(json.dumps(run.summarize(result_type=result_type), indent=2))


@app.command()
def align(
    thematic: str = typer.Option(
        ...,
        "--thematic",
        help="Thematic source: a GeoJSON file path or http(s) URL.",
    ),
    reference: str = typer.Option(..., "--reference", help=_REFERENCE_HELP),
    relevant_distances: str = typer.Option(
        ...,
        "--relevant-distances",
        help="Comma-separated distances in meters, e.g. '1,2,5'.",
    ),
    thematic_ids: Optional[str] = typer.Option(
        None, "--thematic-ids", help=_THEMATIC_IDS_HELP
    ),
    id_property: str = typer.Option(
        "id", help="Thematic GeoJSON property used as the feature id."
    ),
    reference_id_property: str = typer.Option(
        "id",
        help="Reference GeoJSON property used as the feature id (ignored by "
        "loaders with their own id, e.g. GRB).",
    ),
    crs: str = typer.Option(
        ...,
        "--crs",
        help="Required. CRS of the input data, e.g. EPSG:3812 (Lambert 2008) or EPSG:31370 (Lambert72). No reprojection is done.",
    ),
    processor: ProcessorChoice = typer.Option(
        ProcessorChoice.aligner, "--processor", help=_PROCESSOR_HELP
    ),
    config: Optional[Path] = typer.Option(
        None,
        "--config",
        help="YAML file with 'processor'/'aligner' sections, see `brdr config init`.",
        exists=True,
        dir_okay=False,
    ),
    partition: int = typer.Option(
        1000,
        help="Partition size for paginated reference loaders that support it (e.g. GRB).",
    ),
    output: Path = typer.Option(
        Path("output"), "--output", "-o", help="Output directory."
    ),
    format: OutputFormat = typer.Option(
        OutputFormat.geojson, "--format", help="Output format."
    ),
    result_type: AlignerResultType = typer.Option(
        AlignerResultType.PROCESSRESULTS, help="Which result set to export."
    ),
) -> None:
    """Align thematic geometries to a reference layer, across one or more distances."""

    try:
        distances = parse_relevant_distances(relevant_distances)
        processor_config = (
            processor_config_from_yaml_file(str(config)) if config else None
        )
        aligner_config = aligner_config_from_yaml_file(str(config)) if config else None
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
    except (UnknownThematicSourceError, UnknownReferenceSourceError, ValueError) as exc:
        _fail(str(exc))

    _write_outputs(
        run, output=output, fmt=format, result_type=result_type, prefix="align"
    )


@app.command()
def predict(
    thematic: str = typer.Option(
        ..., "--thematic", help="Thematic source: a GeoJSON file path or http(s) URL."
    ),
    reference: str = typer.Option(..., "--reference", help=_REFERENCE_HELP),
    relevant_distances: Optional[str] = typer.Option(
        None,
        "--relevant-distances",
        help="Comma-separated distances in meters, e.g. '0,0.1,...,3'. "
        "Defaults to Aligner.predict's own 0.0-3.0m/0.1m range if omitted.",
    ),
    thematic_ids: Optional[str] = typer.Option(
        None, "--thematic-ids", help=_THEMATIC_IDS_HELP
    ),
    id_property: str = typer.Option(
        "id", help="Thematic GeoJSON property used as the feature id."
    ),
    reference_id_property: str = typer.Option(
        "id",
        help="Reference GeoJSON property used as the feature id (ignored by "
        "loaders with their own id, e.g. GRB).",
    ),
    crs: str = typer.Option(
        ...,
        "--crs",
        help="Required. CRS of the input data, e.g. EPSG:3812 (Lambert 2008) or EPSG:31370 (Lambert72). No reprojection is done.",
    ),
    processor: ProcessorChoice = typer.Option(
        ProcessorChoice.aligner, "--processor", help=_PROCESSOR_HELP
    ),
    config: Optional[Path] = typer.Option(
        None,
        "--config",
        help="YAML file with 'processor'/'aligner' sections, see `brdr config init`.",
        exists=True,
        dir_okay=False,
    ),
    partition: int = typer.Option(
        1000,
        help="Partition size for paginated reference loaders that support it (e.g. GRB).",
    ),
    output: Path = typer.Option(
        Path("output"), "--output", "-o", help="Output directory."
    ),
    format: OutputFormat = typer.Option(
        OutputFormat.geojson, "--format", help="Output format."
    ),
) -> None:
    """Predict the most interesting relevant distance(s) for thematic geometries.

    Wraps `Aligner.predict` -- stability/prediction scoring across a distance
    series, rather than a plain `process()` pass. This is brdrQ's default
    (non-"Predictions checkbox") workflow.
    """

    try:
        distances = (
            parse_relevant_distances(relevant_distances) if relevant_distances else None
        )
        processor_config = (
            processor_config_from_yaml_file(str(config)) if config else None
        )
        aligner_config = aligner_config_from_yaml_file(str(config)) if config else None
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
    except (UnknownThematicSourceError, UnknownReferenceSourceError, ValueError) as exc:
        _fail(str(exc))

    _write_outputs(
        run,
        output=output,
        fmt=format,
        result_type=AlignerResultType.PROCESSRESULTS,
        prefix="predict",
    )


@app.command()
def evaluate(
    thematic: str = typer.Option(
        ..., "--thematic", help="Thematic source: a GeoJSON file path or http(s) URL."
    ),
    reference: str = typer.Option(..., "--reference", help=_REFERENCE_HELP),
    relevant_distances: Optional[str] = typer.Option(
        None,
        "--relevant-distances",
        help="Comma-separated distances in meters, e.g. '0,0.5,1,2'. "
        "Defaults to Aligner.evaluate's own 0.0-3.0m range if omitted.",
    ),
    thematic_ids: Optional[str] = typer.Option(
        None, "--thematic-ids", help=_THEMATIC_IDS_HELP
    ),
    id_property: str = typer.Option(
        "id", help="Thematic GeoJSON property used as the feature id."
    ),
    reference_id_property: str = typer.Option(
        "id",
        help="Reference GeoJSON property used as the feature id (ignored by "
        "loaders with their own id, e.g. GRB).",
    ),
    crs: str = typer.Option(
        ...,
        "--crs",
        help="Required. CRS of the input data, e.g. EPSG:3812 (Lambert 2008) or EPSG:31370 (Lambert72). No reprojection is done.",
    ),
    full_reference_strategy: FullReferenceStrategy = typer.Option(
        FullReferenceStrategy.NO_FULL_REFERENCE,
        help="How strongly full-reference matches are preferred.",
    ),
    prediction_strategy: PredictionStrategy = typer.Option(
        PredictionStrategy.ALL,
        "--prediction-strategy",
        help="ALL keeps every candidate, BEST keeps only the top-scoring one, "
        "ORIGINAL keeps the original geometry when multiple candidates are found.",
    ),
    processor: ProcessorChoice = typer.Option(
        ProcessorChoice.aligner, "--processor", help=_PROCESSOR_HELP
    ),
    config: Optional[Path] = typer.Option(
        None,
        "--config",
        help="YAML file with 'processor'/'aligner' sections, see `brdr config init`.",
        exists=True,
        dir_okay=False,
    ),
    partition: int = typer.Option(
        1000,
        help="Partition size for paginated reference loaders that support it (e.g. GRB).",
    ),
    output: Path = typer.Option(
        Path("output"), "--output", "-o", help="Output directory."
    ),
    format: OutputFormat = typer.Option(
        OutputFormat.geojson, "--format", help="Output format."
    ),
) -> None:
    """Evaluate predictions for thematic geometries against a reference layer."""

    from brdr.ops import prediction_strategy_to_params

    try:
        distances = (
            parse_relevant_distances(relevant_distances) if relevant_distances else None
        )
        processor_config = (
            processor_config_from_yaml_file(str(config)) if config else None
        )
        aligner_config = aligner_config_from_yaml_file(str(config)) if config else None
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
    except (UnknownThematicSourceError, UnknownReferenceSourceError, ValueError) as exc:
        _fail(str(exc))

    _write_outputs(
        run,
        output=output,
        fmt=format,
        result_type=AlignerResultType.EVALUATED_PREDICTIONS,
        prefix="evaluate",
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
        "ADP", "--grb-type", help="GRB collection to align against, e.g. ADP, GBG."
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
        2.0,
        "--max-distance",
        help="Maximum distance (m) to search for a new alignment, checked in 0.1m steps.",
    ),
    prediction_strategy: PredictionStrategy = typer.Option(
        PredictionStrategy.ALL,
        "--prediction-strategy",
        help="ALL keeps every candidate, BEST keeps only the top-scoring one, "
        "ORIGINAL keeps the original geometry when multiple candidates are found.",
    ),
    full_reference_strategy: FullReferenceStrategy = typer.Option(
        FullReferenceStrategy.NO_FULL_REFERENCE,
        help="How strongly full-reference matches are preferred.",
    ),
    crs: str = typer.Option(
        GRB_DEFAULT_CRS,
        "--crs",
        help="CRS of the input data (default EPSG:3812, Lambert 2008; use EPSG:31370 for Lambert72). No reprojection is done.",
    ),
    attributes: bool = typer.Option(
        True, help="Whether to include the original thematic attributes in the result."
    ),
    max_workers: Optional[int] = typer.Option(
        None, help="Number of parallel threads to use for processing."
    ),
    output: Path = typer.Option(
        Path("output"), "--output", "-o", help="Output directory."
    ),
    format: OutputFormat = typer.Option(
        OutputFormat.geojson, "--format", help="Output format."
    ),
) -> None:
    """Re-evaluate a thematic GeoJSON against the most recent Flemish GRB.

    Wraps `brdr.be.grb.grb.update_featurecollection_to_actual_grb` -- the
    function behind brdrQ's "auto-update borders" algorithm. Needs network
    access to the GRB service.
    """

    try:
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
        )
    except (UnknownThematicSourceError, UnknownReferenceSourceError, ValueError) as exc:
        _fail(str(exc))

    if format is OutputFormat.geojson:
        written = write_geojson_outputs(
            str(output), "actualize-grb", featurecollections
        )
    else:
        written = [write_gpkg_output(str(output), "actualize-grb", featurecollections)]
    for path in written:
        typer.echo(f"Wrote {path}")
    typer.echo(json.dumps(summarize_grb_actualisation(featurecollections), indent=2))


@app.command()
def sources() -> None:
    """List the reference-source specs supported by --reference."""

    for src in list_reference_sources():
        network_note = " (needs network access)" if src.requires_network else ""
        typer.echo(f"{src.prefix:<12} {src.description}{network_note}")
        typer.echo(f"{'':<12} example: {src.example}")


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
            typer.echo(f"  {info.name} ({info.type}) = {info.default!r}")
            if info.description:
                typer.echo(f"      {info.description}")


def main() -> None:
    app()


if __name__ == "__main__":
    sys.exit(main() or 0)
