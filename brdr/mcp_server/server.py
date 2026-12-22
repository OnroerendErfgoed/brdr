"""
MCP (Model Context Protocol) server exposing `brdr`'s alignment operations as
tools for an LLM client (Claude Desktop/Code, or any other MCP client).

Every tool here is a thin wrapper around `brdr.ops`/`brdr.config_schema` --
the exact same operations layer the `brdr` CLI (`brdr/cli/`) is built on, so
behavior is guaranteed to match between the two. No alignment logic lives in
this module.

Design notes
------------
- Thematic/reference data can be given either as an inline GeoJSON
  ``FeatureCollection`` object (the common case: the caller already has the
  geometry in hand) or as one of the string specs `brdr.ops` understands
  (a file path/URL, or a prefixed form like ``grb:ADP``) -- see the
  `list_reference_sources` tool.
- GeoJSON results are capped at `max_features` features per collection by
  default (tunable per call) and only a curated subset of result keys is
  returned unless `include` is given, since MCP messages aren't meant to
  carry huge payloads.
- Every tool is wrapped with `_tool_error` (see below): the `mcp` SDK
  deliberately discards the message of any exception that isn't a `ToolError`
  (treating it as an unexpected crash whose details should stay server-side),
  so `brdr.ops`'s own clear, user-facing messages (bad reference spec, bad
  CRS, a GRB/network failure, ...) would otherwise be replaced by a generic
  "Error executing tool X" with no explanation of what went wrong or how to
  fix it. `_tool_error` re-raises as `ToolError(str(exc))` so that message
  reaches the client.
- No destructive or remote-write operations are exposed -- every tool here
  is read-reference-data-and-transform, which is inherently safe to expose
  to a model.
"""

from __future__ import annotations

import dataclasses
import functools
import sys
from enum import Enum
from typing import Annotated
from typing import Any
from typing import Dict
from typing import List
from typing import Literal
from typing import Optional
from typing import Tuple
from typing import Union

from pydantic import Field

from brdr.result import RESULT_GEOMETRY_NAMES
from brdr.be.grb.constants import GRB_DEFAULT_CRS
from brdr.config_schema import aligner_config_from_dict
from brdr.config_schema import describe_aligner_config
from brdr.config_schema import describe_processor_config
from brdr.config_schema import processor_config_from_dict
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
from brdr.ops import AlignmentRun
from brdr.ops import ProcessorChoice
from brdr.ops import prediction_strategy_to_params
from brdr.ops import resolve_processor_id
from brdr.ops import run_alignment
from brdr.ops import run_evaluation
from brdr.ops import run_grb_actualisation
from brdr.ops import run_prediction
from brdr.ops import summarize_grb_actualisation
from brdr.ops import list_reference_sources as _list_reference_sources

from mcp.server.mcpserver import MCPServer
from mcp.server.mcpserver.exceptions import ToolError

GeoSource = Union[str, Dict[str, Any]]
ResultGeometry = Literal[RESULT_GEOMETRY_NAMES]  # type: ignore[valid-type]


class PredictResultType(str, Enum):
    """What `predict_alignment` returns."""

    predictions = AlignerResultType.PREDICTIONS.value
    processresults = AlignerResultType.PROCESSRESULTS.value


def _tool_error(func):
    """
    Re-raises any exception a tool function raises as a `ToolError`, so its
    message reaches the client. Without this, the `mcp` SDK treats a plain
    exception as an unexpected crash and replaces its message with a generic
    "Error executing tool X" -- hiding exactly the kind of clear, actionable
    error `brdr.ops` raises (unknown reference spec, CRS mismatch, a failed
    GRB/network request, ...). Deliberately broad: every error surfaced here
    is a data/input problem the calling model can read and react to, not an
    internal detail worth hiding (this server has no multi-tenant/untrusted
    client model to protect).
    """

    @functools.wraps(func)
    def wrapper(*args, **kwargs):
        try:
            return func(*args, **kwargs)
        except ToolError:
            raise
        except Exception as exc:
            raise ToolError(str(exc)) from exc

    return wrapper


DEFAULT_INCLUDE = ["result", "result_diff_plus", "result_diff_min"]
DEFAULT_MAX_FEATURES = 200

mcp = MCPServer(
    name="brdr",
    instructions=(
        "Align, predict and evaluate thematic geometries against reference "
        "borders (e.g. Flemish GRB parcels/buildings, Belgian/Dutch cadastral "
        "parcels, OpenStreetMap). `crs` is required on align/predict/evaluate "
        "(no reprojection is done). Call `list_reference_sources`/"
        "`list_processors`/`describe_config` first if unsure which values "
        "`reference`/`processor`/config fields accept."
    ),
)

# Parameter descriptions shared by the tools (the JSON schema is all the
# calling model sees, so every parameter gets one).
Thematic = Annotated[
    GeoSource,
    Field(
        description="Thematic data: an inline GeoJSON FeatureCollection, or a "
        "GeoJSON file path/URL."
    ),
]
Reference = Annotated[
    GeoSource,
    Field(
        description="Reference data: an inline GeoJSON FeatureCollection, or a "
        "string spec such as 'grb:ADP' (see `list_reference_sources`)."
    ),
]
Crs = Annotated[
    str,
    Field(
        description="CRS of the input data, e.g. 'EPSG:3812' (Belgian Lambert "
        "2008) or 'EPSG:31370' (Belgian Lambert72). No reprojection is done."
    ),
]
OptionalDistances = Annotated[
    Optional[List[float]],
    Field(
        description="Relevant distances in meters. Default: 0.0-3.0 m in 0.1 m steps."
    ),
]
IdProperty = Annotated[
    str, Field(description="Thematic GeoJSON property used as the feature id.")
]
ReferenceIdProperty = Annotated[
    str,
    Field(
        description="Reference GeoJSON property used as the feature id (ignored "
        "by sources with their own id, e.g. GRB)."
    ),
]
ThematicIds = Annotated[
    Optional[List[str]],
    Field(description="Only process these thematic ids. Default: all features."),
]
Processor = Annotated[
    ProcessorChoice,
    Field(
        description="Processor class for the geometric alignment (see `list_processors`)."
    ),
]
ProcessorConfigArg = Annotated[
    Optional[Dict[str, Any]],
    Field(
        description="ProcessorConfig overrides, by field name (see `describe_config`)."
    ),
]
AlignerConfigArg = Annotated[
    Optional[Dict[str, Any]],
    Field(
        description="AlignerConfig overrides, by field name (see `describe_config`)."
    ),
]
Partition = Annotated[
    int,
    Field(
        description="Grid cell size (m) used to split the area into separate "
        "requests to web-service reference sources (e.g. GRB)."
    ),
]
Attributes = Annotated[
    bool, Field(description="Include the original thematic attributes in the output.")
]
Metadata = Annotated[
    bool,
    Field(
        description="Add the alignment metadata (brdr_metadata) to the output "
        "(sets log_metadata in the aligner config)."
    ),
]
Include = Annotated[
    Optional[List[ResultGeometry]],
    Field(
        description="Result geometries to return. Default: result, "
        "result_diff_plus, result_diff_min."
    ),
]
MaxFeatures = Annotated[
    int,
    Field(description="Maximum number of features returned per result geometry."),
]
PredictionStrategyArg = Annotated[
    PredictionStrategy,
    Field(
        description="all keeps every candidate, best keeps only the top-scoring "
        "one, original keeps the original geometry when multiple candidates are "
        "found."
    ),
]
FullReferenceStrategyArg = Annotated[
    FullReferenceStrategy,
    Field(description="How strongly full-reference matches are preferred."),
]


def _jsonable(value: Any) -> Any:
    if isinstance(value, Enum):
        return value.name
    if isinstance(value, tuple):
        return list(value)
    return value


def _truncate(
    feature_collections: Dict[str, Any],
    include: Optional[List[str]],
    max_features: int,
) -> Dict[str, Any]:
    """Keeps only `include` keys (default: `DEFAULT_INCLUDE`) and caps each
    FeatureCollection at `max_features` features, flagging truncation."""

    keys = include or DEFAULT_INCLUDE
    payload: Dict[str, Any] = {}
    truncated_keys = []
    for key in keys:
        fc = feature_collections.get(key)
        if fc is None:
            continue
        features = fc.get("features", [])
        if len(features) > max_features:
            fc = {**fc, "features": features[:max_features]}
            truncated_keys.append(key)
        payload[key] = fc
    if truncated_keys:
        payload["_truncated"] = {
            "keys": truncated_keys,
            "max_features": max_features,
            "note": "Re-call with a larger `max_features` or narrower scope "
            "(e.g. fewer thematic_ids) to see every feature.",
        }
    return payload


def _run_payload(
    run: AlignmentRun,
    result_type: AlignerResultType,
    *,
    attributes: bool,
    metadata: bool,
    include: Optional[List[str]],
    max_features: int,
) -> Dict[str, Any]:
    feature_collections = run.to_geojson(
        result_type=result_type,
        add_metadata=metadata,
        add_original_attributes=attributes,
    )
    return {
        "summary": run.summarize(result_type=result_type),
        "geojson": _truncate(feature_collections, include, max_features),
    }


def _config_overrides(
    processor_config: Optional[Dict[str, Any]],
    aligner_config: Optional[Dict[str, Any]],
    metadata: bool = False,
) -> Tuple[Optional[ProcessorConfig], Optional[AlignerConfig]]:
    proc_cfg = (
        processor_config_from_dict(processor_config) if processor_config else None
    )
    align_cfg = aligner_config_from_dict(aligner_config) if aligner_config else None
    if metadata:
        align_cfg = dataclasses.replace(align_cfg or AlignerConfig(), log_metadata=True)
    return proc_cfg, align_cfg


@mcp.tool()
@_tool_error
def align_geometry(
    thematic: Thematic,
    reference: Reference,
    relevant_distances: Annotated[
        List[float], Field(description="Relevant distances in meters, e.g. [1, 2].")
    ],
    crs: Crs,
    id_property: IdProperty = "id",
    reference_id_property: ReferenceIdProperty = "id",
    thematic_ids: ThematicIds = None,
    processor: Processor = ProcessorChoice.aligner,
    processor_config: ProcessorConfigArg = None,
    aligner_config: AlignerConfigArg = None,
    partition: Partition = DEFAULT_PARTITION,
    attributes: Attributes = True,
    metadata: Metadata = False,
    include: Include = None,
    max_features: MaxFeatures = DEFAULT_MAX_FEATURES,
) -> Dict[str, Any]:
    """
    Aligns thematic geometries to a reference layer at one or more relevant
    distances (`Aligner.process`) and returns the result of every distance.
    Use `predict_alignment` when you don't know which distance to use.
    """

    proc_cfg, align_cfg = _config_overrides(processor_config, aligner_config, metadata)
    run = run_alignment(
        thematic,
        reference,
        relevant_distances,
        id_property=id_property,
        reference_id_property=reference_id_property,
        crs=crs,
        thematic_ids=thematic_ids,
        processor_id=resolve_processor_id(processor),
        processor_config=proc_cfg,
        aligner_config=align_cfg,
        reference_kwargs={"partition": partition},
    )
    return _run_payload(
        run,
        AlignerResultType.PROCESSRESULTS,
        attributes=attributes,
        metadata=metadata,
        include=include,
        max_features=max_features,
    )


@mcp.tool()
@_tool_error
def predict_alignment(
    thematic: Thematic,
    reference: Reference,
    crs: Crs,
    relevant_distances: OptionalDistances = None,
    id_property: IdProperty = "id",
    reference_id_property: ReferenceIdProperty = "id",
    thematic_ids: ThematicIds = None,
    processor: Processor = ProcessorChoice.aligner,
    processor_config: ProcessorConfigArg = None,
    aligner_config: AlignerConfigArg = None,
    partition: Partition = DEFAULT_PARTITION,
    result_type: Annotated[
        PredictResultType,
        Field(
            description="predictions: only the stable candidates (with "
            "brdr_prediction_score and brdr_stability); processresults: the "
            "result of every distance."
        ),
    ] = PredictResultType.predictions,
    attributes: Attributes = True,
    metadata: Metadata = False,
    include: Include = None,
    max_features: MaxFeatures = DEFAULT_MAX_FEATURES,
) -> Dict[str, Any]:
    """
    Predicts the interesting relevant distances (`Aligner.predict`): aligns
    over a range of distances and keeps the results that stay stable, each
    with a prediction score. Use this when you don't yet know which relevant
    distance to use.
    """

    proc_cfg, align_cfg = _config_overrides(processor_config, aligner_config, metadata)
    run = run_prediction(
        thematic,
        reference,
        relevant_distances,
        id_property=id_property,
        reference_id_property=reference_id_property,
        crs=crs,
        thematic_ids=thematic_ids,
        processor_id=resolve_processor_id(processor),
        processor_config=proc_cfg,
        aligner_config=align_cfg,
        reference_kwargs={"partition": partition},
    )
    return _run_payload(
        run,
        AlignerResultType(PredictResultType(result_type).value),
        attributes=attributes,
        metadata=metadata,
        include=include,
        max_features=max_features,
    )


@mcp.tool()
@_tool_error
def evaluate_alignment(
    thematic: Thematic,
    reference: Reference,
    crs: Crs,
    relevant_distances: OptionalDistances = None,
    id_property: IdProperty = "id",
    reference_id_property: ReferenceIdProperty = "id",
    thematic_ids: ThematicIds = None,
    full_reference_strategy: FullReferenceStrategyArg = (
        FullReferenceStrategy.NO_FULL_REFERENCE
    ),
    prediction_strategy: PredictionStrategyArg = PredictionStrategy.ALL,
    processor: Processor = ProcessorChoice.aligner,
    processor_config: ProcessorConfigArg = None,
    aligner_config: AlignerConfigArg = None,
    partition: Partition = DEFAULT_PARTITION,
    attributes: Attributes = True,
    metadata: Metadata = False,
    include: Include = None,
    max_features: MaxFeatures = DEFAULT_MAX_FEATURES,
) -> Dict[str, Any]:
    """
    Evaluates the predictions for thematic geometries (`Aligner.evaluate`):
    every candidate gets an evaluation label (`brdr_evaluation`) and a
    prediction score; the summary counts the labels.
    """

    max_predictions, multi_to_best_prediction = prediction_strategy_to_params(
        PredictionStrategy(prediction_strategy)
    )
    proc_cfg, align_cfg = _config_overrides(processor_config, aligner_config, metadata)
    run = run_evaluation(
        thematic,
        reference,
        relevant_distances,
        id_property=id_property,
        reference_id_property=reference_id_property,
        crs=crs,
        thematic_ids=thematic_ids,
        full_reference_strategy=FullReferenceStrategy(full_reference_strategy),
        max_predictions=max_predictions,
        multi_to_best_prediction=multi_to_best_prediction,
        processor_id=resolve_processor_id(processor),
        processor_config=proc_cfg,
        aligner_config=align_cfg,
        reference_kwargs={"partition": partition},
    )
    return _run_payload(
        run,
        AlignerResultType.EVALUATED_PREDICTIONS,
        attributes=attributes,
        metadata=metadata,
        include=include,
        max_features=max_features,
    )


@mcp.tool()
@_tool_error
def actualize_grb(
    thematic: Annotated[
        GeoSource,
        Field(
            description="A previous brdr result: inline GeoJSON or a GeoJSON "
            "file path/URL, with its alignment observation in `metadata_field`."
        ),
    ],
    grb_type: Annotated[
        str, Field(description="GRB collection to align against, e.g. ADP, GBG.")
    ] = DEFAULT_GRB_TYPE,
    id_property: Annotated[
        str,
        Field(
            description="Thematic GeoJSON property used as the feature id (also "
            "the id field name unless `id_theme_fieldname` is given)."
        ),
    ] = "id",
    id_theme_fieldname: Annotated[
        Optional[str], Field(description="Overrides `id_property` as id field name.")
    ] = None,
    metadata_field: Annotated[
        str,
        Field(
            description="Attribute holding the existing alignment observation (JSON)."
        ),
    ] = METADATA_FIELD_NAME,
    max_distance: Annotated[
        float,
        Field(description="Maximum distance (m) to search, checked in 0.1 m steps."),
    ] = DEFAULT_MAX_DISTANCE_FOR_ACTUALISATION,
    prediction_strategy: PredictionStrategyArg = PredictionStrategy.ALL,
    full_reference_strategy: FullReferenceStrategyArg = (
        FullReferenceStrategy.NO_FULL_REFERENCE
    ),
    crs: Annotated[
        str,
        Field(
            description="CRS of the input data: 'EPSG:3812' (Lambert 2008, "
            "default) or 'EPSG:31370' (Lambert72). No reprojection is done."
        ),
    ] = GRB_DEFAULT_CRS,
    attributes: Attributes = True,
    max_workers: Annotated[
        Optional[int], Field(description="Number of parallel threads to use.")
    ] = None,
    processor: Processor = ProcessorChoice.aligner,
    processor_config: ProcessorConfigArg = None,
    include: Include = None,
    max_features: MaxFeatures = DEFAULT_MAX_FEATURES,
) -> Dict[str, Any]:
    """
    Re-evaluates a previous brdr result against the *current* Flemish GRB:
    detects the features affected by GRB changes since the last alignment and
    proposes new, evaluated alignments for them. Needs network access. The
    summary has a feature count and a count per evaluation label.
    """

    proc_cfg, _ = _config_overrides(processor_config, None, False)
    result = run_grb_actualisation(
        thematic,
        id_property=id_property,
        id_theme_fieldname=id_theme_fieldname,
        base_metadata_field=metadata_field,
        grb_type_name=grb_type,
        max_distance_for_actualisation=max_distance,
        prediction_strategy=PredictionStrategy(prediction_strategy),
        full_reference_strategy=FullReferenceStrategy(full_reference_strategy),
        crs=crs,
        attributes=attributes,
        max_workers=max_workers,
        processor_id=resolve_processor_id(processor),
        processor_config=proc_cfg,
    )
    return {
        "summary": summarize_grb_actualisation(result),
        "geojson": _truncate(result, include, max_features),
    }


@mcp.tool()
@_tool_error
def list_reference_sources() -> Dict[str, Any]:
    """Lists the string specs the `reference` argument understands (prefix,
    description, example), besides passing an inline GeoJSON object directly."""

    return {
        "sources": [
            {
                "prefix": src.prefix,
                "description": src.description,
                "example": src.example,
                "requires_network": src.requires_network,
                "availability_warning": src.availability_warning,
            }
            for src in _list_reference_sources()
        ],
        "note": (
            "An inline GeoJSON FeatureCollection object is always accepted "
            "directly as `thematic`/`reference` too, instead of a string spec."
        ),
    }


@mcp.tool()
@_tool_error
def list_processors() -> Dict[str, Any]:
    """Lists the values accepted by the `processor` argument on
    align_geometry/predict_alignment/evaluate_alignment."""

    return {"processors": [p.value for p in ProcessorChoice]}


@mcp.tool()
@_tool_error
def describe_config() -> Dict[str, Any]:
    """Describes every `ProcessorConfig`/`AlignerConfig` field (name, type,
    default, description) accepted by `processor_config`/`aligner_config`."""

    def _dump(infos):
        return [
            {
                "name": info.name,
                "type": info.type,
                "default": _jsonable(info.default),
                "description": info.description,
            }
            for info in infos
        ]

    return {
        "processor": _dump(describe_processor_config()),
        "aligner": _dump(describe_aligner_config()),
    }


def main() -> None:
    # stdout is the JSON-RPC channel of the stdio transport: log to stderr.
    configure_console_logging()
    mcp.run()


if __name__ == "__main__":
    sys.exit(main() or 0)
