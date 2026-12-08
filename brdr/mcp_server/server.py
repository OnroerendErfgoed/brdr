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

import functools
import sys
from enum import Enum
from typing import Any
from typing import Dict
from typing import List
from typing import Optional
from typing import Union

from brdr.be.grb.constants import GRB_DEFAULT_CRS
from brdr.config_schema import aligner_config_from_dict
from brdr.config_schema import describe_aligner_config
from brdr.config_schema import describe_processor_config
from brdr.config_schema import processor_config_from_dict
from brdr.constants import METADATA_FIELD_NAME
from brdr.enums import AlignerResultType
from brdr.enums import FullReferenceStrategy
from brdr.enums import PredictionStrategy
from brdr.ops import AlignmentRun
from brdr.ops import ProcessorChoice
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
        "parcels, OpenStreetMap). Call `list_reference_sources`/"
        "`list_processors`/`describe_config` first if unsure which values "
        "`reference`/`processor`/config fields accept."
    ),
)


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


def _geojson_payload(
    run: AlignmentRun,
    result_type: AlignerResultType,
    include: Optional[List[str]],
    max_features: int,
) -> Dict[str, Any]:
    return _truncate(run.to_geojson(result_type=result_type), include, max_features)


def _config_overrides(
    processor_config: Optional[Dict[str, Any]], aligner_config: Optional[Dict[str, Any]]
):
    return (
        processor_config_from_dict(processor_config) if processor_config else None,
        aligner_config_from_dict(aligner_config) if aligner_config else None,
    )


@mcp.tool()
@_tool_error
def align_geometry(
    thematic: GeoSource,
    reference: GeoSource,
    relevant_distances: List[float],
    crs: str,
    id_property: str = "id",
    reference_id_property: str = "id",
    thematic_ids: Optional[List[str]] = None,
    processor: str = "aligner",
    processor_config: Optional[Dict[str, Any]] = None,
    aligner_config: Optional[Dict[str, Any]] = None,
    partition: int = 1000,
    result_type: str = "processresults",
    include: Optional[List[str]] = None,
    max_features: int = DEFAULT_MAX_FEATURES,
) -> Dict[str, Any]:
    """
    Aligns thematic geometries to a reference layer across one or more
    relevant distances (`Aligner.process`).

    `thematic`/`reference` each accept an inline GeoJSON FeatureCollection
    object, or a string spec (file path/URL, or a prefixed form like
    `grb:ADP` -- see `list_reference_sources`). `processor` picks which
    geometric processor class to use (see `list_processors`).

    `crs` is required: the CRS of the input data, e.g. "EPSG:3812" (Belgian
    Lambert 2008) or "EPSG:31370" (Belgian Lambert72). No reprojection is done.
    """

    proc_cfg, align_cfg = _config_overrides(processor_config, aligner_config)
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
    rt = AlignerResultType(result_type)
    return {
        "summary": run.summarize(result_type=rt),
        "geojson": _geojson_payload(run, rt, include, max_features),
    }


@mcp.tool()
@_tool_error
def predict_alignment(
    thematic: GeoSource,
    reference: GeoSource,
    crs: str,
    relevant_distances: Optional[List[float]] = None,
    id_property: str = "id",
    reference_id_property: str = "id",
    thematic_ids: Optional[List[str]] = None,
    processor: str = "aligner",
    processor_config: Optional[Dict[str, Any]] = None,
    aligner_config: Optional[Dict[str, Any]] = None,
    partition: int = 1000,
    include: Optional[List[str]] = None,
    max_features: int = DEFAULT_MAX_FEATURES,
) -> Dict[str, Any]:
    """
    Analyzes stability across a distance series and scores candidate
    results (`Aligner.predict`), instead of just aligning at fixed
    distances. Use this when you don't yet know which relevant distance(s)
    to use. Omit `relevant_distances` to use `Aligner.predict`'s own
    0.0-3.0m/0.1m default range.

    `crs` is required: the CRS of the input data, e.g. "EPSG:3812" (Belgian
    Lambert 2008) or "EPSG:31370" (Belgian Lambert72). No reprojection is done.
    """

    proc_cfg, align_cfg = _config_overrides(processor_config, aligner_config)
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
    return {
        "summary": run.summarize(),
        "geojson": _geojson_payload(
            run, AlignerResultType.PROCESSRESULTS, include, max_features
        ),
    }


@mcp.tool()
@_tool_error
def evaluate_alignment(
    thematic: GeoSource,
    reference: GeoSource,
    crs: str,
    relevant_distances: Optional[List[float]] = None,
    id_property: str = "id",
    reference_id_property: str = "id",
    thematic_ids: Optional[List[str]] = None,
    full_reference_strategy: str = "no_full_reference",
    prediction_strategy: str = "all",
    processor: str = "aligner",
    processor_config: Optional[Dict[str, Any]] = None,
    aligner_config: Optional[Dict[str, Any]] = None,
    partition: int = 1000,
    include: Optional[List[str]] = None,
    max_features: int = DEFAULT_MAX_FEATURES,
) -> Dict[str, Any]:
    """
    Evaluates/classifies predictions for thematic geometries against a
    reference layer (`Aligner.evaluate`). `prediction_strategy` picks how
    many candidates to keep: `all` (every candidate), `best` (only the
    top-scoring one), or `original` (keep the original geometry when
    multiple candidates are found). Omit `relevant_distances` to use
    `Aligner.evaluate`'s own 0.0-3.0m default range.

    `crs` is required: the CRS of the input data, e.g. "EPSG:3812" (Belgian
    Lambert 2008) or "EPSG:31370" (Belgian Lambert72). No reprojection is done.
    """

    from brdr.ops import prediction_strategy_to_params

    max_predictions, multi_to_best_prediction = prediction_strategy_to_params(
        PredictionStrategy(prediction_strategy)
    )
    proc_cfg, align_cfg = _config_overrides(processor_config, aligner_config)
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
    rt = AlignerResultType.EVALUATED_PREDICTIONS
    return {
        "summary": run.summarize(result_type=rt),
        "geojson": _geojson_payload(run, rt, include, max_features),
    }


@mcp.tool()
@_tool_error
def actualize_grb(
    thematic: GeoSource,
    grb_type: str = "ADP",
    id_property: str = "id",
    id_theme_fieldname: Optional[str] = None,
    metadata_field: str = METADATA_FIELD_NAME,
    max_distance: float = 2.0,
    prediction_strategy: str = "all",
    full_reference_strategy: str = "no_full_reference",
    crs: str = GRB_DEFAULT_CRS,
    attributes: bool = True,
    include: Optional[List[str]] = None,
    max_features: int = DEFAULT_MAX_FEATURES,
) -> Dict[str, Any]:
    """
    Re-evaluates a previous brdr result (a thematic GeoJSON carrying its
    alignment observation in `metadata_field`) against the *current*
    Flemish GRB, to detect and realign features affected by reference
    updates since the last run. Needs network access to the GRB service.

    `crs` is the CRS of the input data (default "EPSG:3812", Belgian Lambert
    2008; use "EPSG:31370" for Lambert72). No reprojection is done.
    """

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
    mcp.run()


if __name__ == "__main__":
    sys.exit(main() or 0)
