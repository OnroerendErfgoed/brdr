---
name: brdr-mcp-ops
description: Use when the `brdr` MCP server is connected (tools named align_geometry, predict_alignment, evaluate_alignment, actualize_grb, list_reference_sources, list_processors, or describe_config appear in your tool list) and the user wants to align, predict, or evaluate geometries, or refresh a result against the current Flemish GRB. Explains which tool to call, how to supply thematic/reference data, how to read the response, and when writing Python instead is the better choice.
---

# Operating the `brdr` MCP server

The `brdr` MCP server exposes `brdr`'s alignment operations as tools so you
can align/predict/evaluate geometries directly in this conversation, without
writing or running Python. Every tool is a thin wrapper around the same
`brdr.ops` layer the `brdr` CLI uses -- for conceptual "why this processor /
why this parameter" guidance, see the `brdr-usage` skill; this skill is
about *operating the tools themselves*.

## Which tool

| Situation | Call |
|---|---|
| You know the relevant distance(s) to align at | `align_geometry` |
| You don't yet know the right distance -- find stable candidates | `predict_alignment` |
| You need scored/classified predictions (QA-style) | `evaluate_alignment` |
| You have a *previous* brdr result and want to re-check it against the current GRB | `actualize_grb` |
| You're unsure what to pass as `reference`/`processor`/config fields | `list_reference_sources` / `list_processors` / `describe_config` -- call these first, don't guess |

## Supplying `thematic`/`reference`

Both accept, interchangeably:

- **An inline GeoJSON `FeatureCollection` object** -- the normal case when
  you already have the geometry in the conversation (e.g. the user pasted
  it, or an earlier tool call produced it). Just pass the object directly.
- **A string spec** when the data is a known external source:
  `geojson:<path_or_url>`, `grb:ADP` (GRB, by collection id),
  `grb-fiscal:2023` (fiscal/historic parcels by year), `be-cadastral`
  (Belgian cadastral), `nl-brk:perceel` (Dutch BRK), `osm:buildings`
  (`buildings`/`landuse`/`streets` presets). Call `list_reference_sources`
  if unsure which prefix applies, rather than guessing one.

**`crs` is required** on `align_geometry`/`predict_alignment`/
`evaluate_alignment`: the CRS the data is in, e.g. `"EPSG:3812"` (Belgian
Lambert 2008) or `"EPSG:31370"` (Lambert72). brdr does not reproject, so
pass the CRS of the coordinates you have (Lambert72 coordinates look like
x 20 000-260 000, Lambert 2008 like x 520 000-760 000); ask the user if it
is unclear. `actualize_grb` defaults to `"EPSG:3812"`; pass `"EPSG:31370"`
for Lambert72 data. GRB sources only work with these two.

`processor` takes a friendly name (`aligner` (default), `dieussaert`,
`snap`, `network`, `anchor`, `topology`, `directed-network`,
`directed-anchor`) -- call `list_processors` to confirm the exact spelling
rather than assuming. `processor_config`/`aligner_config` take inline
objects with the same fields as `brdr`'s `ProcessorConfig`/`AlignerConfig`
(e.g. `{"od_strategy": "EXCLUDE"}`) -- call `describe_config` to see every
available field, its default, and its meaning before guessing a value.

Output options: `attributes` (default `true`) keeps the original thematic
attributes; `metadata` (default `false`) adds `brdr_metadata`.
`predict_alignment` returns only the stable candidates by default
(`result_type="processresults"` for the result of every distance).

## Reading the response

`align_geometry`/`predict_alignment`/`evaluate_alignment` return:

```jsonc
{
  "summary": {
    "thematic_feature_count": 1,
    "relevant_distances": [...],
    "result_count": 2,
    "remarks": {...},
    "evaluations": {...}   // evaluate_alignment only
  },
  "geojson": {
    "result": { "type": "FeatureCollection", "...": "..." },
    "result_diff_plus": { "...": "..." },
    "result_diff_min": { "...": "..." }
  }
}
```

`actualize_grb` returns the same `geojson`, with a summary of
`feature_count` and `evaluations` (count per label).

- Read `summary` first -- it's small and tells you at a glance how many
  features were processed and what happened (`remarks`/`evaluations` counts
  per label, e.g. `"resulting geometry equal to original geometry"` means
  nothing changed for that feature).
- Per feature: `predict_alignment` candidates carry `brdr_prediction_score`
  and `brdr_stability`; `evaluate_alignment` results carry `brdr_evaluation`
  (`TO_CHECK_*` means manual review is advised) and `brdr_prediction_score`.
- `geojson` only includes `result`/`result_diff_plus`/`result_diff_min` by
  default. Pass `include: [...]` (also available:
  `result_diff`, `result_relevant_intersection`, `result_relevant_diff`) if
  you need more, and `max_features` (default 200) if a collection might be
  large.
- If `geojson._truncated` is present, the response was capped -- re-call
  with a larger `max_features` or a narrower `thematic_ids` list rather than
  assuming you saw every feature.

## Errors

Tool errors come back as a clear, specific message (e.g. "Unknown reference
source 'wfs:...'. Supported prefixes: ..."), not a raw traceback. Read it,
fix the argument, and retry -- don't ask the user to debug a stack trace
that isn't there.

## When *not* to use these tools

Prefer writing Python (or the `brdr` CLI) instead when:

- Processing many features/files in a loop or a scheduled job -- MCP tool
  calls are for interactive, one-off, or small-batch use.
- The task needs a custom `Processor`/`Predictor`/`Evaluator`/`Descriptor`
  subclass, or any behavior beyond what `processor_config`/`aligner_config`
  fields expose.
- The task needs visualization (`brdr.viz`) or a format these tools don't
  return directly (the tools only return GeoJSON in-message; for GeoPackage/
  Parquet files on disk, use the CLI's `--format gpkg` or the Python
  `to_gpkg`/`to_parquet` export API -- see `brdr-usage`).

In those cases, switch to the `brdr-usage` skill's guidance and write (or
run via the CLI) the equivalent Python directly.
