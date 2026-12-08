---
name: brdr-usage
description: Use when writing, reviewing, or debugging Python code that uses the `brdr` library (Aligner, Loader, processors) to align thematic geometries to reference borders -- e.g. parcels/buildings to GRB, cadastral or OSM data. Helps pick the right loader, processor, operation (process/predict/evaluate) and config parameters instead of guessing from the API surface, and steers toward the current export API instead of deprecated methods. Trigger on "brdr", "Aligner", "align geometries/boundaries/parcels to reference", "GRB", "realign", or when a repo imports `brdr`.
---

# Using `brdr`

`brdr` aligns thematic geometries (parcels, buildings, any polygon/line/point
layer) to a trusted reference layer (e.g. Flemish GRB, Belgian/Dutch
cadastral data, OSM) within a tolerance ("relevant distance"). This skill is
decision-oriented: it tells you *which* class/method/parameter to reach for.
For exhaustive parameter lists and API signatures, read the docstrings
directly or the published docs
(<https://onroerenderfgoed.github.io/brdr/>) -- don't try to memorize them
here.

## The non-negotiable basics

1. **CRS must be projected, meter units**, and thematic + reference data
   must share the same CRS. `Aligner(crs=...)` is **required** (no default), e.g.
   `"EPSG:3812"` (Belgian Lambert 2008) or `"EPSG:31370"` (Lambert72); brdr does
   not reproject. GRB/Belgian helpers default to `EPSG:3812`.
   `relevant_distance` is expressed in CRS units -- a degree-based CRS makes
   it meaningless.
2. Every thematic feature needs a **stable unique id** (the loader's
   `id_property`).
3. Test on a small sample before processing a full dataset.

If code you're reviewing/writing violates one of these, flag it before
anything else -- it's the single most common source of "the result looks
wrong" bug reports for `brdr`.

## The canonical shape

```python
from brdr.aligner import Aligner
from brdr.loader import DictLoader  # or GeoJsonLoader/GeoDataFrameLoader/... -- see below
from brdr.geometry_utils import geom_from_wkt

aligner = Aligner(crs="EPSG:31370")
aligner.load_thematic_data(DictLoader({"t1": geom_from_wkt("POLYGON (...)")}))
aligner.load_reference_data(DictLoader({"r1": geom_from_wkt("POLYGON (...)")}))

result = aligner.process(relevant_distances=[1])   # or .predict(...) / .evaluate(...)

gdf = result.to_gdf(aligner, profile="analysis")   # or .to_gpkg(...)/.to_geojson_file(...)
```

Do **not** write `result.get_results_as_geojson(...)`,
`result.get_results_as_geodataframe(...)`, `result.save_results(...)` or
`collection.to_geojson()`/`to_geodataframe()`: they are deprecated (they emit
a `DeprecationWarning`). Use `to_gdf`/`to_geojson`/`to_geojson_file`/
`to_gpkg`/`to_parquet` or the unified `result.export(...)`. `to_geojson`
returns one FeatureCollection; the old `get_results_as_geojson(...)["result"]`
is `to_geojson(aligner)`, other result geometries via
`to_geojson(aligner, geometry="result_diff_plus")` etc. Parquet needs
`pip install brdr[parquet]`.

## Which operation: `process` / `predict` / `evaluate`

**Default to `predict`/`evaluate`, not `process` with a guessed distance.**
If you're about to write `aligner.process(relevant_distances=[<some number>])`
where that number wasn't already determined by a prior `predict(...)`/
`evaluate(...)` run (or isn't a fixed business rule the user stated), stop
and suggest `predict`/`evaluate` instead -- sweeping a distance range and
letting `brdr` find where the result stabilizes is the library's core
strength, not an optional extra.

| You already know... | Use | Output |
|---|---|---|
| The exact relevant distance(s) to apply (e.g. a fixed business rule, or the output of a prior `predict`/`evaluate` run) | `aligner.process(relevant_distances=[...])` | One result per feature per distance |
| ...but not which distance is "right" -- the common case | `aligner.predict(relevant_distances=[...])` | Candidates scored by stability across the distance series |
| ...and you need QA classification/scoring too, or a pipeline must decide automatically | `aligner.evaluate(relevant_distances=[...], full_reference_strategy=..., max_predictions=..., multi_to_best_prediction=...)` | Classified predictions (`Evaluation` labels, see below) |

Both `predict`/`evaluate` sweep a *series* of distances (default: `0.0`-`3.0`m
in `0.1`m steps if omitted) and collapse it into the handful of distances
where the result is actually stable -- they don't just run `process` in a
loop. See the full worked example (with real numbers) at
<https://onroerenderfgoed.github.io/brdr/prediction-and-evaluation.html>
before explaining this mechanism from memory.

All three accept an optional `processing_area` (a `shapely` geometry): only
the intersecting part of each thematic geometry is processed, the rest is
merged back unchanged. Use this for "only touch this project area" or
incremental-migration scenarios.

## Which loader

| Data is... | Loader |
|---|---|
| In-memory `{id: shapely geometry}` dict (quick scripts, tests) | `brdr.loader.DictLoader` |
| A GeoPandas `GeoDataFrame` already in memory | `brdr.loader.GeoDataFrameLoader` |
| A local GeoJSON file | `brdr.loader.GeoJsonFileLoader` |
| GeoJSON behind an http(s) URL | `brdr.loader.GeoJsonUrlLoader` |
| An inline GeoJSON `FeatureCollection` dict | `brdr.loader.GeoJsonLoader(data=...)` |
| A WFS 2.0.0 endpoint (reference only) | `brdr.loader.WFSReferenceLoader` |
| An OGC API - Features endpoint (reference only) | `brdr.loader.OGCFeatureAPIReferenceLoader` |
| Flemish GRB, current (reference only) | `brdr.be.grb.loader.GRBActualLoader(grb_type=GRBType.ADP/GBG/...)` |
| Flemish GRB, fiscal/historic parcels by year (reference only) | `brdr.be.grb.loader.GRBFiscalParcelLoader(year=...)` |
| Belgian cadastral parcels (reference only) | `brdr.be.be.BeCadastralParcelLoader` |
| Dutch BRK / kadastrale kaart (reference only) | `brdr.nl.loader.BRKLoader(brk_type=...)` |
| OpenStreetMap features by tag (reference only) | `brdr.osm.loader.OSMLoader(osm_tags={...})` |

Reference-only loaders that need the aligner's spatial context (GRB, BRK, BE
cadastral, OSM) require thematic data to already be loaded first, and take
`aligner=...` in their constructor.

## Which processor

Default `AlignerGeometryProcessor` is right for the large majority of
cases -- it auto-selects internally by geometry context. Change it only when:

| Scenario | Processor |
|---|---|
| Polygon-to-polygon, speed matters | `DieussaertGeometryProcessor` |
| Mixed point/line/polygon, generic network behavior | `NetworkGeometryProcessor` |
| One-way/directional routing constraints | `DirectedNetworkGeometryProcessor` |
| Lines that should follow thematic anchor points/turning structure | `AnchorGeometryProcessor` |
| ...with one-way constraints too | `DirectedAnchorGeometryProcessor` |
| Shared-boundary consistency between neighboring thematic features (experimental) | `TopologyProcessor` |
| Explicit vertex/edge snapping workflow | `SnapGeometryProcessor` |

Pass it via `Aligner(processor=SomeProcessor(ProcessorConfig(...)))` --
every processor class shares the same `(config: ProcessorConfig, feedback=None)`
constructor.

## Key parameters (full list: `ProcessorConfig`/`AlignerConfig`)

- `od_strategy` (`OpenDomainStrategy`): how to handle thematic parts **not**
  covered by any reference polygon (only matters when the reference has
  polygon coverage). Choose explicitly based on business semantics: keep
  as-is, exclude, or snap to a virtual/reference boundary.
- `snap_strategy` (`SnapStrategy`): vertex/edge preference during snapping.
  Strict vertex modes when reference vertices are authoritative; no-preference
  when edge proximity is equally valid.
- `correction_distance` (`AlignerConfig`): technical cleanup tolerance in
  post-processing. Keep small relative to data resolution -- too large
  over-smooths valid small features.
- `diff_metric` (`AlignerConfig`): how `predict`/`evaluate` measure change
  over the distances. Applies to polygons; lines use
  `DiffMetric.LINE_CHANGE_BETWEEN_DISTANCES` unless a length metric is set,
  with `line_stability_tolerance` (default 0.5 m) as tolerance; points use
  `TOTAL_DISTANCE`.
- `processing_area` (argument of `process`/`predict`/`evaluate`): only the
  part inside the area changes; inside it the result matches a full run, and
  lines are reconnected at the area boundary.
- `threshold_overlap_percentage`: % threshold to decide whether a candidate
  reference polygon should be included when no relevant intersection/diff
  exists.
- `mitre_limit`: buffer-operation corner behavior; higher keeps sharper
  corners, lower reduces spikes.
- `network_use_directed_graph` + `network_oneway_*`: directed routing
  behavior -- only reliable when reference attributes encode direction well;
  no artificial reverse paths are invented if a directed path doesn't exist.

Tuning workflow: fix a representative sample → sweep `relevant_distance` →
inspect geometric deltas/stability → lock `od_strategy`/`snap_strategy` →
validate on a larger holdout set.

## Interpreting output

Per feature per distance you get a `ProcessResult` with:

| Field | Meaning |
|---|---|
| `result` | The aligned geometry |
| `result_diff` | Total changed area/geometry |
| `result_diff_plus` | Part added vs. the original |
| `result_diff_min` | Part removed vs. the original |

Properties carry a `brdr_remark` list of `ProcessRemark` values, most
commonly: `RESULT_UNCHANGED` (no effective change), `INPUT_CIRCLE`
(circle-like geometry guard, original kept), `INVALID_EMPTY_RETURNED`
(processor's intermediate output was unusable, empty geometry returned).

`evaluate(...)` additionally assigns an `Evaluation` label (`brdr_evaluation`
property) such as `PREDICTION_UNIQUE`/`PREDICTION_UNIQUE_AND_FULL_REFERENCE`
(confident), or `TO_CHECK_*` variants (manual review advised) -- never
silently trust an evaluated result without checking this label in an
automated pipeline.

## Common first-run problems

| Symptom | Check |
|---|---|
| Nothing changes | `relevant_distance` too small, or reference features not close enough |
| Too much changes | `relevant_distance` too large for the intended business rule |
| Results look shifted | Thematic/reference not in the same CRS |
| IDs missing/duplicated | Check the loader's `id_property`; duplicate ids with different geometries raise a `ValueError` (e.g. re-loading an export with several distances per id) |
| A feature has result `None` | Its processing failed (warning logged), e.g. larger than `ProcessorConfig.area_limit` |

## Related, deeper material (don't duplicate, link instead)

- Prediction/evaluation deep-dive (read this one first): <https://onroerenderfgoed.github.io/brdr/prediction-and-evaluation.html>
- Full parameter reference: <https://onroerenderfgoed.github.io/brdr/parameter-cookbook.html>
- Processor deep-dive: <https://onroerenderfgoed.github.io/brdr/processor-selection.html>
- Export API: <https://onroerenderfgoed.github.io/brdr/export-guide.html>
- CLI (`brdr align`/`predict`/`evaluate`/`actualize-grb`) for one-off/batch
  runs without writing Python: <https://onroerenderfgoed.github.io/brdr/cli.html>
- If the `brdr` MCP server is connected (tools like `align_geometry` appear
  in your tool list), see the `brdr-mcp-ops` skill for when to call those
  instead of writing Python.
