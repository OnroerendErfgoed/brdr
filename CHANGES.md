# 0.1.0

- Initial version

# 0.2.0

- add GRB update detection functions and logic
- refactor loader code and other non generic
  parts ([#17](https://github.com/OnroerendErfgoed/brdr/issues/17), ([#7](https://github.com/OnroerendErfgoed/brdr/issues/7))
- add functionality to set a maximum feature size for input
  features (([#50](https://github.com/OnroerendErfgoed/brdr/issues/50))
- fix bug resulting from overlapping features in thematic
  layer ([#46](https://github.com/OnroerendErfgoed/brdr/issues/46))

# 0.2.1

- fixed last_version_date in aligner.get_formula()
- fixed logic of evaluate() in grb.py
- added function to transform geojson to consistent geometry-type (MultiPolygon)

# 0.3.0

! Not Backwards compatible !

- Refactoring:
    - refactor the structure of the (internal) dicts: dict_series, dict_predicted. More logical and faster [#57]
    - refactoring of 'formula-function': more generic [#59]
    - removed deprecated loaders from codebase [#77]
    - simplify the core-functionalities of Aligner: process, predict, compare [#89]
    - cleanup unused functions [#81]

- Functionalities:
    - Add brdr-version to formula [#66]
    - predict: filter duplicate predictions [#70]
    - Predictor: add a attribute (nr_calculations) that states how many predictions are found, so it can used in the
      output [#69]
    - Added GRB-function"update_to_actual_version", to be used in brdrQ [#64]
    - Added GRBSpecificDateLoader: Alignment on GRB (parcels) on specific date [#63]
    - Added OnroerendErfgoedLoader, to load OnroerendErfgoed-data [#65]
- Bug fixing:
    - adding a safe_equals-function to catch GEOsException bug [#71]

# 0.4.0

! Not Backwards compatible !

- Refactoring:
    - Possibility for parallel processing [#97]
    - Changed Aligner constants to init-settings [#83]
    - Refactored ID-handling so strings,integers,... can be used as ID[#110]
    - Cleaned examples [#100]

- Functionalities:
    - Added evaluation-attributes to evaluate()-function [#99]
    - processing-remarks available in geojson-output [#103]
    - Added warning when input/output changed from polygon/multipolygon [#107]

- Bug fixing:
    - Bugfix on version_date [#96]
    - Bugfix on disappearing features [#105]

# 0.5.0

- Refactoring:
    - Updated dependencies [#127]
    - Improvement of the brdr-algorithm implementation [#119]

- Functionalities:
    - *no new functionalities*

- Bug fixing:
    - Bugfix needed when using non-textual identifiers (f.e. integers) when searching for GRB changes [#115]
    - Bugfix in predicted geometries: When no stable geometries found an empty list has to be returned instead of
      0.0 [#118]
    - Bugfix when reloading new thematic dictionary; the thematic union has to be recalculated [#122]
    - Bugfix for default list of relevant distances; Range-calculation omits the upper value [#117]
    - Bugfix when using 0m as relevant distance for GRB-actualisation [#121]
    - Bugfix so GRB-actualisation also works with local layers [#120]

# 0.6.0

- Refactoring:
    - Recalculation of the shape_index parameter [#137]
    - Cleaned up several OD-strategies that are not used[#136]
    - Performance gain for the algorithm by only calculating the 'outer boundary' [#142]

- Functionalities:
    - Predictor: Added sorting of predictions based on 'stability length', so the most logical predictions can be
      proposed [#133]
    - Evaluate: aligned features based on 'prediction_score' [#135][#58]
    - Evaluate: Added possibility to prefer 'full results' when evaluating alignments [#144]
    - Added new OD-strategies based on new snapping-function: SNAP_PREFER_VERTICES,
      SNAP_NO_PREFERENCE,SNAP_ONLY_VERTICES [#147]

- Bug fixing:
    - Bugfix for empty geometry[#140]
    - Bugfix for OD-snapping strategies [#146]

# 0.7.0

- Use tracing (=following lines) when snapping to reference borders [#154]
- adding 'partial_snapping' as parameter, to execute post-snapping on geometries that are partially covered [#157]
- Improvement of the od_strategies (SNAP_PREFER_VERTICES, SNAP_NO_PREFERENCE, SNAP_ONLY_VERTICES): performance
  gain [#153]
- Improvement of the od_strategy 'EXCLUDE':performance gain [#150]

# 0.8.0

! Not Backwards compatible !

- Always '0'(zero) added to the relevant distances when calculating predictions, so a (cleaned-up) original geometry is
  available in the process results[#167]
- evaluate()-function: improved and adapted parameters[#164]
- prediction_score: adapted that is an absolute value, expressing the stability-length (in cm)[#162]
- augmented prediction_score when this is stable at max_relevant_distance [#163]
- update_to_actual_grb: added logic that extra parameters (grb_type, max_predictions and full_strategy) can be
  defined[#161]
- Bugfix for updating to actual GRB (max_relevant_distance was always set to the default) [#160]

# 0.8.1

- upgrade hatchling
- added parameter to update_to_actual_grb()

# 0.9.0

- Adapted prediction score to a relative value between 0 and 100 (or -1 = no prediction)[#170]
- bugfix - catch exception when the content of a formula_field cannot be loaded/interpreted[#178]
- Change the default name 'theme_identifier' to 'brdr_id'[#179]
- Added a docker-service to repo - experimental [#143]
- Possibility to align (multi-) linestrings and (multi-)points to reference borders. experimental[#49]

# 0.10.0

! Not Backwards compatible !

- Adapted Enum OpenbaarDomeinStrategy to OpenDomainStrategy
- Adapted Enum Full to FullStrategy
- Added possibilities to align all types of input- and reference-geometries ((multi-)point,line and polygons) [#191]
- Added parameter 'preserve_topology' to keep relations between input-geometries [#90]
- Bugfix on _evaluate-function [#185]

# 0.11.0

! Not Backwards compatible !

- adapted function-name geojson_to_multi
- adapted predictor so point_snapping returns also predictions
- Bugfix for SNAP_ALL_SIDE with big relevant distance (100m) resulting in wrong result [#199]
- prediction-strategy: BEST/ALL/ORIGINAL: check if all records are found in result when using in combination with '
  ONLY_FULL-strategy' [#200]
- GRBActualLoader: support for all types of GRB collections (also lines and points)
- Fix for a better prediction of snapped lines

# 0.12.0

! Not Backwards compatible !

- fix for snapping geometries to points
- fix for snapping geometries to lines
- Changed OpenDomainStrategy from IntEnum to Enum [#210]
- Added enum PredictionStrategy
- New implementation to align points and lines (faster)

# 0.13.0

- removed python 3.9 support [#217]
- Added OSMLoader [#212]
- Added logic to align by lines (process by graph/network) - experimental
- Bugfix: Problem calculating graph_by_multilinestring [#228]

# 0.14.0

- Added stability indicator (brdr_stability True/False) to the predictor-output [#231]
- Refactoring: added a properties-dict to ProcessResults
- Bugfix in evaluate()-function

# 0.15.0

- code cleanup in the runup to 1.0.0 release, including breaking changes
- add metadata generation

# 0.15.1

- small fixes for missing paths and styling
- fixed examples for documentation and added documention link

# 0.15.2

- Performance fix for generating metadata
- Fix for TopologyProcessor processing with integer-Ids
- Fix for NetworkGeometryProcessor

# 0.15.3

- Added observation_properties to process_result
- Fix for GRB Updater
- Fix for Reference Loaders when no thematic data is loaded

# 0.15.4

- add brdr_observation to properties
- renamed observation to observations
- bump geopandas to 1.1.2
- write to geojson and geopackage
- metadata fix: added date
- update_to_grb fix
- improved networkgeometryprocessor

# 0.15.5

- major improvement for networkgeometryprocessor (stable results)

# 0.15.6

- Major performance improvement for snapgeometryprocessor
- General performance improvements for all processors
- Introduction of new SnapStrategy: PREFER_ENDS_AND_ANGLES [#329]
- BeCadastralLoader fix [#323]
- WFSReferenceLoader - support for XML [#324]
- GeoDataFrameLoader added [#326]
- Possibility to get results in a GeoDataFrame
- Cleanup of documentation
- Internal refactoring: added graph_utils.py

# 0.16.0

- Performance improvements in `evaluate(...)`:
    - reduced heavy deep-copy overhead
    - limited zero-distance recalculation to selected thematic IDs
    - observation caching for repeated predicted geometries
    - caching of base observations per thematic ID
- Performance improvements in processing flow:
    - reference candidate reuse across relevant distances
    - network reference-element preselection/caching
    - streaming completion of parallel tasks while preserving deterministic result ordering
- Added optional lightweight performance profiling:
    - `AlignerConfig(profile_performance=True)`
    - timings exposed in `AlignerResult.metadata["performance"]`
- Geometry robustness and speed improvements:
    - optimized fast-path behavior in `safe_unary_union`, `safe_intersection`, and `safe_difference`
    - corrected length-difference metric conditions
- Predictor fix:
    - empty resulting geometries are no longer retained as predictions
- GRB compatibility:
    - added fallback enum values for `WBN` and `WGO`
- Documentation updates:
    - updated release documentation and parameter guide with current behavior and performance notes
- Closed tickets in GitHub milestone `0.16.0`:
    - [#148] research: is it possible to "calculate" the formula when processing, instead of afterwards?
    - [#186] check consistancy in the logging
    - [#187] stability of the API
    - [#188] augment the test-coverage
    - [#189] full api-documentation
    - [#190] implementation of brdr-provenance
    - [#218] add python 3.13 (and 3.14) support --> follow up needed
    - [#221] process_by_network: improve predictions when no "fully stable" points are found
    - [#237] optimize predictor-logic
    - [#238] refactoring possibilities
    - [#241] implement loader for other country(fe BAG-data?)
    - [#242] review the attributes "brdr_diff_index" and "brdr_diff_index_percentage"
    - [#243] create generic reference loaders: WFSReferenceLoader and FeatureAPIReferenceLoader
    - [#248] CRS-handling: transforming syntax
    - [#250] Naming public facing functions
    - [#252] process_by_network - bug
    - [#253] refactoring of the input/output to Featureclass
    - [#254] refactor: create wrapped AlignerResultClass
    - [#255] make ENUM from remarks
    - [#256] clean up all TODO from code
    - [#257] Check Enum names
    - [#277] area_limit: processConfig or Aligner-attribute?
    - [#279] Aligner evaluate: (check input params; switch to dict instad of list of IDs?
    - [#282] adding worker (parallel execution) to predict()
    - [#283] decide what to return when presresult is empty
    - [#284] removing TODOs in code
    - [#288] metadata: get source-information implemented into Loaders
    - [#289] Observation: adding DE-9IM intersection matrix in compare_to_reference() and metadata
    - [#291] evaluate(): reverse function metadata-observations to brdr_observations
    - [#293] multi-threadinf for on-the-fly loaders?
    - [#302] networkprocessor: research these cases
    - [#311] metadata (observations) has to be impoved for points and lines
    - [#333] remove empty geometries from predictions?

# 0.17.0

- Added `processing_area` behavior across processors
- Added DirectedNetworkGeometryProcessor
- Enum and remark updates:
    - renamed `INVALID_PRERESULT_ORIGINAL_RETURNED` to `INVALID_EMPTY_RETURNED`
    - removed unused `ProcessRemark` values and aligned usage with code paths
- Documentation updates:
    - synchronized `Q&A` and reference docs with current empty/original return behavior
    - updated processor and config reference pages
    - removed outdated/duplicate metrics explanation section in docs
- Closed tickets in GitHub milestone `0.17.0`:
    - [#343] NetworkGeometryProcessor: when reconstructing polygon, check that main part of polygon is in result
    - [#327] New processor based on linear referencing? (research)
    - [#303] create Loader for administrative areas
    - [#348] refactoring of metadata-decorator to descriptor module

# 0.17.1

- Fixed mock-test
- Updated dependencies

# 0.17.2

- Fix for version number

# 0.17.3

- Fixed mock-test

# 0.18.0
! Not Backwards compatible !
- ! No default CRS anymore: `Aligner(crs=...)` is required, so the CRS is always a
  conscious choice (e.g. `"EPSG:3812"` Belgian Lambert 2008 or `"EPSG:31370"`
  Belgian Lambert72). The same holds for the generic entry points:
  `brdr.ops.run_alignment/run_prediction/run_evaluation`, the CLI `--crs`
  option of `align`/`predict`/`evaluate`, the MCP tools
  `align_geometry`/`predict_alignment`/`evaluate_alignment`,
  `brdr.utils.get_collection_by_partition` and `brdr.viz.export_to_geopackage`.
  `brdr.constants.DEFAULT_CRS` is removed. brdr never reprojects.
- GRB/Belgium-specific code keeps a default, now `EPSG:3812` (Belgian Lambert
  2008, the upcoming standard in Flanders) instead of `EPSG:31370`:
  `GRB_DEFAULT_CRS` (`brdr.be.grb.constants`, used by the GRB helpers,
  `update_featurecollection_to_actual_grb`, `run_grb_actualisation`, CLI
  `actualize-grb`, MCP `actualize_grb`) and `BE_DEFAULT_CRS`
  (`brdr.be.constants`, used by `OnroerendErfgoedLoader`). Pass
  `crs="EPSG:31370"` there for Lambert72 data.
- Fixed `ProcessorConfig` docstring defaults for `angle_threshold_degrees`
  (120.0) and `max_anchor_distance` (100.0).
- Loading data with duplicate feature ids now raises a `ValueError` when the
  geometries differ, instead of silently keeping the last feature (e.g. when
  re-loading an export with several relevant distances per id). Identical
  duplicates are still loaded once.
- `OnroerendErfgoedLoader(crs=None)` (new default) takes the CRS of the Aligner
  that loads it; an explicit `crs` that differs from the Aligner's raises a
  `ValueError`. Called directly via `load_data()` it falls back to `EPSG:3812`.
- `Aligner.load_thematic_data` always marks the data as thematic
  (`is_reference=False`), like `load_reference_data` always marks it as
  reference. Passing `is_reference=True` to a thematic loader no longer changes
  the id field name.
- `GeoDataFrameLoader` and `GeoJsonLoader` take their input as `data=`; `_input=`
  still works but is deprecated (DeprecationWarning).
- Performance: the Dieussaert/Aligner processor now works with a *local*
  reference union (only the reference features near each thematic geometry)
  instead of the union of the complete reference layer, computed once per
  feature and reused for all relevant distances. The reference preselection
  runs in the worker threads, and linear reference elements are only
  preselected (from the candidates) for processors that use them. On the
  Leuven test set (200 parcels, 48k reference parcels) `process` is 11-21x and
  `predict` 6x faster, with identical results (SNAP_PREFER_VERTICES can differ
  marginally through vertex-order tie-breaking).
- Performance: the Snap and Network processors (and line alignment via the
  Aligner processor) use the same local (polygonal) reference union, and the
  Network processor builds its reference network from the nearby reference
  features instead of from the complete reference layer. Network/line
  alignment is 3.6-5.6x faster, Snap ~1.25x (dominated by the snapping itself).
  New helpers on `BaseProcessor`: `local_reference_union`,
  `local_polygonal_reference_union`, `reference_elements_for_ids`,
  `uses_reference_elements` and `preselect_reference_union`;
  `AlignerFeatureCollection.has_polygons`.
- Performance: geometry validity is no longer re-checked and repaired over and
  over. `brdr.geometry_utils` keeps a per-object validity cache
  (`is_valid_cached`), marks GEOS overlay results and `make_valid` output as
  valid, and replaces the unconditional `make_valid` calls by `ensure_valid`
  (repair only when invalid). Invalid intermediate geometries are still
  repaired before every overlay (with the existing buffer fallback on a
  `GEOSException`), and every output geometry gets a real, uncached validity
  check (`ensure_valid_output`), so results are always valid.
- The lazily built structures of `AlignerFeatureCollection` (`union`, `tree`,
  `items`, `elements`, `reference_lookup`, `has_polygons`) are now thread-safe:
  when worker threads hit them simultaneously they are built once instead of
  once per thread (double-checked locking, one lock per structure). The
  collection stays picklable/copyable.
- Performance (loading): `Loader.load_data` validates/repairs geometries in
  batch (`brdr.geometry_utils.normalize_geometries`): valid 2D geometries are
  checked with a few vectorized calls, only the others go through the
  per-feature repair (same results, warnings and errors).
  `AlignerFeatureCollection.from_geodataframe` (GeoDataFrameLoader) no longer
  uses `iterrows()`; property values are now plain Python values.
- Performance (large thematic features, Dieussaert/Aligner processor):
  - the local reference union is built only from the reference features near
    the outer band of the geometry (the inner part is kept as is); EXCLUDE,
    which also uses the inside, keeps the full local union;
  - the parts of a MultiPolygon (`multi_as_single_modus`) each get their own
    reference candidates and local union instead of those of the whole
    geometry;
  - reference features are intersected with the local piece of the outer and
    inner geometry (`brdr.geometry_utils.LocalClipper`, identical result)
    instead of the whole geometry, which kept this loop quadratic in the
    geometry size.
- Open-domain snapping (SNAP_PREFER_* / SNAP_NO_PREFERENCE / SNAP_ONLY_VERTICES,
  and the virtual reference of SNAP_ALL_SIDE) normalizes the snap reference
  first, so equidistant snap candidates are chosen deterministically
  (independent of how the reference union was built, or of the platform's
  GEOS version). In such tie cases results can differ marginally from earlier
  versions.
- Predictions for lines: new `DiffMetric.LINE_CHANGE_BETWEEN_DISTANCES`, the
  default stability measure for lines in `predict`/`evaluate`. It compares the
  results of the relevant distances with each other (each result with the
  start of the current plateau; length lying more than the new
  `AlignerConfig.line_stability_tolerance`, default 0.5 m, away) instead of
  each result with the original within 1 cm, which saturated and
  jumped, and broke plateaus on the small per-distance variations of the
  network processor. One-off outliers (a single distance whose result
  deviates while the next one is back on the plateau, e.g. a fallback to the
  input line) do not break a plateau, but are themselves marked as not stable
  (`brdr_stability = False`). Lines now give fewer, longer plateaus with distinct
  candidates and higher prediction scores. An explicitly configured length
  metric is still respected for lines (before, lines were always forced to
  `LENGTH_ADDED_AND_REMOVED`).
- `predict` and `Aligner.get_difference_metrics_for_thematic_data` only build
  the union of the complete reference layer for `DiffMetric.REFERENCE_USAGE`.
- A feature whose processing fails (e.g. larger than `area_limit`) is now
  handled the same with and without threads: a warning and a `None` result.
  Before, a threaded run (the default) stopped with the error. `predict` skips
  such a feature and `evaluate` returns it with
  `Evaluation.TO_CHECK_NO_PREDICTION` (both used to crash on it).
- `Aligner.get_difference_metrics_for_thematic_data` works on the features in
  `dict_processresults` (it raised a `KeyError` when they were only part of
  the thematic data) and defaults to the aligner's `diff_metric`.
- `update_featurecollection_to_actual_grb` (`actualize-grb`): the GRB change
  window no longer depends on the feature order. When any feature has no
  usable `last_version_date`, all features are re-evaluated; otherwise the
  changes since the earliest date are checked.
- `AlignerResult.export(crs=...)` raises a `ValueError` for file formats,
  where it was silently ignored (it only reprojects `format="gdf"`).
  `to_gdf` also accepts `include_metadata`, like the other exports.
- `write_featurecollection_to_geopackage` (and GeoPackage output of the CLI)
  writes an empty FeatureCollection, e.g. a GRB update without changes, as an
  empty layer with a geometry column and CRS; depending on the geopandas
  version this used to fail.
- A missing feature identifier (`id_property` not in the data) raises
  `brdr.utils.MissingIdError`, a subclass of both `KeyError` (as before) and
  `ValueError`, so the CLI reports it as a short error message.
- `GeoDataFrameLoader` raises a clear `ValueError` when `id_property` is
  missing. `DictLoader` no longer shares mutable default arguments between
  instances. `BRKLoader` stores its URL as `source_url` in the metadata, like
  the other loaders.
- Docstrings corrected: `partition` is a grid cell size in meters (not a
  number of features), `area_limit`, `correction_distance`, `diff_metric`
  (which metric applies to lines and points), `max_workers` (-1 is serial),
  `line_stability_tolerance` and `DiffMetric.LINE_CHANGE_BETWEEN_DISTANCES`
  (compared with the start of the stable stretch).
- Removed dead code: `brdr.utils.determine_stability2`,
  `GeoDataFrameLoader._load_geodataframe`, an unused processor dispatch
  branch and commented-out code in `brdr.graph_utils`.
- ! Removed unused functions from `brdr.graph_utils`:
  `prune_graph_for_input_geometry`, `find_best_path_in_network_k`,
  `find_best_path_in_network_weighted`,
  `find_best_path_in_network_branch_and_bound`,
  `bridge_with_straight_line` and `clean_pseudo_nodes_by_snap_strategy`;
  and `shortest_simple_paths` from `brdr.graph_backend`.
- Performance: the Anchor processor routes over the reference network within
  `relevant_distance * buffer_multiplication_factor + max_outer_buffer` of
  the geometry (the network the Aligner preselects for the largest relevant
  distance) and uses a local reference union, instead of the complete
  reference layer. With a single relevant distance this can change a route
  that used to make a detour over far-away reference lines; with several
  distances the routing network is unchanged.
- `processing_area` (process/predict/evaluate): the part inside the area now matches what
  a full run gives there, and the part outside stays untouched. Without a
  `processing_area` nothing changes.
  - Reference polygons that cross the area boundary are now taken whole into
    the work area. Before, the processor only saw the part of such a parcel up
    to the artificial cut line, which could flip the decision for the whole
    parcel; polygon results inside the area deviated from a full run by up
    to tens of m².
  - Lines are reconnected at the area boundary. The aligned inside part is
    joined to the original outside part: endpoints closer than
    `correction_distance` are moved together, otherwise a connector segment
    is added. Before, lines almost always came back broken at the boundary.
    Aligned fragments that run from area boundary to area boundary without
    connecting to the original line are dropped.
  - With a `processing_area`, `predict` no longer skips features through the
    "unchanged at the largest distance" preselection, which looked at the
    whole geometry instead of the area.
  - The union of the complete reference layer is no longer computed for this
    (it was unused).
- Added `brdr.ops` and `brdr.config_schema`: a thin operations layer on top of
  `Aligner` (string-based thematic/reference source resolution, YAML-friendly
  `ProcessorConfig`/`AlignerConfig` (de)serialization) meant to be shared by
  user-facing tools instead of each reimplementing the alignment/evaluation
  logic.
- Added an optional `brdr` CLI (`pip install brdr[cli]`), with `brdr align`,
  `brdr evaluate`, `brdr sources`, `brdr config init` and `brdr config show`.
  Errors a user can cause (bad input, a missing file, a failing web service)
  are reported as a short message instead of a traceback.
- Closed a brdrQ-vs-CLI capability gap found by auditing the `brdrQ` QGIS plugin:
  added `brdr predict` (`Aligner.predict`) and `brdr actualize-grb`
  (`update_featurecollection_to_actual_grb`); added `--processor`,
  `--thematic-ids` (align/predict/evaluate) and `--prediction-strategy`
  (evaluate/actualize-grb); added `grb-fiscal:`, `be-cadastral`, `nl-brk:` and
  `osm:` as `--reference` prefixes alongside the existing `geojson:`/`grb:`.
- Added an optional `brdr-mcp` MCP (Model Context Protocol) server
  (`pip install brdr[mcp]`), exposing `align_geometry`, `predict_alignment`,
  `evaluate_alignment`, `actualize_grb`, `list_reference_sources`,
  `list_processors` and `describe_config` as tools for Claude Desktop/Code or
  any other MCP client -- built on the same `brdr.ops` operations layer as
  the CLI, so behavior matches exactly. `resolve_thematic_loader`/
  `resolve_reference_loader` in `brdr.ops` now also accept an inline GeoJSON
  `FeatureCollection` object directly, not just a file path/URL/prefixed
  string spec. Every tool parameter has a description in the JSON schema, and
  parameters with a fixed set of values are enums. See `docs/mcp.qmd`.
- CLI and MCP output options: `align`/`predict`/`evaluate` keep the original
  thematic attributes (`--no-attributes` / `attributes=false` to leave them
  out) and can add the alignment metadata (`--metadata` / `metadata=true`).
  `predict` exports only the stable candidates by default (`--result-type
  processresults` / `result_type="processresults"` for every distance);
  `align` always exports the results of every distance. The summary also
  counts the results and, for `evaluate`, the `Evaluation` labels. MCP
  `actualize_grb` accepts `max_workers`.
- Config files and `processor_config`/`aligner_config` overrides reject
  unknown fields and sections (e.g. a typo) with an error listing the valid
  ones, instead of silently ignoring them. `brdr config show` prints enum
  defaults by name.
- Added two Claude Code skills (`.claude/skills/brdr-usage/SKILL.md`,
  `.claude/skills/brdr-mcp-ops/SKILL.md`) that ship with this repo: the
  first steers Claude toward the right loader/processor/operation/config and
  the current (non-deprecated) export API when writing `brdr` code; the
  second explains how to operate the `brdr-mcp` tools and when to fall back
  to Python/the CLI instead.
- Added a dedicated `docs/prediction-and-evaluation.qmd` guide explaining
  `brdr`'s stability-detection mechanism behind `predict(...)`/`evaluate(...)`
  (one of its core strengths, previously under-documented), with a verified
  runnable example and `Evaluation`-label reference table; cross-linked
  prominently from the homepage, Getting Started, How-to, the Parameter
  Guide, README, and the `brdr-usage` skill.
- Added Python 3.15 support (classifiers, hatch test matrix, CI full suite)
  and dropped Python 3.10, which is end-of-life (`requires-python >= 3.11`).
- Fixed `TypeError: Object of type Timestamp is not JSON serializable` when
  GML/WFS responses contain date fields (e.g. `LastUpdDTS`) with newer
  pyogrio/pandas versions: GeoDataFrame-to-GeoJSON conversion now goes
  through `geometry_utils.geodataframe_to_geojson`, which writes ISO 8601
  strings.
- Graph backend (`brdr.graph_backend`): `rustworkx` is now optional.
  - New default `network_graph_backend="auto"`: uses `rustworkx` when it is
    installed and falls back to `networkx` otherwise (e.g. WebAssembly/Pyodide,
    where the dependency is skipped via `sys_platform != 'emscripten'`). An
    explicit `"rustworkx"` that is not installed falls back with one warning
    instead of raising `ImportError`. The never-implemented `"igraph"` option
    was removed.
  - Both backends now return the same results (NetworkX semantics): fixed
    `source == target` (rustworkx raised `NoPath`), missing source node in
    `single_source_dijkstra_path_length`, the off-by-one `cutoff` of
    `all_simple_paths` (now always the lazy NetworkX generator, avoiding an
    eager, exponential enumeration with `cutoff=1000`), weight functions
    returning `None`, and the direction of travel passed to weight functions on
    undirected graphs. `has_path` returns `False` for missing nodes on both.
  - `shortest_path_length` on rustworkx stops at the target instead of
    computing distances to the whole graph (local queries were up to ~200x
    slower than NetworkX).
  - Subgraph views no longer answer from a stale rustworkx cache after their
    base graph changed; graphs can be pickled/deep-copied again.
  - CI job `without-rustworkx` runs the tests with the fallback.
- Fixed WFS bounding-box filtering (e.g. `OnroerendErfgoedLoader`, the
  Belgian cadastral WFS loader): the bbox was sent as OGC API Features
  `bbox`/`bbox-crs`, which WFS servers ignore, so loaders returned no
  features or downloaded far too much. WFS requests now use
  `BBOX=minx,miny,maxx,maxy,<crs>`.
- Export API (`AlignerResult` / `AlignerFeatureCollection`):
  - **Changed:** `AlignerResult.to_geojson()` (and `to_geojson_file()`,
    `export(format="geojson")`) now always returns/writes **one** GeoJSON
    FeatureCollection. In 0.17.4 the default `profile="full"` returned a dict
    with one FeatureCollection per result geometry, so `to_geojson_file()`
    wrote invalid GeoJSON. Use the new `geometry=` argument to pick
    `result` (default), `result_diff`, `result_diff_plus`, `result_diff_min`,
    `result_relevant_intersection` or `result_relevant_diff`.
  - Fixed `to_geojson(profile="analysis")` crashing on the extra geometry
    columns, and Parquet export of the `full`/`analysis` profiles (extra
    geometry columns are now written as GeoParquet geometry columns).
  - New optional extra `brdr[parquet]` (pyarrow); `to_parquet` raises a clear
    error explaining how to install it.
  - `fields=` also accepts the flattened `to_gdf` names (`properties__...`).
  - `AlignerFeatureCollection.to_geojson_dict(include_geometry=False)` now
    returns valid GeoJSON features (with a `null` geometry).
  - **Deprecated** (emit `DeprecationWarning`, still work):
    `AlignerResult.get_results_as_geojson`, `get_results_as_geodataframe`,
    `save_results`, `AlignerFeatureCollection.to_geojson`,
    `to_geodataframe`. See the replacement table in `docs/export-guide.qmd`.
  - The CLI, MCP server, `brdr.ops`, `update_featurecollection_to_actual_grb`,
    all examples and the docs now use the new export API.

# 0.19.0

### Fixes

- **Crash with threads** (`max_workers` other than -1, seen in QGIS): no
  shared geometry is prepared in place anymore; the Topology cache, the HTTP
  session and the feedback object (e.g. QGIS `QgsProcessingFeedback`, now
  only called from the calling thread) are thread-safe. Threaded results
  equal serial results for every processor.
- **TopologyProcessor:** an arc used in reverse (TopoJSON `~index`) was
  looked up as `abs(index)`, giving broken results and gaps or overlaps with
  neighbours; an arc processed to an empty geometry no longer fails.
- **processing_area:** polygons with a narrow spike no longer give an empty
  or mixed result; the seam between the aligned part and the unchanged part
  is cleaned like the post-processing (holes and slivers narrower than
  `correction_distance`), and the original part outside the area is always
  kept whole. A line running along the area boundary is processed there
  too, short leftovers of the clipping are dropped.
- **Snap:** between two snapped vertices on a closed reference border, the
  shorter way round the border is used again.
- **GRB actualisation** (`update_featurecollection_to_actual_grb`, CLI
  `actualize-grb`, MCP `actualize_grb`) accepts a processor and its config
  instead of always using the default.
- **Downloads:** a page that cannot be retrieved raises a `RuntimeError`
  instead of returning an incomplete reference layer; fixed a crash in
  cursor-based pagination without a session.
- **Logging:** brdr no longer writes to stdout at import (it corrupted the
  MCP JSON-RPC stream) and no longer configures the root logger; every
  module logs through a child of the `BRDR` logger
  (`brdr.logger.configure_console_logging` to show messages).
- **Exports:** `brdr_metadata` is written as one JSON column in tabular
  exports (so `evaluate` can read it back); exporting an `evaluate` result
  with a distance without result no longer fails; WKT is written at full
  precision.
- Smaller fixes: `relevant_distances` are validated (finite, >= 0, sorted,
  unique); a configuration that can never work raises the new
  `brdr.errors.BrdrConfigError`; `OpenDomainStrategy` is a `str` enum; GRB
  date defaults are taken at call time instead of import time.

### Behaviour changes

- **Snap:** the point where a segment enters the tolerance zone always
  snaps (margin 0.01 mm); borderline cases can differ from 0.18.
- **Anchor / Directed Anchor:** paths between anchors are searched in a
  corridor around the stretch (50 shortest paths) instead of all simple
  paths: no more long detours, and minutes per feature become seconds.
- **`brdr_metadata` for lines and points:** area observations are only
  written where the overlap is an area; read the length/count fields
  instead.

### Performance

Identical results unless stated (A/B tested).

- Export (GeoJSON, GeoPackage) about 4x faster, as before 0.18.0.
- Snap about 3-8x faster; Network and Directed Network about 2-3x faster
  (results may differ by at most 3e-10 m); Topology 6-10x faster on
  dissolving; Dieussaert about 12% faster for polygons; finding the longest
  path in looped lines (Snap) from minutes to seconds with rustworkx;
  `DiffMetric.REFERENCE_USAGE` up to 8x faster; caching of the equality
  check in the post-processing (1-6%).
- `predict`/`evaluate` with Dieussaert (and the default processor for
  polygons) about 2x faster: the decision per reference polygon is
  determined for every relevant distance first, and the result is computed
  once per stretch of distances with the same fixed decisions
  (`AlignerConfig.reuse_equal_results`, on by default; new processor hooks
  `plan_distance_groups` and `derive_process_result`). Same predictions
  (A/B on `examples/input/dossiers.geojson` and Leuven data); results equal
  up to 1e-9 m², some with another vertex order.

### Structure and API

- `brdr/processor.py` is now the package `brdr/processor/` (one module per
  processor family) and `brdr/utils.py` the package `brdr/utils/`; all
  public imports keep working. `AlignerResult` moved to `brdr/result.py`
  (still importable from `brdr.aligner`). Code that patches private helpers
  with `unittest.mock` must target the submodule.
- `BaseProcessor.process` is a template that handles validation and
  `processing_area`; new processors only implement `_process_core`.
- Processors receive the preselected references as one
  `brdr.typings.ReferenceContext` (`reference_context=`); the separate
  `reference_*_candidates` arguments are deprecated.
- New base class `brdr.loader.ExtentReferenceLoader` for the loaders that
  download references around the thematic data.
- Deprecations name their removal version; the schedule is kept in
  `brdr.utils.common.DEPRECATIONS`:

  | deprecated | since | removed in |
  |---|---|---|
  | `brdr.aligner._get_metadata_observations_from_process_result()`, `_reverse_metadata_observations_to_brdr_observation()` | 0.17.1 | 0.20.0 |
  | `AlignerFeatureCollection.to_geojson()`, `.to_geodataframe()` | 0.18.0 | 0.20.0 |
  | `AlignerResult.get_results_as_geojson()`, `.get_results_as_geodataframe()`, `.save_results()` | 0.18.0 | 0.20.0 |
  | loader argument `_input=` | 0.18.0 | 0.20.0 |
  | processor arguments `reference_candidates=`, `reference_elements_candidates=`, `reference_union_candidates=` | 0.19.0 | 0.20.0 |

- `ProcessorConfig` stays one flat config, but the registry now records which fields each
  processor reads ([#505](https://github.com/OnroerendErfgoed/brdr/issues/505), part 4a;
  the nested per-processor configs of 4b are not done): `ProcessorSpec.config_fields`,
  `SHARED_CONFIG_FIELDS`, `config_field_owners()` and a `config_fields=` argument of
  `register_processor`. `tests/test_processor_config_fields.py` reads the processor modules
  with `ast`, so a new `config.<field>` read that is not declared fails. Nothing changes in
  the behaviour of the processors, and a field a processor does not read is still ignored
  without warning. `brdr config init` groups the processor fields by the processors that
  read them (comments only: the fields, defaults and YAML schema are unchanged).

### Docs and tooling

- The processor guide is rewritten: per processor its use cases, how it
  works, relative speed, pros, cons and risks.
- ruff replaces flake8; the optional extras are installed for `hatch test`.

# 0.20.0

### Behaviour changes

- Loading geometries with Z and/or M values logs one warning per load (not
  one per feature) stating that these values are dropped; output geometries
  are always 2D. M-only geometries (e.g. `POLYGON M`, `LINESTRING M`) are now
  normalised to 2D too: before, only Z was dropped and M values passed
  through unchanged. Results for 2D input are unchanged
  ([#213](https://github.com/OnroerendErfgoed/brdr/issues/213)).
- Load-time warnings (Z/M values dropped, geometries repaired, fixed
  precision dropped, invalid GeoJSON geometries, the experimental GRB
  specific-date loader) now go to the Aligner's feedback object when the
  data is loaded with `Aligner.load_thematic_data` / `load_reference_data`
  and the Aligner has one, like the Aligner's other messages (in brdrQ: the
  Processing log); the Z/M warning still comes once per load. Without a
  feedback object they go to the "BRDR" logger as before
  ([#393](https://github.com/OnroerendErfgoed/brdr/issues/393)).
- Exports (`AlignerResult` and `AlignerFeatureCollection` `to_gdf`,
  `to_geojson*`, `to_parquet`, `to_gpkg`, and
  `write_featurecollection_to_geojson` / `_geopackage`,
  `get_geojsons_from_process_results`,
  `get_geodataframe_from_process_results`) log one warning per export when
  input geometries carry Z and/or M values, which they drop. This concerns
  geometries that did not go through a loader, e.g. results built or changed
  by hand ([#394](https://github.com/OnroerendErfgoed/brdr/issues/394)).
- All JSON exports serialize attribute values with one set of rules
  ([#114](https://github.com/OnroerendErfgoed/brdr/issues/114)), see
  "Attribute values in JSON" in the export guide. Changes for existing output:
  NaN, infinity, `NaT` and `pandas.NA` are written as `null` instead of the
  invalid `NaN` token or the string `"NaT"`; values of unknown types (e.g. Qt
  types, `bytes`) are written as `str(value)` with one warning per attribute
  name and type instead of raising `TypeError`; `UUID`, `Enum`, `set`,
  `time`, numpy scalars and `numpy.datetime64` are now supported everywhere;
  `AlignerFeatureCollection.to_geojson_dict(include_geometry=False)` writes
  datetimes as ISO 8601 strings instead of epoch milliseconds. Datetimes are
  written as received: naive stays naive, an aware value keeps its offset.
  `brdr.utils.features.geojson_serializor` stays available as an alias of
  the new `brdr.utils.serialization.json_default` (it no longer raises
  `TypeError`).
- Timestamps that brdr creates itself are timezone-aware: local time of the
  machine running brdr with its UTC offset. The `result_time` of the
  provenance metadata (`actuation` and every observation, with
  `log_metadata=True`) changes from a local time without offset
  (`2026-02-04T15:54:39`, the `%z` of the old format was empty) to ISO 8601
  with an explicit offset (`2026-02-04T15:54:39+01:00`). Consumers that parse
  it with `datetime.fromisoformat` get an aware datetime; old offset-less
  values remain readable. Date-only values (`alignment_date`, `version_date`,
  `DATE_FORMAT`) are unchanged. New helper `brdr.utils.common.local_timestamp()`
  ([#396](https://github.com/OnroerendErfgoed/brdr/issues/396)).
- `DieussaertGeometryProcessor` keeps the input border where it lies farther
  than `relevant_distance` from every reference border
  ([#292](https://github.com/OnroerendErfgoed/brdr/issues/292)). There is no
  reference border to align to there, but the negative/positive buffers of
  the partial decision (and the full inclusion or exclusion of a reference)
  moved such borders deep inside a reference parcel: sharp notches were
  filled or cut and thin spikes removed. Per reference, the input is now
  restored in the part of the reference farther than `relevant_distance` from
  its border and from the borders of other (overlapping) references inside
  it; differences narrower than `correction_distance` are left to the
  post-processing. Results only change where the old result moved the input
  border deep inside a reference; the post-processing still closes holes and
  gaps narrower than the relevant distance, as before. The reuse of equal
  results (`plan_distance_groups`) treats such distances as not reusable.

- `BeCadastralParcelLoader` (`be-cadastral` in the CLI/MCP) uses the new
  FOD Financiën host `eservices.minfin.fgov.be` (the old `ccff02` host only
  redirects there) and reports an unavailable service clearly
  ([#372](https://github.com/OnroerendErfgoed/brdr/issues/372)): it first
  checks that the service answers (connect timeout 10 s, no retries) and
  raises the new `brdr.utils.http.ReferenceServiceUnavailableError` (a
  `ConnectionError`) whose message says the reference data could not be
  loaded because the data source endpoint is unavailable, and names the
  endpoint. Before, users got a bare `requests` error (`ConnectionError`,
  `ReadTimeout`, `HTTPError` or a `JSONDecodeError` "Expecting value") that
  did not name the source, and an unreachable service took 60 s or more per
  request (WFS: up to 4 attempts) before failing. ArcGIS error objects
  returned with HTTP 200 now also raise this error instead of being read as
  an empty page.
- `TopologyProcessor`: when an arc has no usable aligned line (empty, or not
  a line) and keeps its original geometry, the result now gets the new remark
  `ProcessRemark.TOPOLOGY_ARC_ORIGINAL_RETURNED` (before: only a log
  warning). Tests for an arc aligned to a MultiLineString (only the longest
  line is used, neighbours stay gap/overlap-free), an overshooting shared arc
  and junction nodes far from the reference junction
  ([#204](https://github.com/OnroerendErfgoed/brdr/issues/204)).
- `predict()` no longer presents a trivial stable stretch at the start of the
  series (a zero-streak that only spans the first step, e.g. 0.0-0.1) as a
  prediction when the geometry keeps changing afterwards and no other stable
  stretch exists. Such an rd=0 result was marked `PREDICTION_UNIQUE`, so a
  changing feature was reported as unchanged (`NOT_CHANGED` in brdrQ). The
  feature now has no prediction and rd=0 is not flagged stable
  ([#374](https://github.com/OnroerendErfgoed/brdr/issues/374)).
- New remark `ProcessRemark.OD_EXCLUDED_OUTSIDE_REFERENCE`: with
  `od_strategy=EXCLUDE`, the Network processor now reports in `brdr_remark`
  when a point, line or part of it outside the reference polygons is dropped.
  The result stays as before (empty when nothing is left), but a point that is
  excluded entirely no longer carries the misleading
  `INVALID_EMPTY_RETURNED` ([#442](https://github.com/OnroerendErfgoed/brdr/issues/442)).
- New remark `ProcessRemark.TOPOLOGY_ARC_REVERTED_TO_KEEP_TOPOLOGY`: the Topology
  processor set `TOPOLOGY_ARC_ORIGINAL_RETURNED` ("could not be aligned") also for
  an arc that was aligned but returned to its original geometry by
  `_resolve_crossing_arcs` or `_resolve_overlaps` to keep the topology valid.
  That case now has its own remark; `TOPOLOGY_ARC_ORIGINAL_RETURNED` is kept for
  arcs that really have no usable aligned line
  ([#472](https://github.com/OnroerendErfgoed/brdr/issues/472)).

- `AlignerGeometryProcessor` no longer swallows a `BrdrConfigError` of the
  Dieussaert processor: it propagates and `Aligner.process` stops, as for
  Dieussaert alone. The designed fallback to Network for a non-polygon
  reference stays (the error is now the subclass `BrdrReferenceTypeError`). A
  polygon that falls back to Network after another `ValueError` of Dieussaert
  gets the new remark `ProcessRemark.DIEUSSAERT_FALLBACK_NETWORK`
  ([#467](https://github.com/OnroerendErfgoed/brdr/issues/467)).
- **Anchor:** the processor reports two situations with a `ProcessRemark`
  instead of staying silent ([#473](https://github.com/OnroerendErfgoed/brdr/issues/473)).
  `ANCHOR_UNMATCHED_ORIGINAL_KEPT` (new): at least one anchor of a line had no
  reference vertex within the relevant distance, so its original point stays in
  the result. `NO_DIRECTED_PATH_ORIGINAL_RETURNED`: `DirectedAnchorGeometryProcessor`
  found no directed path between two matched anchors and returned the line
  unchanged. Routing and geometries are unchanged.
- `SnapGeometryProcessor`: interior rings (holes) are now snapped to the reference with the relevant distance, like the exterior and like Dieussaert does; before, a hole was kept as drawn. Repeated vertices are removed from snapped lines (as already for polygons), and the clean-up of a snapped polygon uses `AlignerConfig.correction_distance` instead of a fixed 0.01 m. `snap_geometry_to_reference` got a `correction_distance` parameter (default 0.01, so direct callers are unchanged; polygons with holes now keep their holes snapped instead of dropped) ([#468](https://github.com/OnroerendErfgoed/brdr/issues/468)).

### Fixes

- `AlignerFeatureCollection.to_geojson_file()` and
  `AlignerResult.to_geojson_file(add_original_attributes=True)` no longer
  raise `TypeError` for date, datetime, `pandas.Timestamp`, numpy or
  `Decimal` attributes: they passed no serializer to `json.dump`
  ([#114](https://github.com/OnroerendErfgoed/brdr/issues/114)).
- `multilinestring_multipoint_from_reference_intersection` (network
  processor) no longer silently ignores unexpected members of a
  `GeometryCollection` ([#384](https://github.com/OnroerendErfgoed/brdr/issues/384)):
  nested (and empty) collections are flattened recursively instead of being
  dropped, and any other unknown type now raises the `TypeError` that was
  built but never raised. The duplicate implementation in `brdr.graph_utils`
  is replaced by an import of the one in `brdr.geometry_utils`. Processing
  results are unchanged: the network processor only passes flattened
  intersections.
- `to_multi` no longer drops members of nested `GeometryCollection`s
  ([#392](https://github.com/OnroerendErfgoed/brdr/issues/392)): nested
  collections are flattened recursively, and with a `geomtype` multi-part
  members of that type (e.g. a `MultiLineString` inside a collection for
  `'LineString'`) are kept too. The docstring documents the behaviour for
  mixed-type input. Processing results are unchanged: an A/B comparison of
  old and new `to_multi` on every call in the test suite found no
  difference; brdr's own callers get flat collections from shapely/GEOS.
- `TopologyProcessor` no longer replaces parts of a closed boundary by
  straight segments between vertices
  ([#402](https://github.com/OnroerendErfgoed/brdr/issues/402)). For a
  closed line (a closed TopoJSON arc: a single feature, an isolated feature
  or a hole), `NetworkGeometryProcessor` returns its aligned path as a
  `LinearRing`, and post-processing sent that ring into the polygon branch,
  which gave back roughly the original line. A `LinearRing` pre-result is now
  post-processed as a line. This also fixes closed `LineString` features
  aligned with `NetworkGeometryProcessor` directly; open lines and polygons
  are unchanged. In a synthetic test with 40 single parcels (relevant
  distance 2 m), Topology and Network results now match for 40 of 40 (before:
  0 of 40).
- Threaded `process()` / `predict()` no longer crash (access violation) or
  silently return wrong results ("error: empty geometry returned",
  `TopologyException`, "Scale factor must be non-zero") when the input
  geometries have a fixed precision model, e.g. from `shapely.set_precision`
  ([#407](https://github.com/OnroerendErfgoed/brdr/issues/407)). Such a
  geometry belongs to its own GEOS geometry factory, as does every geometry
  GEOS derives from it, and GEOS counts the geometries of a factory with a
  counter that is not thread-safe: the worker threads, which share the
  reference geometries, deleted the factory while it was still in use. The
  loaders (and the `processing_area` of `process()`) now convert geometries
  with a fixed precision model to floating precision with the same
  coordinates (new helper `brdr.geometry_utils.drop_fixed_precision`; one
  INFO message per load). Results for such input can differ slightly from
  serial results of 0.19 (GEOS no longer rounds overlay results to the
  grid), but threaded and serial results are now identical. Input with
  floating precision (GeoJSON, WFS, GeoPackage, ...) is unchanged.
- DirectedNetwork processor: an open line no longer gets an empty result
  when the reference has a gap along it
  ([#404](https://github.com/OnroerendErfgoed/brdr/issues/404)). In directed
  mode the routing graph holds only reference and connector edges; the parts
  of the line farther than the relevant distance from the reference (which
  the undirected Network processor routes along) were removed, so where the
  line leaves the reference there was no directed path at all. When no
  directed path exists, the search is now repeated with those parts of the
  line added, in the direction of the line only and not on top of a
  reference line (so oneway restrictions still hold). If there is still no
  path, the original line is returned with the new remark
  `ProcessRemark.NO_DIRECTED_PATH_ORIGINAL_RETURNED`, instead of an empty
  result. Results that had a directed path are unchanged. On the 1.2 km
  benchmark line of #275 (dense 10 m parcel grid), DirectedNetwork at a
  relevant distance of 2 and 5 m now gives the same line as Network.
- Network processor (undirected graph): a line no longer gets an empty result
  (`INVALID_EMPTY_RETURNED`) when no path is found
  ([#419](https://github.com/OnroerendErfgoed/brdr/issues/419)). As for the
  DirectedNetwork processor ([#404]), the original line is returned with the
  new remark `ProcessRemark.NO_NETWORK_PATH_ORIGINAL_RETURNED`. (Bridging the
  reference gaps as in #404 does not apply: the undirected graph already holds
  the parts of the line outside the reference.) The reproduction of the issue
  found no path only at a relevant distance of exactly 2.0, where a reference
  corner lies on the buffer boundary and leaves an isolated end node; that
  node selection is not changed here. Through the Topology processor this
  also reduces gaps next to arcs that could not be aligned. Results that had
  a path are unchanged.
- GRB false-positive analysis (`brdr.be.grb.analysis`,
  `get_false_positive_grb_parcels_dataframe` with `conn_str`): the PostGIS
  query no longer inserts the search geometry and SRID into the SQL text;
  they are passed as query parameters. `tablename` (optionally
  `schema.table`), `ref_id_name` and `geometry_name` must be plain SQL
  identifiers (letters, digits, underscores) and raise a `ValueError`
  otherwise, before any feature is processed. The signature is unchanged.
  ([#401](https://github.com/OnroerendErfgoed/brdr/issues/401))
- `TopologyProcessor`: arcs that meet at a node now end at the same point, and
  aligned arcs no longer produce spikes, `GeometryCollection` results, gaps or
  overlaps between neighbours
  ([#420](https://github.com/OnroerendErfgoed/brdr/issues/420),
  [#421](https://github.com/OnroerendErfgoed/brdr/issues/421)). Every
  topology node gets one aligned position (the nearest reference vertex within
  `relevant_distance`, else the nearest point on a reference boundary, else the
  node itself) and the ends of all arcs are set to it. Zero-width spikes and
  zero-area slivers are removed from polygon results. All arcs are now aligned
  once per set of parameters; a feature that is still invalid or overlaps a
  neighbour gets the arc that moved furthest back to its original geometry
  (remark `TOPOLOGY_ARC_ORIGINAL_RETURNED`). On random jittered 3x3 grids (200
  runs) the runs with a non-Polygon result, gap or overlap went from 182 to 0.

- `fill_and_remove_gaps` (step 5 of the Dieussaert processor and of the
  post-processing) removes an extra part narrower than the relevant distance
  whatever its position in the multipolygon. Before, the first part was never
  removed, so the same island survived or not depending on the order of the
  parts. A geometry whose parts are all narrower is still kept as is
  ([#466](https://github.com/OnroerendErfgoed/brdr/issues/466)).

- `fill_and_remove_gaps` no longer adds the holes of a removed narrow part back
  as stray islands ([#483](https://github.com/OnroerendErfgoed/brdr/issues/483)).

- The Topology arc cache compares the reference data by identity instead of
  `id()`, so a reloaded reference can never return stale arcs
  ([#483](https://github.com/OnroerendErfgoed/brdr/issues/483)).

- `BeCadastralParcelLoader` and `check_be_cadastral_service` only report network
  errors and unusable responses as "service unavailable"; a `ValueError` from
  invalid input or from a bug now surfaces as itself
  ([#483](https://github.com/OnroerendErfgoed/brdr/issues/483)).

### Performance

- Network and DirectedNetwork processors: the path search for open lines no
  longer explodes on long lines in a meshed reference network
  ([#275](https://github.com/OnroerendErfgoed/brdr/issues/275)). Instead of a
  depth-first search over at most 1001 simple paths, the candidate paths are
  tried shortest-first (Yen's algorithm), where "short" means close to the
  thematic line (edge length times distance to the line), only through the
  graph nodes within a corridor around the line, and with a budget of
  shortest-path searches, so a long line only tries its first few (closest)
  candidates. The candidate with the smallest mean vertex distance still
  wins. New `ProcessorConfig` fields: `network_max_paths` (default 50) and
  `network_corridor_factor` (default 2.0, corridor =
  `max(2.0 * relevant_distance, 2 m)`); set both to None for the search of
  0.19. A 1.2 km line on a dense 10 m parcel grid at a relevant distance of
  20 m now aligns in a few seconds (0.19: not finished after 10 minutes) and
  without the "max paths tested" warning.
- Results: closed lines (polygon rings) use a different search and are
  unchanged. In an A/B run over the test suite, the offline examples and 404
  open lines on the Leuven fixture, all results are identical except a tie
  between two mirror-image detours of equal quality (one test input) and
  three lines of 300-600 m, whose new result is shorter (fewer zigzags) with
  a mean vertex distance at most 0.005 m larger.
- The shortest-first search (also used by the Anchor processor) no longer
  computes one path more than `max_paths` it then does not use.
- Network path search, easy long lines
  ([#405](https://github.com/OnroerendErfgoed/brdr/issues/405)): the
  shortest-first search of #275 made long lines with few alternative routes
  about 2x slower than in 0.19 (Leuven lines at a relevant distance of 2-4 m).
  Now (1) when the depth-first search of 0.19 finds all simple paths of the
  corridor within 20 000 steps and there are at most `network_max_paths`
  of them, they are all compared and Yen's algorithm is skipped; (2) Yen's
  algorithm runs on a faster implementation (`brdr.graph_backend`) that
  yields exactly the paths of `networkx.shortest_simple_paths`, in the same
  order, ties included; (3) `total_vertex_distance` computes all vertex
  distances in one vectorised call (same value, bit for bit). Hard cases keep
  the speed-up of #275 and the absence of the "max paths tested" warning. In
  an A/B run, results are identical to the previous search for the whole test
  suite (339 distinct searches) and for all but one of 240 open lines on the
  Leuven fixture; that one is closer to the input line than before (mean
  vertex distance 1.4196 instead of 1.4273 m). The only possible difference is
  that a long line with at most `network_max_paths` paths now compares all of
  them, where the spur-search budget could stop earlier.
- GRB actualisation statistics [#395]: the rows of one feature can have
  different evaluation labels (each prediction is labelled on its own, e.g.
  `to_check_prediction_multi` and `to_check_prediction_multi_full`).
  `summarize_grb_actualisation()['input_evaluations']` now counts such a
  feature under the label of its best row (highest `brdr_prediction_score`,
  first row on a tie) instead of its first row. A feature whose processing
  fails was already kept in the output of
  `update_featurecollection_to_actual_grb` (original geometry, label
  `to_check_no_prediction`) and counted in `input_count`; this is now
  documented and covered by tests.

### Structure and API

- The defaults of `ProcessorConfig` and `AlignerConfig` are pinned by tests,
  including a check that the defaults stated in the docstrings match the
  fields ([#375](https://github.com/OnroerendErfgoed/brdr/issues/375)).
- The low-level snapping helpers in `brdr.graph_utils` and
  `brdr.geometry_utils` default `angle_threshold_degrees` to the shared
  constant `brdr.constants.DEFAULT_ANGLE_THRESHOLD_DEGREES` (120.0, the
  `ProcessorConfig` default) instead of a literal 150.0. Processors always
  pass the config value, so processing results are unchanged; only direct
  calls of these private helpers without `angle_threshold_degrees` and with
  `SnapStrategy.PREFER_ENDS_AND_ANGLES` change.
- The `multi_as_single_modus` docstring states that the Network and
  DirectedNetwork processors always route per part and ignore this flag.
- New `brdr.be.grb.utils.get_available_fiscal_parcel_years()`: the years
  offered by the fiscal parcels (Adpf) OGC API, as a sorted list of ints
  (e.g. for a year picker in brdrQ). Raises the new
  `brdr.errors.BrdrServiceError` when the service cannot be reached
  ([#361](https://github.com/OnroerendErfgoed/brdr/issues/361)).
- `GRBFiscalParcelLoader` with a year the service does not offer now raises a
  `ValueError` listing the available years. The years are only looked up
  after a failed download, so a valid year costs no extra request.
- New `brdr.be.grb.grb.summarize_grb_actualisation()`: statistics of an
  `update_featurecollection_to_actual_grb` result covering all input
  features (`input_count`, `not_affected` by a GRB change,
  `affected_unchanged`, `affected_evaluated`, `input_evaluations` per
  `Evaluation` label) next to the existing per-row `feature_count` and
  `evaluations`. `brdr.ops.summarize_grb_actualisation` delegates to it, so
  the `actualize-grb` CLI and the `actualize_grb` MCP summary gain the new
  keys (existing keys unchanged). The return type of
  `update_featurecollection_to_actual_grb` is unchanged.
  `examples/example_parcel_change_detector.py` uses the helper instead of
  manual counters ([#270](https://github.com/OnroerendErfgoed/brdr/issues/270)).
- New `brdr.utils.serialization` (`to_json_compatible`, `json_default`,
  `dumps_json`, `dump_json`) used by every JSON writer in `result.py`,
  `feature_data.py`, `utils/features.py`, `geometry_utils.py` and the CLI.
  The private `brdr.geometry_utils._json_default` is removed
  ([#114](https://github.com/OnroerendErfgoed/brdr/issues/114)).

- The cadastral endpoint is one constant, `BE_CADASTRAL_BASE_URL` in
  `brdr.be.constants` (with the derived `BE_CADASTRAL_ARCGIS_LAYER_URL` and
  `BE_CADASTRAL_WFS_URL`); new `brdr.be.be.check_be_cadastral_service`.
  `ReferenceSourceInfo` has a new `availability_warning` field, set for
  `be-cadastral` and shown by `brdr sources` and MCP `list_reference_sources`
  ([#372](https://github.com/OnroerendErfgoed/brdr/issues/372)).
- The Anchor processor reads `ProcessorConfig.network_max_paths` and
  `network_corridor_factor` instead of its own module constants
  ([#406](https://github.com/OnroerendErfgoed/brdr/issues/406)). The defaults
  equal the old constants (50 paths, corridor `max(2.0 * relevant_distance,
  2 m)`), so Anchor results are unchanged; it still tries the candidates
  shortest-first and without spur-search budget. `None` gives the depth-first
  search of 0.19, as for the Network processors. The docstring of
  `ProcessorConfig` and the parameter cookbook state which processors use
  which fields.

- Pluggable scoring of the candidate paths of the Network, DirectedNetwork
  and Anchor processors ([#335](https://github.com/OnroerendErfgoed/brdr/issues/335)):
  new `ProcessorConfig.network_path_scoring` (default `"distance"`, the mean
  vertex distance used by every earlier version, so results are unchanged)
  and new module `brdr.path_scoring` with the strategies `"hausdorff"`,
  `"frechet"` and the shape strategy `"turning_angle"` (mean heading
  difference along the line), `register_path_scorer()` for own strategies and
  `combine_scorers()` to weigh several. Geometry only, no attribute fields
  needed. New argument `path_scoring` of
  `brdr.graph_utils.find_best_path_in_network`.
- **Breaking:** the APIs deprecated for removal in 0.20.0 are removed
  ([#476](https://github.com/OnroerendErfgoed/brdr/issues/476)), and
  `brdr.utils.common.DEPRECATIONS` is empty again. Replacements:
  - `AlignerResult.get_results_as_geojson(...)[name]` ->
    `AlignerResult.to_geojson(aligner, geometry=name)` (`name` defaults to
    `"result"`).
  - `AlignerResult.get_results_as_geodataframe(...)` ->
    `AlignerResult.to_gdf(aligner)`.
  - `AlignerResult.save_results(aligner, path)` ->
    `AlignerResult.to_geojson_file(aligner, path, geometry=...)` (one file per
    call) or `AlignerResult.to_gpkg(...)`.
  - `AlignerFeatureCollection.to_geojson()` ->
    `AlignerFeatureCollection.to_geojson_dict()`.
  - `AlignerFeatureCollection.to_geodataframe()` ->
    `AlignerFeatureCollection.to_gdf()`.
  - `GeoJsonLoader(_input=...)` / `GeoDataFrameLoader(_input=...)` ->
    `data=...` (`_input` now raises a `TypeError`).
  - `reference_candidates=`, `reference_elements_candidates=` and
    `reference_union_candidates=` in `BaseProcessor.process()` ->
    `reference_context=ReferenceContext(candidates=..., elements=..., union=...)`
    (the old keywords are no longer interpreted).
  - `brdr.aligner._get_metadata_observations_from_process_result()` ->
    `brdr.metadata.get_metadata_observations_from_process_result()`.
  - `brdr.aligner._reverse_metadata_observations_to_brdr_observation()` ->
    `brdr.metadata.reverse_metadata_observations_to_brdr_observation()` or
    `descriptor.get_base_observation()`.

  The deprecation-warning tests were replaced by tests that the old names are
  gone; the docs, the `brdr-usage` skill and its plugin copy no longer
  describe them. brdrQ does not use any of them.

### Docs and tooling

- The test suite runs fully offline
  ([#373](https://github.com/OnroerendErfgoed/brdr/issues/373),
  [#266](https://github.com/OnroerendErfgoed/brdr/issues/266)): `tests/conftest.py`
  disables the GDAL download of GML application schemas
  (`GML_DOWNLOAD_WFS_SCHEMA=NO`) and routes other GDAL HTTP traffic to a dead
  local proxy; the OSM loader test patches `osmnx.features_from_bbox` with a
  fixture GeoDataFrame; the `assert True` stubs and unused OSM/WFS fixtures
  are removed.
- CI (`python-package.yml`) also runs on pull requests to `development`.
- Added `CLAUDE.md` with contributor/agent guidance (branching, commands,
  test and changelog conventions).
- The documentation site is published when a GitHub release is published,
  built from that release's tag (brdr installed from the tag checkout),
  instead of on every push to `main`, so the docs no longer run ahead of the
  released version
  ([#244](https://github.com/OnroerendErfgoed/brdr/issues/244)).
  Pre-releases do not publish the docs; a manual run (`workflow_dispatch`)
  rebuilds them for a given tag or the latest release. The release procedure
  is documented in `CLAUDE.md`, including the remaining gap: a GitHub release
  created before the PyPI upload.
- Discoverability for people and AI agents searching for the problem brdr
  solves ([#410](https://github.com/OnroerendErfgoed/brdr/issues/410)): a
  problem-oriented package `description` and `keywords` in `pyproject.toml`,
  a rewritten first README paragraph, an `llms.txt`
  ([llmstxt.org](https://llmstxt.org)) at the root of the docs site, and
  copy-paste MCP client configurations (Claude Code, Claude Desktop, other
  stdio clients) plus `uvx`/`pipx run` options to run `brdr-mcp` without a
  project virtualenv in the MCP server docs.
- Test date time bomb removed ([#423](https://github.com/OnroerendErfgoed/brdr/issues/423)):
  `test_get_geoms_affected_by_grb_change` used `date.today() - 1000 days` against
  recorded mock data and would have failed from 2027-01-11. It now uses fixed dates
  relative to the mock and "not affected" cases that really intersect the mock.
- New docs page "Use cases"
  ([#362](https://github.com/OnroerendErfgoed/brdr/issues/362)): one recipe
  per domain (cadastral cleaning, utility networks, land-use alignment,
  environmental boundaries, permits, asset management) with the problem, the
  processor and why, a relevant-distance range, the reference source and a
  runnable example. The examples are set outside Flanders (France, Germany,
  the Netherlands, Ireland, Spain, Portugal) and run offline in the docs
  build (`examples/use_case_*.py`, covered by
  `tests/test_use_case_examples.py`); live variants with the French cadastre
  WFS, PDOK (BRK, OGC API) and OpenStreetMap are shown but not executed.
  Linked from the navigation, the home page, `how-to.qmd` and `llms.txt`.
- CLI, MCP, ops and export tests assert their wiring
  ([#431](https://github.com/OnroerendErfgoed/brdr/issues/431)): options such as
  `thematic_ids`, `processor`, `processor_config`, the prediction strategy and
  `geometry=` are now checked to reach the ops layer or to change the output,
  instead of only checking exit codes and types. JSON output is parsed instead of
  substring-matched, and the GRB-actualisation base result is shared in
  `tests/base_result_data.py`.
- Test isolation ([#424](https://github.com/OnroerendErfgoed/brdr/issues/424)):
  the autouse HTTP mock is now function-scoped and the shared GRB mock data is
  deep-copied, so the fast lane no longer depends on test order (it failed in
  reversed order and in shuffles with `51 == 52`). The GRB fiscal-parcel and
  OE bbox loader tests assert the mock feature count and the requested
  collection/bbox instead of hard-coded numbers.
- `tests/test_geometry_utils.py` cleaned up ([#429](https://github.com/OnroerendErfgoed/brdr/issues/429)):
  the four GEOSException tests carried the same ~3.7k lines of pasted WKT and
  checked only `is_valid`; they now patch the shapely operation to fail once on
  small squares (independent of the GEOS version) and assert the area. Weak or
  vertex-order-dependent assertions (buffers, partitions, longest linestring)
  were replaced by shape-based ones; test-only change.
- "How to write a good brdr test" guidelines in `CLAUDE.md`
  ([#433](https://github.com/OnroerendErfgoed/brdr/issues/433)), based on the
  test audit ([#412](https://github.com/OnroerendErfgoed/brdr/issues/412)):
  assert geometric properties with tolerances, document golden values, never
  mutate shared mocks, no `date.today()` against recorded data, explicit
  markers, tests that can fail. There is no contributing page or PR template
  yet, so the guidelines live in `CLAUDE.md` only.
- Golden values replaced by properties ([#427](https://github.com/OnroerendErfgoed/brdr/issues/427)):
  tests no longer pin numbers produced by today's algorithm: the evaluate tests
  search the predictions by evaluation label instead of the key `3.5`, the
  result-dict size (`== 9`) became a required-keys check plus a valid,
  non-empty result, the remark and spur-search tests assert membership and
  bounds instead of exact lists and counts, and the "unconnected distance"
  test checks behaviour (near components connect, far ones do not) instead of
  the constant 50. Test-only change.
- Small test clean-ups ([#432](https://github.com/OnroerendErfgoed/brdr/issues/432)),
  from the test audit ([#412](https://github.com/OnroerendErfgoed/brdr/issues/412)):
  the GRB date/border/bulk tests assert the exact version date, the
  `border_distance` ring logic and the CQL date filter of the request instead
  of `isinstance`/`> 0`; dead commented-out tests, a duplicate test and a
  hard-coded helper list were removed; several weak assertions now check
  faces/areas, feature counts, request parameters or Hausdorff distance.
  Test-only change.
- Explicit test markers ([#425](https://github.com/OnroerendErfgoed/brdr/issues/425)):
  `tests/conftest.py` no longer marks tests `native`/`slow`/`network` by file
  name. The processor, directed-network and topology tests (about 90) now run
  in the fast lane and in the `without-rustworkx` CI job, so the networkx
  fallback of those processors is tested in CI. Only genuinely slow tests carry
  `slow` (the large/multipart union test, the two logger subprocess tests); the
  three mocked actualize-GRB tests are no longer marked `network`. Test-only
  change.
- Stronger algorithm tests ([#428](https://github.com/OnroerendErfgoed/brdr/issues/428)):
  tests that passed on an identity implementation or on `is not None` /
  `len == n` now assert behaviour. Predict, evaluate, processor and aligner
  tests check valid, non-empty results, the result geometry type, that the
  result moved towards the reference and stays within about the relevant
  distance, and that `max_predictions`, processing-area scoping and the
  open-domain strategies do what their name says. The snap tests are one
  parametrized test (type kept, deviation <= tolerance, vertices within
  tolerance land on the reference) plus constructed cases that really snap;
  the topology test uses two constructed parcels (the GRB data it used did not
  overlap the mock) and checks the shared border for overlap and gap; the
  directed-network tests check the route and its direction; the networkx
  backend is no longer compared with itself. `test_predictor_double_prediction`
  now asserts that duplicate predictions are filtered and is marked `xfail`
  because they currently are not (see the PR). Test-only change.
- Meaningful example/integration/loader tests ([#430](https://github.com/OnroerendErfgoed/brdr/issues/430)):
  `test_examples.py`, `test_integration.py` and `test_loader.py` aligned thematic data
  that did not overlap the mocked GRB parcels and asserted `True`, `is not None` or
  dict lengths. The thematic data is now moved onto the mock
  (`tests/testdata/overlap.py`) and the tests check valid, non-empty results,
  one result per distance, Hausdorff distance to the thematic geometry, reference
  counts/ids and the requested GRB collections. The ADP/GBG example no longer
  loops twice over ADP. The files carry no `slow`/`network` marker and run in the
  fast lane. Test-only change.
- In-depth algorithm pages ([#455](https://github.com/OnroerendErfgoed/brdr/issues/455),
  first part): `docs/algorithms/` explains step by step what happens inside
  brdr, with Mermaid flow diagrams that name the function behind every step,
  a worked example and figures generated by
  `docs/algorithms/_figures/make_figures.py`. This part has the index, the
  alignment pipeline (`Aligner.process`, shared post-processing) and the
  Dieussaert processor. The pages have their own "Algorithms" sidebar, linked
  from the Processor Guide; the navbar is unchanged. `tests/test_docs_algorithms.py`
  checks that the functions, classes and parameters named on the pages exist.
  More pages follow in separate pull requests.
- In-depth algorithm pages, first part ([#455](https://github.com/OnroerendErfgoed/brdr/issues/455)):
  `docs/algorithms/prediction.qmd` (how `predict` finds stable stretches:
  `determine_stability`, scores, the #374 baseline rule, unique vs multiple
  candidates) and `docs/algorithms/evaluation.qmd` (the `evaluate` decision flow,
  the `Evaluation` labels and `DiffMetric`). Each page names the function behind
  every step, has Mermaid flow diagrams and a worked example whose figures come
  from `docs/algorithms/_figures/make_prediction_evaluation_figures.py`;
  `tests/test_docs_algorithm_pages_prediction_evaluation.py` checks that the
  named functions still exist. The pages are linked from the algorithms index
  when that is added.
- Anchor processor matches vertices ([#441](https://github.com/OnroerendErfgoed/brdr/issues/441)):
  the Processor Guide, the parameter cookbook, the utility-network use case and
  the `AnchorGeometryProcessor` docstring now say that anchors are matched to
  reference *vertices* (intended, no behaviour change) and when to prefer
  `NetworkGeometryProcessor` (vertex-poor centrelines). `tests/test_anchor_vertex_matching.py`
  pins the difference on a line 2-4 m off a centreline with vertices only at
  the junctions.
- Claude Code plugin ([#409](https://github.com/OnroerendErfgoed/brdr/issues/409)):
  this repository is now a Claude Code plugin marketplace
  (`.claude-plugin/marketplace.json`) with the plugin `plugins/brdr/` (skills
  `brdr-usage` and `brdr-mcp-ops` plus the `brdr-mcp` server via `uvx`), so an
  agent uses brdr in any project: `/plugin marketplace add OnroerendErfgoed/brdr`,
  `/plugin install brdr@brdr`. `.claude/skills/` stays the single source;
  `plugins/brdr/skills/` is generated by `tools/sync_claude_skills.py` and
  checked by `tests/test_claude_plugin.py`. New docs pages `claude-code.qmd`
  (install, update, maintainers' notes) and `team-howto.qmd` (colleague
  checklist, project rollout), linked from the index, README, `llms.txt` and
  the MCP page. `brdr-mcp` is deliberately not listed in a public MCP registry.
- In-depth algorithm pages, second part ([#455](https://github.com/OnroerendErfgoed/brdr/issues/455)):
  `docs/algorithms/snap.qmd` (the Snap processor: refining, the snap strategies,
  following the reference between snapped vertices, open domain),
  `aligner-processor.qmd` (the default `AlignerGeometryProcessor` as a
  dispatcher: which processor runs for which input, the fallback to Network, how
  the processors relate) and `postprocessing.qmd` (`_postprocess_preresult`
  common to all processors: the width rule, slivers, validity, `area_limit`, every
  `ProcessRemark`). Each page names the function behind every step, has Mermaid
  diagrams, a worked example and figures from
  `docs/algorithms/_figures/make_snap_aligner_postprocessing_figures.py`. The
  algorithms index now lists prediction and evaluation too, and the sidebar order
  of those two pages is set. `tests/test_docs_algorithms.py` accepts the
  unprefixed property names and shapely names the pages use and checks the new
  pages; `tests/test_docs_algorithm_pages_snap_aligner_postprocessing.py` checks
  where the named functions live, that every `ProcessRemark`, `SnapStrategy` and
  processor is described, and the behaviour the pages state. Pages for Network,
  Anchor and Topology follow separately.
- In-depth algorithm pages, second part ([#455](https://github.com/OnroerendErfgoed/brdr/issues/455)):
  `docs/algorithms/network.qmd` (graph construction, pseudonodes, gap connectors,
  path search, pluggable scoring, circle detection, directed variant),
  `docs/algorithms/anchor.qmd` (anchors, vertex-only matching as decided in
  [#441](https://github.com/OnroerendErfgoed/brdr/issues/441), directed variant) and
  `docs/algorithms/topology.qmd` (arcs, one position per node, crossing arcs,
  repair loop, [#439](https://github.com/OnroerendErfgoed/brdr/pull/439)). The Network
  and Anchor pages each have a "Network vs Anchor" section with the same input
  shown with both results. Figures and quoted numbers come from
  `docs/algorithms/_figures/make_network_anchor_topology_figures.py`;
  `tests/test_docs_algorithm_pages_network_anchor_topology.py` checks that the
  named functions still exist.

- Docs: the Processor Guide, `algorithms/pipeline.qmd` and the
  `_postprocess_preresult` docstring now match the code
  ([#469](https://github.com/OnroerendErfgoed/brdr/issues/469)): Snap adds
  points only around reference vertices within the relevant distance (it does
  not densify the whole border, so its cost follows the reference vertices
  near the border, not the border length); the relevant-distance-0 shortcut
  (`RESULT_UNCHANGED`) exists for polygons only, lines and points go to
  Network; the post-processing steps list the `relevant_distance / 2` rules.

- Docs: Anchor/Network wording and docstrings ([#471](https://github.com/OnroerendErfgoed/brdr/issues/471)):
  the Processor Guide no longer claims that anchors avoid a Network shortcut
  (not reproducible); it says what holds: Network paths are simple, so
  out-and-back trips into dead ends are dropped, which Anchor keeps, and the
  routing corridor lies around the straight segment between two anchors.
  `ProcessorConfig.angle_threshold_degrees` also documents the sharp-angle
  anchors of Anchor, and `find_best_path_in_network` refers to `path_scoring`.
  `find_best_circle_path` tested `hasattr` on the wrong variable (no behaviour
  change).

# 0.21.0 (unreleased)

### Behaviour changes

- Warnings sent to a feedback object (`Logger.feedback_warning`, and the load-time
  warnings of `report`) now go to `feedback.pushWarning` when the object has it, instead
  of `pushInfo` ([#512](https://github.com/OnroerendErfgoed/brdr/issues/512)). Info
  messages stay on `pushInfo`. A feedback object without `pushWarning` keeps getting
  everything on `pushInfo`. The level is preserved for messages queued from worker
  threads. brdrQ can now rely on `pushWarning` to show warnings as warnings in the QGIS
  Processing log.

### Performance

- Topology processor: scaling of the repair of crossing arcs and overlapping
  features ([#486](https://github.com/OnroerendErfgoed/brdr/issues/486)).
  After a reverted arc only the affected features (and arc pairs) are checked
  again instead of all of them, with identical results (messy data, 900
  parcels: ~195 s to ~26 s). The measured limits (~60 ms per parcel and
  relevant distance, 10,000 parcels ~10 min) are in the Topology page.
### Fixes

- `predict()` returns predictions with an identical resulting geometry once (lowest
  relevant distance wins); the #70 de-duplication was no longer active
  [#485].
- GeoPackage export ([#492](https://github.com/OnroerendErfgoed/brdr/issues/492)):
  `write_featurecollection_to_geopackage` encodes dict and list values to JSON
  text per value, so strings in a column that mixes dicts and strings are
  no longer double-encoded.
- `bytes`, `bytearray` and `memoryview` attribute values (e.g. a QGIS blob
  field) are now written as a base64 string in every JSON export, instead of
  the Python repr `"b'...'"`
  ([#491](https://github.com/OnroerendErfgoed/brdr/issues/491)).

- Unreadable base metadata is no longer ignored silently
  ([#510](https://github.com/OnroerendErfgoed/brdr/issues/510),
  [#511](https://github.com/OnroerendErfgoed/brdr/issues/511)):
  `AlignerDescriptor.get_base_observation` logs a warning in the `BRDR` logger (once
  per feature) with the feature id, the field and the reason: double-encoded JSON,
  Python-style text with single quotes, truncated text (e.g. a 254-character Shapefile
  field), text that is not JSON, another type, or metadata of an unsupported version.
  It still returns `None`, so the evaluation is unchanged. Warning rather than debug,
  because the earlier alignment is lost otherwise (`equality_by_id` becomes
  `to_check_prediction_multi_full`).
- Metadata of brdr 0.15.1 made `reverse_metadata_observations_to_brdr_observation` raise
  `TypeError: unhashable type: 'dict'`; it now raises `UnsupportedMetadataVersion`
  (a `ValueError`) with a clear message
  ([#511](https://github.com/OnroerendErfgoed/brdr/issues/511)).
- `update_featurecollection_to_actual_grb` logs one warning per run when features have
  no `last_version_date` in `base_metadata_field` (so all are checked), instead of a
  debug message per feature
  ([#509](https://github.com/OnroerendErfgoed/brdr/issues/509)).

### Structure and API

- Refactor safety net for the module splits of [#454](https://github.com/OnroerendErfgoed/brdr/issues/454)
  ([#497](https://github.com/OnroerendErfgoed/brdr/issues/497)): tests for the
  pickle/deepcopy round trip of every processor, for the public names of every
  `brdr` module (generated snapshot `tests/public_imports.json`, regenerate with
  `tools/gen_public_imports.py`) and for the layering (`brdr.processor` does not
  import `brdr.aligner`); `tools/benchmark.py` as a before/after baseline; a brdrQ
  smoke recipe in `CLAUDE.md`. No change to the library.

- `brdr.geometry_utils` is split by topic into the package `brdr.geometry`
  ([#499](https://github.com/OnroerendErfgoed/brdr/issues/499), part of
  [#454](https://github.com/OnroerendErfgoed/brdr/issues/454)): `validity`,
  `convert` (WKT/GeoJSON/CRS/multi), `operations` (`buffer_*`, `safe_*`),
  `normalize`, `shapes` and `snap`; the public names are also exported by
  `brdr.geometry`. Pure move, no behaviour change. `brdr.geometry_utils` stays as
  a temporary facade that re-exports every name it had, so all old imports keep
  working; it will later emit a `DeprecationWarning` and be removed. Code
  inside `brdr` imports from the new modules. The logger of these helpers is now
  named after the module (e.g. `BRDR.geometry.operations`).

- `compare_to_reference` and `get_difference_metrics_for_thematic_data` now live
  as pure functions in the new module `brdr.reference_comparison` (taking
  `reference_data`, `correction_distance` and `mitre_limit` instead of an
  `Aligner`), split into small helpers; `AlignerDescriptor` calls them directly
  instead of calling back into the `Aligner`. `Aligner.compare_to_reference` and
  `Aligner.get_difference_metrics_for_thematic_data` stay as delegates with the
  same signature; results are identical
  ([#498](https://github.com/OnroerendErfgoed/brdr/issues/498)).

- `brdr.graph_utils` is split into the `brdr.graph` package
  ([#500](https://github.com/OnroerendErfgoed/brdr/issues/500), part of
  [#454](https://github.com/OnroerendErfgoed/brdr/issues/454)): `edges`, `nodes`,
  `connect`, `snapping`, `build` and `paths`. Pure move, no change in behaviour or
  results. `brdr.graph_utils` stays as a temporary facade that re-exports every
  name it offered before, so all existing imports keep working; brdr itself now
  imports from `brdr.graph`. Code that monkeypatches a name on `brdr.graph_utils`
  (for example `shortest_simple_paths`) must patch `brdr.graph.paths` instead.

- Processor registry ([#501](https://github.com/OnroerendErfgoed/brdr/issues/501)):
  the processors are listed once, as `ProcessorSpec` entries in the new leaf module
  `brdr/processor_registry.py` (public face: `brdr.processor.registry`). `ProcessorID`,
  `ProcessorChoice` (CLI and MCP names), `build_processor` and `resolve_processor_id` are
  derived from it, so adding a processor no longer needs edits in `enums.py` and `ops.py`.
  Names, values, order and pickles of both enums are unchanged (`ProcessorID` values are
  stored in result metadata). New public `register_processor(cls, cli_name=...)` makes a
  custom processor available to `build_processor`, `resolve_processor_id`, the CLI
  `--processor` option and the MCP tools (custom processors use a plain string id; a
  duplicate id or name raises `ValueError`). `ProcessorID` and `ProcessorChoice` are now
  built with the functional Enum API; `ops._PROCESSOR_CLASSES` and
  `ops._PROCESSOR_CHOICE_TO_ID` (private) are gone. `tests/test_processor_registry.py` fails
  when a processor is unregistered or missing from the docs and skills.
- `AlignerDescriptor.describe` no longer calls `Aligner.get_observation_properties`
  (which called the evaluator, which called the descriptor again, which called
  `compare_to_reference`). It derives `FULL_ACTUAL_FIELD_NAME` from the observation it just
  computed with `brdr.reference_comparison`, so the loop descriptor -> aligner -> evaluator
  -> descriptor is gone ([#502](https://github.com/OnroerendErfgoed/brdr/issues/502)).
  Results are identical. `Aligner.get_observation_properties` and
  `BaseEvaluator.get_observation_properties` stay as working delegates (same signature, for
  brdrQ); their docstrings now say they are not an extension point.

- `brdr.metadata` can support several versions of `brdr_metadata`
  ([#511](https://github.com/OnroerendErfgoed/brdr/issues/511)): a
  `MetadataConverter` (`forward` and `reverse`) per version is registered with
  `register_metadata_converter`; `reverse_metadata_observations_to_brdr_observation`
  detects the version (`detect_metadata_version`, the `metadata_version` key or the
  current structure) and dispatches. Unknown or too old versions raise
  `UnsupportedMetadataVersion`. Only the current version ("1") is registered; metadata of
  brdr 0.15.3 or older stays unsupported. Results for current metadata are identical.

- `brdr/processor/base.py` and `brdr/processor/dieussaert.py` are packages
  ([#506](https://github.com/OnroerendErfgoed/brdr/issues/506), item 3c of
  [#454](https://github.com/OnroerendErfgoed/brdr/issues/454)). A pure move: the method
  bodies are unchanged and every old import path still works through the package
  `__init__` (temporary re-exporting facades; `tests/public_imports.json` only gained the
  new modules). `BaseProcessor` is `brdr.processor.base.processor` plus the mixins
  `ReferenceMixin` (`reference.py`), `ProcessingAreaMixin` (`processing_area.py`) and
  `PostprocessMixin` (`postprocess.py`); the module-level helpers are in `_helpers.py`.
  `DieussaertGeometryProcessor` is `dieussaert.processor` plus `PlanningMixin`,
  `ReferenceCoreMixin` and `OpenDomainMixin`. `process`, `_process_core` and `__getstate__`
  stay on the processor class, so pickling and the `process(**kwargs)` contract do not
  change. Code that patches module internals must patch the new module (for example
  `brdr.processor.dieussaert.open_domain.snap_geometry_to_reference`). The "Where in the
  code" tables of the algorithm pages name the new files. Results and timings are
  identical (`tools/benchmark.py` checksums).
  In a second commit `PostprocessMixin._postprocess_preresult` (about 300 lines) is split
  into `_validate_preresult`, `_postprocess_non_polygonal`, `_restrict_to_polygonal_reference`,
  `_input_if_circle_or_unchanged` and `_clean_polygonal_result`; the memoised smoothing and
  denoising moved from inner functions to the private class `_GeomCleanup`. Same results
  (benchmark checksums and an A/B on 144 processor/strategy/config combinations).

- The body of `Aligner.process` (about 250 lines with 5 closures over shared mutable state)
  is now `brdr.series_runner.SeriesRunner`, with the state of a run in an explicit
  `SeriesRunState` ([#503](https://github.com/OnroerendErfgoed/brdr/issues/503), part of
  [#454](https://github.com/OnroerendErfgoed/brdr/issues/454)). The runner depends on the
  processor, descriptor, data and configuration values, not on the Aligner (a layering test
  checks it). `Aligner.process` keeps the validation, its signature and docstring, and
  delegates; results, remarks, observations, metadata, feedback messages, errors
  (`BrdrConfigError` stops a threaded run first), threading and the reuse of equal results
  are unchanged (A/B on `development`, benchmark checksums identical). The descriptor still
  gets the Aligner as `aligner=`. `SeriesRunner` is internal: not part of the documented
  API, and not an extension point. `brdr.aligner._PerfCollector` and
  `Aligner._flush_feedback` stay.

- `aligner=` in `BasePredictor.predict`, `BaseEvaluator.evaluate` and `BaseDescriptor`
  is a supported public extension API
  ([#504](https://github.com/OnroerendErfgoed/brdr/issues/504), part of
  [#454](https://github.com/OnroerendErfgoed/brdr/issues/454)): it is kept, documented as
  such (Getting started), and described by protocols in the new `brdr.strategy_context`
  (`AlignerContext`: what a custom strategy may rely on; the narrower
  `PredictionContext`, `EvaluationContext`, `DescriptionContext` and `ReferenceContext`:
  what the built-in `AlignerPredictor`, `AlignerEvaluator` and `AlignerDescriptor` use).
  `Aligner.predict`, `evaluate` and `process` still pass the Aligner itself, so existing
  custom strategies work unchanged (tests with a strategy written against the old contract).
  The built-in strategies and `AlignerResult.get_results` no longer reference the Aligner
  class: the function-local `from brdr.aligner import AlignerResult` and the `TYPE_CHECKING`
  imports of `brdr.aligner` are gone (a layering test checks that `predictor`, `evaluator`,
  `descriptor`, `result` and `strategy_context` do not import it). The `getattr` fallback
  for `line_stability_tolerance` in the predictor is gone: it is a member of the contract
  (`AlignerConfig.line_stability_tolerance`, default 0.5, always set on the `Aligner`).
  Additive, nothing deprecated; results are identical (A/B of `predict` and `evaluate` on
  `development`, benchmark checksums identical).

### Docs and tooling

- The docs are built with [great-docs](https://posit-dev.github.io/great-docs/)
  instead of quartodoc ([#334](https://github.com/OnroerendErfgoed/brdr/issues/334)).
  Configuration moved from `docs/_quarto.yml` to `docs/great-docs.yml` (API reference
  sections, navbar, theme) and the version is pinned in `docs/requirements.txt`; the
  quartodoc interlinks extension and the `quartodoc build` step are gone. All pages keep
  their URL, as do the reference pages (`reference/<Name>.html`). Changes: the navbar has
  dropdown menus (Guides, How-to, Tools) instead of 15 flat entries, the algorithm pages
  have a grouped sidebar, and every page has an `.md` copy and a "Copy page" button, plus a
  site search. `publish.yml` builds with great-docs and deploys on a published
  release as before; started by hand with `build_only` it only builds the site and
  uploads it as a workflow artifact (dry run). Build locally: see `docs/README.md`.
  Fixed on the way: a broken `#edge-cases` anchor in the Anchor page.

- `last_version_date` is not an element of `brdr_metadata`
  ([#509](https://github.com/OnroerendErfgoed/brdr/issues/509)): the metadata guide, the CLI
  page and the `base_metadata_field` docstring of `update_featurecollection_to_actual_grb`
  now say it only lives in the brdr observation (`brdr_observations`). The guide also
  documents the metadata versions and that metadata from brdr 0.15.3 or older is not
  supported in the evaluation/update flow
  ([#511](https://github.com/OnroerendErfgoed/brdr/issues/511)).

- The parameter guide has a table "Which parameter applies to which processor"
  ([#505](https://github.com/OnroerendErfgoed/brdr/issues/505)), checked against the
  registry by the tests.
