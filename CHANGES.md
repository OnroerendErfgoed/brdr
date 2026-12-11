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

# 0.18.1

- **Logging:** brdr no longer attaches a stdout handler to its `BRDR` logger
  at import time. Log output on stdout corrupted the MCP server's JSON-RPC
  stream and could mix with CLI output. Warnings still appear on stderr
  through Python's default handler; the CLI and MCP server log to stderr.
  Scripts that want brdr's messages can call
  `brdr.logger.configure_console_logging(level=...)`.
- **Downloads:** `fetch_all_ogc_features` / `get_collection` now raise a
  `RuntimeError` when a page cannot be retrieved, instead of silently
  returning an incomplete reference layer. Pages are returned in order.
- Fixed a crash (`AttributeError`) in cursor-based (`next` link) pagination
  when no HTTP session was passed, e.g. from the GRB utilities.
- A failed request is retried without `outputFormat` only on a client error
  (4xx), no longer on server errors or rate limits.
- `Aligner.process` validates `relevant_distances`: each must be a finite
  number >= 0; they are processed sorted and without duplicates.
- New `brdr.errors.BrdrConfigError` (a `ValueError`): a configuration that
  cannot work for any feature, such as the Dieussaert processor with
  linear references, now raises once instead of a warning and an empty
  result per feature and distance.
- `OpenDomainStrategy` is now a `str` enum like the other enums, so it
  round-trips through JSON/YAML.
- `evaluate(thematic_ids=...)`: faster lookup of the selected ids.
- Tests: pagination and HTTP failure tests; mocked loader/GRB/BE/OSM tests
  now run in the PR fast lane; `hatch test` installs the optional extras so
  CLI, MCP and export tests no longer skip.

# 0.18.2

- **Fix: crash (access violation) with threads** (`max_workers` other than
  -1), seen in QGIS since 0.18.0. brdr prepared shared geometries in place
  (`shapely.prepared.prep`): the input geometry (also returned as the result
  when it is unchanged) in `compare_to_reference`, and the outer geometry
  cached for all relevant distances in the Dieussaert processor. GEOS is not
  thread-safe for a geometry prepared while another thread uses it. The
  intersects tests now use the STRtree query with a predicate (a temporary
  prepared geometry), so no shared geometry is prepared anymore. Same
  results (A/B identical); reproduced with shapely 2.1.2 (crash in the first
  run) and gone after the fix (6 runs).
  Further thread-safety: the `TopologyProcessor` builds its topology cache
  once under a lock (worker threads built it at the same time), the shared
  HTTP session is created under a lock, and an unexpected error in a worker
  thread cancels the remaining calculations before it is raised. Threaded
  results equal serial results for every processor (new test).
- Feedback is thread-safe: the feedback object (e.g. a QGIS
  `QgsProcessingFeedback`, a Qt object) is no longer called from the worker
  threads of `Aligner.process` (`max_workers` other than -1). Their messages
  are queued and pushed from the calling thread, in order
  (`Logger.flush`, `brdr.logger.mark_worker_thread`).
- `update_featurecollection_to_actual_grb` accepts a `processor` (with its
  `ProcessorConfig`, e.g. `od_strategy`, `snap_strategy`,
  `threshold_overlap_percentage`); before, the GRB actualisation always used
  the default processor and config (reported from brdrQ AutoUpdateBorders).
  Also `processor_id`/`processor_config` in `brdr.ops.run_grb_actualisation`,
  `--processor`/`--config` in `brdr actualize-grb` and
  `processor`/`processor_config` in the MCP tool `actualize_grb`. The default
  is unchanged (`AlignerGeometryProcessor` with the default config).
- Fix, Snap: between two snapped vertices on a closed reference border, the
  shorter way round the border is now used when the substring in the
  projection direction is much longer (a type check compared with a list, so
  this branch never ran and such stretches became a straight line or a
  detour). Snap results can change for these stretches.
- Tabular exports (`to_gdf`, GeoPackage, Parquet) write `brdr_metadata` (and
  `brdr_observations`, `metadata`, `observations`) as one JSON string column
  instead of flattening it into `brdr_metadata__...` columns, so `evaluate`
  can read the metadata back from such a file. Other nested properties are
  still flattened.
- `brdr_metadata`: the relevant distance input is typed `xsd:decimal`
  (was `xsd:integer`, while the value is usually a decimal).
- `brdr_metadata` for lines and points: area observations are only written
  where the overlap is measured as an area. Before, every reference feature
  also got `brdr:area_overlap` (0) and `brdr:area_overlap_percentage`
  holding the length or count percentage (also published, correctly, as
  `brdr:length_overlap_percentage` / `brdr:count_overlap_percentage`), and
  the feature `brdr:area` (0) and, for lines, `brdr:area_open_domain` (0).
  The same applies to a polygon against line or point references. Polygon
  metadata is unchanged; existing metadata is still read; `evaluate` gives
  the same evaluations. Consumers that read the area fields of lines or
  points should read the length/count fields.
- Fix: exporting an `evaluate` result to GeoJSON (`to_geojson`,
  `to_geojson_file`) failed with `TypeError` when a distance had no result
  (`None`, a distance without a distinct prediction); such distances are now
  skipped, as the GeoDataFrame export already did.
- Fix: the `TopologyProcessor` failed with `NotImplementedError` when an arc
  was processed to an empty geometry (or another non-LineString): the
  original arc is kept, as already done for a MultiLineString.
- `geom_to_wkt` writes WKT at full precision instead of shapely's default
  of 6 decimals (used for the prediction WKT columns in
  `brdr.be.grb.analysis`): the WKT reads back to the same geometry.
- **Export performance** (slower since 0.18.0, reported from brdrQ), same
  output (A/B: identical GeoJSON text, GeoPackage geometries and
  attributes). Leuven reference layer (48 578 parcels): GeoJSON 10.4 s ->
  2.4 s, GeoPackage export of 7 layers 19.4 s -> 5.2 s.
  - `normalize_geometry` returns a valid 2D geometry as is (validity
    cache) instead of copying and re-checking it: geometries loaded or
    produced by brdr are not checked again on export (also ~8% faster
    loading).
  - GeoJSON coordinates are read with numpy at full precision instead of
    being rounded one by one by the geojson package.
  - `write_featurecollection_to_geopackage` finds the invalid or 3D
    geometries in one vectorized pass and only repairs those, instead of a
    pandas row loop over every feature.
- **Performance, Snap:** where a segment enters the tolerance zone, only the
  reference parts near the segment are buffered instead of the complete
  reference border or all reference vertices. About 6x faster `process`
  and 8x faster `predict` with the SnapGeometryProcessor on the Leuven test
  data; also speeds up the open-domain `SNAP_*` strategies.
- **Snap, behaviour:** the point where a segment enters the tolerance zone
  lies at exactly the tolerance from the reference, so floating-point noise
  decided whether it snapped. It now always snaps (margin of 0.01 mm). This
  makes results stable, but borderline cases can differ from 0.18.x (e.g. a
  prediction found at a neighbouring relevant distance).
- **Performance, Network:** the reference lines near a feature are buffered
  per part and merged, instead of as one geometry (identical results;
  about 1.5-1.9x faster for the NetworkGeometryProcessor and for lines with
  the default AlignerGeometryProcessor).
- **Performance, Network (also Directed Network):** building the routing
  network is vectorized: nearest reference segments, projections, segment
  creation, end points and the crossing check are done in bulk, and point
  distances are computed without shapely objects (as GEOS does). Identical
  results (A/B on 2600 results); network building about 2x faster, e.g.
  12 Leuven parcels 11.0 s -> 2.8 s (DirectedNetwork, polygons).
- **Fix, processing_area (lines):** a line running along the boundary of
  the processing area (the area drawn along the parcel border the line
  follows) lost pieces: the aligned part was cut off as soon as it moved
  just outside the area and the original part was dropped as lying on it.
  Parts of a line within half the relevant distance of the area boundary
  are now processed too (the area is extended around them by the context
  distance). Loose points, zero-length parts and pieces shorter than
  `correction_distance` left by the clipping are dropped. Measured on GRB
  parcels with Network, Snap and Anchor: 26 of 528 line results broken
  or not a line before, 2 after (lines without spikes).
- **Fix, processing_area (polygons):** a very narrow part of the input (a
  spike) cut at the edge of the processing area or work area collapsed into
  a line: the part to process became a GeometryCollection (no result at all)
  or a loose line stayed in the result. Only the polygons are kept now. The
  aligned part inside the area and the unchanged part outside it are merged
  and then cleaned like the post-processing does (positive, negative and
  positive buffer with `correction_distance`), which removes the hairline
  holes and slivers along the seam. Outside the area the input is kept
  unchanged up to numerical noise.
- **Fix, Topology:** an arc that a feature uses in reverse (TopoJSON
  `~index`, i.e. `-index - 1`) was looked up as `abs(index)`: the wrong arc
  was aligned and the shared border was not aligned for that feature, giving
  a broken result and gaps or overlaps with the neighbour. 47 of 107 Leuven
  parcels had such an arc.
- **Performance, Topology:** dissolving the aligned arcs back into a feature
  works on that feature and its own arcs instead of a deep copy of the
  topology of all features (twice per feature and relevant distance), which
  grew quadratically with the number of features. 107 Leuven parcels: 6-10x
  faster for this step. Identical results.
- **Performance, Directed Network / Directed Anchor:** node degrees in a
  directed graph are read from an undirected view instead of an undirected
  copy (which deep-copied every edge with its LineString). Identical results.
- **Performance, all processors:** the check whether a result equals the
  input (post-processing) is cached per pair of geometries: `predict` and
  `evaluate` often get the same preliminary result for consecutive
  distances. Identical results; ~1-6% less CPU time for `predict`.
- **Performance, Network (also Directed Network):** the part of a feature
  border far from the reference is found by subtracting the buffer of each
  nearby reference line in turn instead of merging all buffers first (the
  merge took ~20% of the time). Same set; not always bit-identical: on
  `examples/input/dossiers.geojson` and Leuven data 2 of 6337 results differ,
  by at most 3e-10 m, with the same predictions. About 10-30% faster.
- **Performance, Snap:** the nearest point on the reference border is found
  via a spatial index on its parts (the same part GEOS would pick, first at
  the smallest distance) instead of against the whole border union, the
  vertex angles for `PREFER_ENDS_AND_ANGLES` are computed vectorized (angles
  within 1e-6 degrees of the threshold are recomputed one by one), reference
  vertex points are created in bulk and point distances are computed without
  shapely objects. E.g. a large parcel with ~2500 reference parcels
  11-12 s -> 4 s.
  Also the refinement near reference vertices (`max_segment_length`) creates
  its points and projections in bulk, and the nearest points on the
  reference border are computed for all vertices of a ring at once
  (identical results, A/B on `examples/input/dossiers.geojson`).
- **Performance, lines with Snap (and other users of
  `longest_linestring_from_multilinestring`):** when the parts of a result
  form a loop, the longest of the shortest paths between all node pairs was
  found with one shortest-path search per pair (n²). With rustworkx (the
  default backend when installed) it now uses one Dijkstra run per node,
  with the same paths and the same length sums (identical results on 347
  cases). E.g. one dossier boundary in `examples/input/dossiers.geojson`
  340 s -> 5.5 s. Without rustworkx the pairwise search is used as before.
- **Anchor (and Directed Anchor): path search between anchors.** Before,
  all simple paths through the whole routing network were tried in
  depth-first order (up to 1001 paths); on a meshed network this took minutes
  per feature and the best of the first paths found was often a long detour.
  Now only the network within a corridor around the stretch between two
  anchors is used (2 x relevant distance, at least 2 m) and the 50 shortest
  paths through it are tried, shortest first
  (`find_best_path_in_network(..., corridor_distance=, max_paths=)`; without
  these arguments it works as before, so the Network processors are
  unchanged). **Results change**: identical where the old search found the
  right path, otherwise the detours are gone (e.g. a 50.8 m border: 524 m
  route before, exactly on the border now); features that took more than
  120 s now take 0.2-10 s.
- **Performance, Dieussaert:** the overlays of a feature with each reference
  parcel (intersection, difference, prepared test) are computed once and
  reused for all relevant distances when the feature's outer geometry is the
  same, which is almost always the case (identical results; about 12% faster
  `process`/`predict` for polygons).
- Composite processors (`AlignerGeometryProcessor`, `AnchorGeometryProcessor`,
  `TopologyProcessor`) reuse their Dieussaert/Network delegate instead of
  creating a new one per call, so the delegate's caches are kept.
- **Performance, `DiffMetric.REFERENCE_USAGE`:** the buffer of the reference
  union is computed once instead of per feature and distance, and only its
  local piece is intersected with each result (identical values; `predict`
  on 6 Leuven features 20 s -> 2.5 s).
- **Processors, structure:** `BaseProcessor.process` is now a concrete
  template: it validates the input, handles `processing_area` and calls the
  new `_process_core`, which each processor implements. This replaces seven
  copies of the processing-area wrapper and the internal
  `_processing_area_applied` flag (still accepted and ignored). Custom
  processors that override `process` keep working; new ones only need to
  implement `_process_core` to get processing-area support.
- **Processors, reference preselection:** the reference features the
  Aligner preselects per thematic geometry are now passed as one typed
  `brdr.typings.ReferenceContext` (`candidates`, `elements`, `union`) in the
  keyword argument `reference_context`, built by the new
  `BaseProcessor.build_reference_context`. The separate keyword arguments
  `reference_candidates`, `reference_elements_candidates` and
  `reference_union_candidates` are deprecated (still honoured, with a
  `DeprecationWarning`). The duplicated candidate query and directed-network
  direction lookup of the Network and Anchor processors are shared helpers
  now. Results unchanged.
- **Processors, layout:** the 3600-line `brdr/processor.py` is now the
  package `brdr/processor/` with one module per processor family (`base`,
  `snap`, `dieussaert`, `network`, `anchor`, `aligner_geometry`,
  `topology`). `from brdr.processor import ...` works as before for all
  processor classes; private helpers moved to their submodule (e.g.
  `brdr.processor.base._buffer_parts`), so code that patches them with
  `unittest.mock` must target the submodule.
- **Utils, layout:** `brdr/utils.py` is now the package `brdr/utils/`:
  `common` (process results, observations, deprecation helpers),
  `features` (building, converting and writing feature collections),
  `http` (downloading reference data) and `metrics` (difference metrics and
  stability). Every public name is still importable from `brdr.utils`;
  private helpers and module state (e.g. the shared HTTP session) live in
  their submodule, so patch e.g. `brdr.utils.http.get_http_session`.
  Names that `utils.py` only imported from elsewhere (e.g. `DOWNLOAD_LIMIT`)
  are no longer available from `brdr.utils`: import them from where they
  are defined.
- **AlignerResult** moved from `brdr/aligner.py` to the new `brdr/result.py`
  (with `RESULT_GEOMETRY_NAMES`); both stay importable from `brdr.aligner`.
  `aligner.py` shrinks from 2050 to 1210 lines.
- **Logging:** every brdr module now logs through a child of the `BRDR`
  logger (`BRDR.geometry_utils`, `BRDR.be.grb.loader`, ...; new helper
  `brdr.logger.get_logger`) instead of the root logger. Configuring `BRDR`
  (as brdrQ and `configure_console_logging` do) now covers every brdr
  message, and brdr no longer configures the root logger as a side effect
  (`logging.warning()` calls `logging.basicConfig()`).
- **Fix:** the default `date_start`/`date_end` of `is_grb_changed` and
  `get_affected_ids_by_grb_change`, and the default `year` of
  `get_collection_grb_fiscal_parcels`, were the date the module was
  imported instead of the date of the call.
- **Lint:** ruff replaces flake8 (rules in `pyproject.toml`: pyflakes,
  bugbear, logging; CI runs `ruff check .`). Fixed what it found: mutable
  default arguments, exceptions re-raised without their cause, unused
  variables.
- **Loaders:** new base class `brdr.loader.ExtentReferenceLoader` for the
  reference loaders that download the features around the thematic data
  (`GRBActualLoader`, `GRBFiscalParcelLoader`,
  `GRBSpecificDateParcelLoader`, `OGCFeatureAPIReferenceLoader`,
  `WFSReferenceLoader`, `BRKLoader`, `BeCadastralParcelLoader`,
  `BeAdministrativeBoundaryLoader`). It computes the search area (thematic
  union + `reference_buffer`, also available as `search_area()`) and checks
  that thematic data is loaded; a subclass only implements
  `_download(search_area)`. Constructor arguments and attributes are
  unchanged (`partition` and `part` are now the same on every loader). The
  OGC API and WFS loaders now check the thematic data before contacting the
  service, and all these loaders report a missing extent with the same
  message.
- **Deprecations now name their removal version** ("deprecated since brdr X
  and will be removed in brdr Y"); the schedule is kept in one place,
  `brdr.utils.common.DEPRECATIONS`, and a test fails once a removal is due:

  | deprecated | since | removed in |
  |---|---|---|
  | `brdr.aligner._get_metadata_observations_from_process_result()`, `_reverse_metadata_observations_to_brdr_observation()` | 0.17.1 | 0.20.0 |
  | `AlignerFeatureCollection.to_geojson()`, `.to_geodataframe()` | 0.18.0 | 0.20.0 |
  | `AlignerResult.get_results_as_geojson()`, `.get_results_as_geodataframe()`, `.save_results()` | 0.18.0 | 0.20.0 |
  | loader argument `_input=` | 0.18.0 | 0.20.0 |
  | processor arguments `reference_candidates=`, `reference_elements_candidates=`, `reference_union_candidates=` | 0.18.2 | 0.20.0 |
