# CLAUDE.md

Guidance for Claude Code (and other coding agents) working in this repository.
For *using* the brdr API, see the skills in `.claude/skills/` (`brdr-usage`,
`brdr-mcp-ops`) and the docs at <https://onroerenderfgoed.github.io/brdr/>.

## What brdr is

A Python library (>= 3.11) that aligns thematic geometries (polygons, lines,
points) to reference borders (GRB, cadastral, OSM, ...) within a
`relevant_distance`. Sister project: the QGIS plugin
[brdrQ](https://github.com/OnroerendErfgoed/brdrQ), the main consumer of this
library: keep public API changes backwards compatible or deprecate them.

## Layout

- `brdr/aligner.py`: `Aligner` (process / predict / evaluate), the main entry point
- `brdr/series_runner.py`: `SeriesRunner`, the loop behind `Aligner.process` (threads, feedback flush, failures);
  depends on processor, descriptor, data and config, never on `brdr.aligner`
- `brdr/processor/`: geometry processors (`base/` template package; `dieussaert/`,
  `network`, `snap`, `anchor`, `topology`, `aligner_geometry`). New processors
  only implement `_process_core` and get one `ProcessorSpec` in
  `brdr/processor_registry.py` (see "Adding a processor")
- `brdr/configs.py`: `ProcessorConfig` / `AlignerConfig` dataclasses
- `brdr/loader.py`, `brdr/be/`, `brdr/nl/`, `brdr/osm/`: thematic and reference loaders
- `brdr/geometry_utils.py`, `brdr/graph/` (`graph_utils.py` is a facade), `brdr/topo_utils.py`: geometry and graph helpers
- `brdr/predictor.py`, `brdr/evaluator.py`, `brdr/utils/metrics.py`: prediction / stability detection
- `brdr/ops.py`, `brdr/cli/`, `brdr/mcp_server/`: shared operations behind the CLI and MCP server
- `.claude/skills/`: the skills (source of truth); `plugins/brdr/` is the installable
  Claude Code plugin, its `skills/` a copy made by `python tools/sync_claude_skills.py`
- `tests/`: pytest suite; `docs/`: [great-docs](https://posit-dev.github.io/great-docs/) site (Quarto pages + API reference, config in `docs/great-docs.yml`); `examples/`: runnable examples

## Branches and pull requests

- `main` = released code. `development` = integration branch.
- Feature/fix branches start from `development` and PRs target `development`,
  never `main`. Release PRs (`release/x.y.z` -> `main`) are done by maintainers.
- One issue per PR; reference it with `Closes #<n>`. Open agent PRs as draft.
- Issues labelled `agent-ready` have acceptance criteria in their
  "Triage" section; `needs-info` issues wait for a maintainer answer: do not
  start those.

## Release procedure (maintainers)

1. Merge the release PR (`release/x.y.z` -> `main`); `version` in
   `pyproject.toml` and `brdr/__init__.py` is `x.y.z`, and the
   `# x.y.z (unreleased)` heading in `CHANGES.md` loses its `(unreleased)`.
   The plugin `version` in `plugins/brdr/.claude-plugin/plugin.json` and in
   `.claude-plugin/marketplace.json` is bumped too (`tests/test_claude_plugin.py`).
   `CITATION.cff` (`version`, check `date-released`) and the pinned example version in
   `docs/mcp.qmd` are bumped too.
2. Upload the package to PyPI.
3. Create a GitHub release with tag `x.y.z` on `main`.

The docs (<https://onroerenderfgoed.github.io/brdr/>) publish automatically
when the GitHub release is published (`.github/workflows/publish.yml`): they
are built from the release tag, with brdr installed from that checkout, so they
match the released code. Pushes to `main` or `development` do not publish the
docs.

- Pre-releases (marked "pre-release" on GitHub) do not publish the docs. After
  promoting a pre-release to a full release, run the workflow by hand.
- To rebuild the docs by hand (failed run, promoted pre-release, older tag):
  Actions -> "Publish docs (great-docs) to GitHub Pages" -> Run workflow, with an
  optional tag (empty = latest release).
- Dry run (build only, no deploy): run the same workflow with `build_only`
  checked. Without a tag it builds the branch you started the run on (use it to
  check a docs change); the site is uploaded as the workflow artifact
  `brdr-docs-site`. The build runs the examples and takes about 20 minutes.
- Known gap: the docs follow the GitHub release, not PyPI. Upload to PyPI
  before creating the GitHub release, otherwise the docs describe a version
  that `pip install brdr` does not deliver yet.

## Development commands

```sh
pip install -e ".[dev]"            # or: pip-sync requirements-dev.txt && pip install -e . --no-deps
python -m pytest -q                # full suite
python -m pytest -m "not native and not network and not slow"   # CI fast lane
black --check .                    # formatting (black, NOT ruff format)
ruff check .                       # lint (rules in pyproject.toml)
great-docs build --no-execute      # docs site -> docs/_site (needs Quarto >= 1.9.18, docs/requirements.txt; see docs/README.md)
```

CI (`.github/workflows/python-package.yml`) runs black, ruff and the fast lane
on PRs; the full matrix (3.11-3.15) runs on push. Run black and ruff on the
files you change before committing.

Windows/QGIS note: if `python` on PATH is QGIS's interpreter (errors like
`SRE module mismatch`), use a project virtualenv and unset `PYTHONHOME` /
`PYTHONPATH` when calling it. When working in a git worktree with a venv from
another checkout, check `python -c "import brdr; print(brdr.__file__)"` points
at the worktree.

## Tests

- The suite must run offline: `tests/conftest.py` blocks HTTP via `responses`.
  Mock every service call (see `tests/conftest.py`, `tests/test_coverage_gaps.py`);
  mark genuinely live tests with `@pytest.mark.network`.
- Add a regression test for every bug fix; for algorithm changes, show that
  existing results are unchanged (A/B) or explain the differences in the PR.

### How to write a good brdr test

Background and audit: [#412](https://github.com/OnroerendErfgoed/brdr/issues/412).
Assert what must stay true, not what today's algorithm happens to output.

- Assert geometric properties with tolerances: valid, non-empty, Hausdorff or
  symmetric difference below x, no gaps/overlaps, inside a buffer.
  Do: `assert result.is_valid and hausdorff(result, thematic) <= rd`.
  Don't: `assert result.wkt == "POLYGON ((...))"`, vertex order, `area == 123.4`
  or `len(results) == 9` (adding a result field would break it).
- A golden value gets a comment saying where it comes from and which regression
  it guards. Exact values are fine for constructed data (50 unit boxes: area 50).
- Never mutate shared mock data (module-level responses in `tests/testdata/`):
  `deepcopy` before you `pop`/`update`. A test must pass alone and in any order.
- Mock HTTP per test and assert the request (URL, collection, filter) when the
  parameter matters; a mock that ignores the URL proves nothing about it.
  Thematic test data must overlap the mocked reference data, or the test aligns
  against nothing.
- No `date.today()` / `datetime.now()` against recorded data: use fixed dates.
- A test must be able to fail. Don't: `assert True`, `is not None` on a value
  that is always set, `isinstance`-only checks, print-only tests. Ask: would an
  identity function or an empty result pass?
- Don't pin internals: call counts of private helpers, private cache sizes,
  constants that should scale with `relevant_distance`.
- Markers (`native`, `network`, `slow`) say what a test does, not where its file
  lives: put `@pytest.mark.<x>` on the test or class that needs it (after #425;
  until then `tests/conftest.py` still adds some by file name). A mocked test is
  not `network`. Unmarked tests run in the CI fast lane: keep them fast.
- A test that exists because of a bug names the issue in its docstring:
  `"""Regression #123: ..."""`.

## Refactor safety net

For moves, splits and Aligner refactors (#454):

- `tests/test_public_imports.py` checks every public name in
  `tests/public_imports.json` is still importable from its module path. After
  adding modules or deliberately removing names, run
  `python tools/gen_public_imports.py` and commit the result.
- `tests/test_processor_pickle.py` (pickle/deepcopy of every processor) and
  `tests/test_layering.py` (`brdr.processor` must not import `brdr.aligner`).
- `python tools/benchmark.py` prints best-of-N timings and a results checksum per
  processor. Run it before and after a change and put both outputs in the PR body
  (compare on the same machine; checksums must match).

### brdrQ smoke recipe (no real QGIS profile touched)

brdrQ (`OnroerendErfgoed/brdrQ`) is the main consumer, so check it against the
branch under test. Clone or use a checkout of brdrQ, then run its smoke tests with
the branch first on `PYTHONPATH`, which wins over the brdr in the user site:

```sh
cd <brdrQ checkout>
PYTHONPATH=<brdr worktree root> <qgis python> -m pytest -q -p no:cacheprovider \
  plugin/brdrq/test/test_init.py plugin/brdrq/test/test_toolbar.py \
  plugin/brdrq/test/test_utils.py plugin/brdrq/test/test_brdrqdockwidgetfeaturealigner.py \
  plugin/brdrq/test/test_module_importer.py plugin/brdrq/test/test_correction_layer.py
```

`<qgis python>` is the QGIS interpreter (on Windows `python-qgis.bat` of a QGIS
install; in CI the QGIS docker image). First confirm in the same shell that
`python -c "import brdr; print(brdr.__file__)"` prints the branch path. Never
`pip install` into the QGIS Python or user site: that changes a real QGIS
installation. Without QGIS at all, at least `grep` brdrQ for the brdr names it
imports (`from brdr...`) and check each is still importable on the branch.

## CHANGES.md

- Oldest version first: new entries go at the **bottom** of the file.
- Unreleased work goes in a section `# <next version> (unreleased)` (currently
  `# 0.21.0 (unreleased)`); create it at the bottom if it does not exist yet.
- Use the `###` sub-headings of earlier releases (`### Fixes`,
  `### Behaviour changes`, `### Performance`, `### Structure and API`,
  `### Docs and tooling`) and reference issues as `[#123]`.

## Adding a processor

1. `brdr/processor/<name>.py`: class with `processor_id` and `_process_core`.
2. One `ProcessorSpec` line in `brdr/processor_registry.py`: `ProcessorID`,
   `ProcessorChoice` (CLI/MCP), `build_processor` and `resolve_processor_id` derive
   from it. Ids are persisted in metadata: never change one.
3. Export in `brdr/processor/__init__.py`; API reference in `docs/great-docs.yml`.
4. Docs: `docs/processor-selection.qmd`, `docs/algorithms/<name>.qmd` (+ `index.qmd`),
   `docs/cli.qmd`, both skills in `.claude/skills/` then `tools/sync_claude_skills.py`.
5. `python tools/gen_public_imports.py`.

`tests/test_processor_registry.py` checks the registration and the docs/skills.
Processors outside the repo use `brdr.processor.registry.register_processor`.

## Conventions

- Coordinates are in a projected CRS in meters; brdr does not reproject.
- Keep `brdr` core free of new required dependencies; optional features go
  behind extras (`cli`, `mcp`, `viz`, `parquet`).
- Deprecations name their removal version and are registered in
  `brdr.utils.common.DEPRECATIONS`.
- Public functions get numpy-style docstrings; add new public API to the
  `reference:` sections in `docs/great-docs.yml`.
- Code, comments, docs, commit messages and issues are in English.
