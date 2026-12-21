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
- `brdr/processor/`: geometry processors (`base.py` template; `dieussaert`,
  `network`, `snap`, `anchor`, `topology`, `aligner_geometry`). New processors
  only implement `_process_core`
- `brdr/configs.py`: `ProcessorConfig` / `AlignerConfig` dataclasses
- `brdr/loader.py`, `brdr/be/`, `brdr/nl/`, `brdr/osm/`: thematic and reference loaders
- `brdr/geometry_utils.py`, `brdr/graph_utils.py`, `brdr/topo_utils.py`: geometry and graph helpers
- `brdr/predictor.py`, `brdr/evaluator.py`, `brdr/utils/metrics.py`: prediction / stability detection
- `brdr/ops.py`, `brdr/cli/`, `brdr/mcp_server/`: shared operations behind the CLI and MCP server
- `tests/`: pytest suite; `docs/`: Quarto + quartodoc site; `examples/`: runnable examples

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
  Actions -> "Publish Quarto site to GitHub Pages" -> Run workflow, with an
  optional tag (empty = latest release).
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

## CHANGES.md

- Oldest version first: new entries go at the **bottom** of the file.
- Unreleased work goes in a section `# <next version> (unreleased)` (currently
  `# 0.20.0 (unreleased)`); create it at the bottom if it does not exist yet.
- Use the `###` sub-headings of earlier releases (`### Fixes`,
  `### Behaviour changes`, `### Performance`, `### Structure and API`,
  `### Docs and tooling`) and reference issues as `[#123]`.

## Conventions

- Coordinates are in a projected CRS in meters; brdr does not reproject.
- Keep `brdr` core free of new required dependencies; optional features go
  behind extras (`cli`, `mcp`, `viz`, `parquet`).
- Deprecations name their removal version and are registered in
  `brdr.utils.common.DEPRECATIONS`.
- Public functions get numpy-style docstrings; add new public API to the
  quartodoc section in `docs/_quarto.yml`.
- Code, comments, docs, commit messages and issues are in English.
