# brdr documentation

The documentation site (<https://onroerenderfgoed.github.io/brdr/>) is built with
[great-docs](https://posit-dev.github.io/great-docs/) (Posit) from the Quarto pages in this
folder and the docstrings of the `brdr` package (API reference). Configuration, navbar and
API reference sections are in `great-docs.yml`; the Onroerend Erfgoed styling is in
`static/custom.scss`. It replaced quartodoc (#334).

## Build locally

You need Python >= 3.11 and [Quarto](https://quarto.org/docs/download/) >= 1.9.18 (CI uses
1.11.10). Use a separate virtual environment, from the repository root:

```sh
python -m venv /path/outside/repo/brdr-docs
/path/outside/repo/brdr-docs/bin/pip install -r docs/requirements.txt
/path/outside/repo/brdr-docs/bin/pip install -e ".[viz]"
/path/outside/repo/brdr-docs/bin/python -m ipykernel install --user
/path/outside/repo/brdr-docs/bin/great-docs build
```

(on Windows: `Scripts\` instead of `bin/`; if `python` is QGIS's interpreter, call the venv's
Python and unset `PYTHONHOME`/`PYTHONPATH`.)

The site is written to `docs/_site/` (open `docs/_site/index.html`). `great-docs build`
runs the examples and takes about 20 minutes; add `--no-execute` to skip the code cells
(about 6 minutes, for checking structure, navbar and links), and `--watch` to serve the site
and rebuild on changes. `docs/_quarto/` and `docs/_site/` are generated: do not commit them.

CI: `.github/workflows/publish.yml` builds the site and deploys it to GitHub Pages when a
GitHub release is published (see "Release procedure" in `CLAUDE.md`); started by hand with
`build_only` it only builds and uploads the site as a workflow artifact.

## Notes

- Pages (`*.qmd`) in this folder are published at their own name (same URLs as before); a new
  page only needs an entry in the navbar of `great-docs.yml` if it should be in the menu.
- `docs/algorithms/` and `docs/examples/` are great-docs *sections* (`sections:` in
  `great-docs.yml`). The algorithm pages have a sidebar of their own whose groups and order
  are `sidebar_groups`; a new algorithm page must be added there (a test checks it).
- A new public class or function goes into a `reference:` section of `great-docs.yml`.
- Files that are only referenced from a stylesheet or a shortcode (fonts) must be listed
  under `site_root.files`.
- `llms.txt` is hand-written and published unchanged at the site root; great-docs also
  generates `llms-full.txt` from the API reference in its build folder.
- great-docs is pre-1.0 and its configuration can change between minor versions: the version
  is pinned in `requirements.txt`.
- The dropdown menus of the navbar need the overflow fix at the end of `static/custom.scss`
  (great-docs makes the navbar list a scroll container, which clips the menus).
