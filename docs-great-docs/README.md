# great-docs proof of concept (#334)

Builds the existing brdr docs (`docs/`) with [great-docs](https://posit-dev.github.io/great-docs/)
instead of quartodoc. Nothing here is used by the live site:
`.github/workflows/publish.yml` still builds `docs/` with quartodoc and is unchanged.

- `great-docs.yml`: counterpart of `docs/_quarto.yml` (reference sections, navbar, theme).
- `build_poc.py`: copies `docs/` into `_great_docs_stage/` (git-ignored), drops the
  quartodoc-only files, adds `great-docs.yml` and runs `great-docs build`.
- `.github/workflows/docs-great-docs-poc.yml`: manual (`workflow_dispatch`) build that only
  uploads the site as a workflow artifact. It never deploys.

Local build (scratch venv, never the main one; needs Quarto >= 1.9.18):

```sh
pip install "great-docs==0.18.0" notebook ipykernel && pip install -e ".[viz]"
python docs-great-docs/build_poc.py      # site in _great_docs_stage/_site
```

Findings and recommendation: see the comment on issue #334.
