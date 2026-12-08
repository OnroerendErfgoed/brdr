"""Command-line interface for `brdr` (optional `brdr[cli]` extra).

Importing this package does not import `typer`; that only happens inside
`brdr.cli.app`, which is only reached via the `brdr` console script or an
explicit `import brdr.cli.app`. Plain `pip install brdr` therefore never
requires the `cli` extra to be installed.
"""
