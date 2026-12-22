# `brdr`

`brdr` is a Python library that aligns geometries to reference borders. Use it when the polygons, lines or points of
a thematic dataset (protected heritage sites, planning zones, project areas, data digitised on an older base map or
converted from another CRS, ...) do not line up with a trusted reference layer such as the Flemish GRB (parcels,
buildings, ...), Belgian or Dutch cadastral parcels, OpenStreetMap or your own GeoJSON/WFS data. `brdr` snaps their
boundaries to the reference within a `relevant_distance` you choose, or predicts the most stable distances for you.
You get back the aligned geometries, what was added and removed per feature, and metadata and evaluation labels for
quality control. Start with [Getting started](https://onroerenderfgoed.github.io/brdr/getting-started.html), or use it
without writing Python through the [command-line interface](https://onroerenderfgoed.github.io/brdr/cli.html) or from
an AI assistant via the [MCP server](https://onroerenderfgoed.github.io/brdr/mcp.html).

<!-- badges: start -->

[![PyPI - Version](https://img.shields.io/pypi/v/brdr)](https://pypi.org/project/brdr/)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.11385644.svg)](https://doi.org/10.5281/zenodo.11385644)

<!-- badges: end -->

Quick links:
- [Documentation & API Reference](https://onroerenderfgoed.github.io/brdr/)
- [Installation](#installation)
- [Predict & evaluate stable alignments](https://onroerenderfgoed.github.io/brdr/prediction-and-evaluation.html)
- [How-to recipes](https://onroerenderfgoed.github.io/brdr/how-to.html)
- [Command-line interface](https://onroerenderfgoed.github.io/brdr/cli.html)
- [MCP server](https://onroerenderfgoed.github.io/brdr/mcp.html)
- [Claude Code plugin](https://onroerenderfgoed.github.io/brdr/claude-code.html)
- [Development](#development)
- [Issues, questions, comments and contributions](#comments-and-contributions)

## Description

### Documentation/API Reference

[https://onroerenderfgoed.github.io/brdr/](https://onroerenderfgoed.github.io/brdr/)

### Intro

`brdr` is a Python package that assists in aligning geometric boundaries to reference boundaries. This is an important
task in geographic data management to enhance data quality.

* In the context of geographic data management, it is important to have accurate and consistent boundaries for a variety
  of applications such as calculating areas, analyzing spatial relationships, and visualizing and querying geographic
  information.
* When creating geographic data, it is often more efficient to derive boundaries from existing reference data rather
  than collecting new data in the field.
* `brdr` can be used to align boundaries from new data to reference data, ensuring that the boundaries are accurate and
  consistent.

### Example

The figure below shows:

* the original thematic geometry (blue),
* A reference layer (yellow-black).
* The resulting geometry after alignment with `brdr` (green)


<img src="docs/figures/example.png" width="50%">

In the animated gif below you can see the core of 'brdr' in action:
* The visualization on the left:
  * the original thematic geometry (blue),
  * A reference layer (yellow-black).
  * The resulting geometry after alignment with ``brdr`` (green)**
* The graphic on the right:
  * X-axis: Relevant distance (~distance that change is allowed), that increases
  * Y-axis: Change (%) of the resulting geometry

**brdr** will 'detect' stable situations that result in one or more predictions.
This is one of `brdr`'s core strengths -- you don't need to hand-pick the right
`relevant_distance`; `predict(...)`/`evaluate(...)` find it for you. See
[Predict & Evaluate](https://onroerenderfgoed.github.io/brdr/prediction-and-evaluation.html)
for a runnable example.
![](docs/figures/animation.gif)


### Functionalities

`brdr` provides a variety of functionalities in the Aligner-class to assist in aligning boundaries, including data-loaders, processors to make predictions and export-functionalities. Besides the generic functionalities, a range of Flanders-specific functionalities are provided.
The API reference and examples can be found at: [Documentation & API Reference](https://onroerenderfgoed.github.io/brdr/)


### Possible application fields

* Geodata-management:
    * Implementation of `brdr` in business-processes and tooling
    * Bulk geodata-alignment
    * Alignment after reprojection of data
    * Cleaning data: In a postprocessing-phase, the algorithm executes sliver-cleanup and validity-cleaning on the
      resulting geometries
    * Version management: visualise differences between versions of geodata
    * ...
* Data-Analysis: Investigate the pattern in deviation and change between thematic and reference boundaries
* Update-detection: Investigate the descriptive formula before and after alignment to check for (automatic)
  alignment of geodata
* ...

### QGIS-plugin

An implementation of `brdr` for QGIS can be found at [GitHub-brdrQ](https://github.com/OnroerendErfgoed/brdrQ/).
This QGIS-plugin provides a User Interface to align thematic data to a reference layer, showing the results in the QGIS
Table of Contents.

## Installation

You can install the latest release of `brdr` from
[GitHub](https://github.com/OnroerendErfgoed/brdr/) or
[PyPi](https://pypi.org/project/brdr/):

```bash
pip install brdr
```

`brdr` supports Python 3.11 to 3.15.

An optional command-line interface is available via the `cli` extra
(`pip install brdr[cli]`); see the
[CLI documentation](https://onroerenderfgoed.github.io/brdr/cli.html).

An optional [MCP](https://modelcontextprotocol.io) server (so Claude Desktop/Code
or any other MCP client can align, predict and evaluate geometries directly)
is available via the `mcp` extra (`pip install brdr[mcp]`); see the
[MCP documentation](https://onroerenderfgoed.github.io/brdr/mcp.html). For Claude Code,
the [brdr plugin](https://onroerenderfgoed.github.io/brdr/claude-code.html) adds skills and
this server in any project.

Network processors use `rustworkx` to speed up path searches when it is
installed, and fall back to `networkx` when it is not (for example in
WebAssembly/Pyodide, where `rustworkx` is not installed). Both give the same
results. The default backend is `"auto"`; you can also choose one explicitly:

```python
from brdr.configs import ProcessorConfig

config = ProcessorConfig(network_graph_backend="networkx")  # or "auto" / "rustworkx"
```

## Basic example

``` python
from brdr.aligner import Aligner
from brdr.geometry_utils import geom_from_wkt
from brdr.loader import DictLoader

THEME_ID = "theme_id_1"
REFERENCE_ID = "ref_id_1"

aligner = Aligner(crs="EPSG:31370")

# Load the thematic geometry you want to align.
thematic_geometries = {THEME_ID: geom_from_wkt("POLYGON ((0 0, 0 9, 5 10, 10 0, 0 0))")}
aligner.load_thematic_data(DictLoader(thematic_geometries))

# Load the reference geometry to align to.
reference_geometries = {
    REFERENCE_ID: geom_from_wkt("POLYGON ((0 1, 0 10,8 10,10 1,0 1))")
}
aligner.load_reference_data(DictLoader(reference_geometries))

# Align at a single relevant distance (the maximum distance a vertex may move).
aligner_result = aligner.process(relevant_distances=[1])

# Export as a GeoDataFrame (or aligner_result.to_gpkg(...)/.to_geojson_file(...)
# to write straight to disk) -- see the Export Guide in the full docs for more.
gdf = aligner_result.to_gdf(aligner, profile="analysis")
print(gdf[["relevant_distance", "result", "result_diff_plus", "result_diff_min"]])
```

The figure below shows an example result:

* the reference polygon (yellow-black)
* the original geometry (blue)
* the resulting (aligned) geometry (green line)
* the added zone (green squares)
* the removed zone (red squares)
  <img src="docs/figures/basic_example.png" width="100%" />

More examples can be found in [Examples](https://github.com/OnroerendErfgoed/brdr/tree/main/examples),
and a fully worked, copy-paste-ready walkthrough is in
[Getting Started](https://onroerenderfgoed.github.io/brdr/getting-started.html).

## Workflow

(see also Basic example)

To use `brdr`, follow these steps:

* Create an `Aligner`: `Aligner(crs=..., processor=SomeProcessor(ProcessorConfig(...)))`
    * crs (required): the Coordinate Reference System of your data, e.g. EPSG:3812 (Belgian Lambert 2008) or EPSG:31370 (Belgian Lambert72). There is no default and brdr does not reproject.
    * processor settings in `ProcessorConfig`, e.g.:
        * od_strategy (enum, default: `SNAP_ALL_SIDE`): Strategy to align geodata in open domain
          (not covered by reference polygons).
        * threshold_overlap_percentage (%)(0-100) (default 50)
    * aligner settings in `AlignerConfig` (`config=`), see the
      [Parameter Guide](https://onroerenderfgoed.github.io/brdr/parameter-cookbook.html)
* Load thematic data
* Load reference data
* Process (align) the thematic data with `relevant_distance` values passed to `process(...)`, `predict(...)` or `evaluate(...)`
* Results are returned:
    * Resulting geometry
    * Differences: parts that are 'different' from the original geometry (positive or negative)
    * Positive differences: parts that are added to the original geometry
    * Negative differences: parts that are removed from the original geometry
    * Relevant intersections: relevant intersecting parts of the reference geometries
    * Relevant differences: relevant differences of the reference geometries

## The `brdr`-algorithm

The algorithm for alignment is based on 2 main principles:

* Principle of intentionality: Thematic boundaries can consciously or unconsciously deviate from the reference borders.
  The algorithm should keep notice of that.
* Selective spatial conservation of shape: The resulting geometry should re-use the shape of the reference borders where
  aligned is of relevance.

The figure below shows a schematic overview of the algorithm:
![](docs/figures/algorithm.png)

The algorithm can be split into 3 main phases:

* Initialisation:
    * Deciding which reference polygons are candidate-polygons to re-use its shape.
      The reference candidate polygons are selected based on spatial intersection with the thematic geometry.
* Processing:
    * Process all candidate-reference polygons one-by-one
    * Calculate relevant zones for each candidate-reference-polygon
        * relevant intersections: zones that must be present in the final result
        * relevant differences: zones that must be excluded from the final result
          ![](docs/figures/relevant_zones.png)
    * Evaluate each candidate based on their relative zones: which parts must be kept and which parts must be excluded
      ![](docs/figures/evaluate_candidates.png)
    * Union all kept parts to recompose a resulting geometry
* Post-processing:
    * Validation/correction of differences between the original input geometry and the composed intermediate resulting
      geometry after processing the algorithm
    * Technical validation of inner holes and multipolygons that are created by processing the algorithm
    * Clean-up slivers
    * Make the resulting geometry valid

RESULT:

A new resulting output geometry, aligned to the reference-polygons

## Motivation & citation

A more in-depth description of the algorithm can be found in the following article (in dutch):

- Dieussaert, K., Vanvinckenroye, M., Vermeyen, M., & Van Daele, K. (2024). Grenzen verleggen.
  Automatische correcties van geografische afbakeningen op verschuivende
  onderlagen *Onderzoeksrapporten Agentschap Onroerend Erfgoed*,
    332. <https://doi.org/10.55465/SXCW6218>.

## Comments and contributions

We would love to hear from you and your experiences with
`brdr` or its sister project [`brdrQ`](https://github.com/OnroerendErfgoed/brdrQ).
The [discussions forum](https://github.com/OnroerendErfgoed/brdr/discussions/) is the place to be when:

- You have any questions on using `brdr` or `brdrQ` or their
  applicability to your use cases
- Want to share your experiences with the library
- Have any suggestions for improvements or feature requests

If you have discovered a bug in the `brdr` library you can report it here:

<https://github.com/OnroerendErfgoed/brdr/issues>

We try to keep the list of issues as clean as possible. If
you're unsure whether something is a bug, or whether the bug is in `brdr`
or `brdrQ`, we encourage you to go through the [discussions forum](https://github.com/OnroerendErfgoed/brdr/discussions)
first.

## Development

Quick reference:

```sh
# Regenerate the pinned requirements files from pyproject.toml
PIP_COMPILE_ARGS="-v --strip-extras --no-header --resolver=backtracking --no-emit-options --no-emit-find-links"
pip-compile $PIP_COMPILE_ARGS
pip-compile $PIP_COMPILE_ARGS -o requirements-dev.txt --all-extras

# Run the test suite with coverage
python -m pytest --cov=brdr tests --cov-report term-missing
```

A Docker-based proof-of-concept (demo mapviewer + `brdr`-webservice) is available at
[brdr-webservice](https://github.com/dieuska/brdr-webservice).

## Acknowledgement

This software was created by [Athumi](https://athumi.be/en/), the Flemish data utility company,
and [Flanders Heritage Agency](https://www.onroerenderfgoed.be/flanders-heritage-agency).

![https://athumi.be/en/](docs/figures/athumi_logo-250x84.png)
![https://www.onroerenderfgoed.be/flanders-heritage-agency](docs/figures/Vlaanderen_is_erfgoed-250x97.png)
