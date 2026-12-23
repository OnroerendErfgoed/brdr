"""
The algorithm pages ``docs/algorithms/snap.qmd``, ``aligner-processor.qmd`` and
``postprocessing.qmd`` (issue #455) name the function behind every step and
state some behaviour. Besides the name check of ``test_docs_algorithms.py``
(which covers every page), this module checks that

* the functions named in the "Where in the code" tables live where the table
  says (module or class);
* every `ProcessRemark`, `SnapStrategy` and processor class is described on
  the page that must describe it, so a new member cannot be added unnoticed;
* the behaviour the pages describe holds (dispatcher fallback, area limit,
  the width rule of the post-processing, the early returns, the line path).

Constructed data only: no network, no data files.
"""

from pathlib import Path

import pytest
from shapely import GeometryCollection
from shapely.geometry import LineString, Point, Polygon, box

import brdr.geometry.convert
import brdr.geometry.normalize
import brdr.geometry.operations
import brdr.geometry.shapes
import brdr.geometry.snap
import brdr.geometry.validity
import brdr.processor as processors
from brdr.aligner import Aligner
from brdr.configs import AlignerConfig, ProcessorConfig
from brdr.constants import REMARK_FIELD_NAME
from brdr.enums import ProcessRemark, SnapStrategy
from brdr.loader import DictLoader
from brdr.processor import (
    AlignerGeometryProcessor,
    BaseProcessor,
    DieussaertGeometryProcessor,
    NetworkGeometryProcessor,
    SnapGeometryProcessor,
)

ROOT = Path(__file__).resolve().parents[1]
PAGES_DIR = ROOT / "docs" / "algorithms"
FIGURES = PAGES_DIR / "_figures"
SNAP = (PAGES_DIR / "snap.qmd").read_text(encoding="utf-8")
ALIGNER = (PAGES_DIR / "aligner-processor.qmd").read_text(encoding="utf-8")
POST = (PAGES_DIR / "postprocessing.qmd").read_text(encoding="utf-8")
INDEX = (PAGES_DIR / "index.qmd").read_text(encoding="utf-8")

CRS = "EPSG:31370"
MITRE = 10
CD = 0.01
REFERENCE = {"A": box(0, 0, 20, 20), "B": box(20, 0, 40, 20)}
THEMATIC = box(0.5, 0.4, 20.8, 21.2)


# ----------------------------------------------------------- the pages' claims
def test_index_links_all_algorithm_pages():
    """Every page of the folder that exists is in the index table."""
    for page in PAGES_DIR.glob("*.qmd"):
        if page.name == "index.qmd":
            continue
        assert f"]({page.name})" in INDEX, f"{page.name} is not in index.qmd"


def test_the_figure_script_exists_and_is_named_on_the_pages():
    script = FIGURES / "make_snap_aligner_postprocessing_figures.py"
    assert script.exists()
    for text in (SNAP, ALIGNER, POST):
        assert script.name in text


def test_page_sections_exist():
    # the template sections of the algorithm pages
    for text in (SNAP, ALIGNER, POST):
        for heading in (
            "## Purpose and when to",
            "## Inputs and parameters that matter",
            "## Step by step",
            "## Flow diagram",
            "## Worked example",
            "## Edge cases and remarks",
            "## Limitations",
            "## Where in the code",
        ):
            assert heading in text, heading


def test_the_snap_page_names_every_snap_strategy():
    for strategy in SnapStrategy:
        assert strategy.name in SNAP, strategy.name


def test_the_aligner_page_names_every_processor():
    for name in processors.__all__:
        if name == "BaseProcessor":
            continue
        assert name in ALIGNER, name


def test_the_postprocessing_page_describes_every_remark():
    """Regression #455: a new ProcessRemark must be added to the table."""
    for remark in ProcessRemark:
        assert f"`{remark.name}`" in POST, remark.name


def _geometry_function(name):
    """The function `name` from whichever `brdr.geometry` module defines it."""
    modules = (
        brdr.geometry.convert,
        brdr.geometry.normalize,
        brdr.geometry.operations,
        brdr.geometry.shapes,
        brdr.geometry.snap,
        brdr.geometry.validity,
    )
    for module in modules:
        if name in vars(module):
            return vars(module)[name]
    raise AssertionError(f"{name} is not defined in brdr.geometry")


def test_functions_are_where_the_code_tables_say():
    # snap.qmd: "brdr/geometry/" modules and "brdr/processor/base.py" rows
    for name in (
        "snap_geometry_to_reference",
        "_snap_point_to_reference",
        "_snap_line_to_reference",
        "_snap_polygon_to_reference",
        "_refine_multiline_near_reference_vertices",
        "_refine_multipolygon_near_reference_vertices",
        "_refine_line_near_reference_vertices",
        "_get_snapped_point",
        "_snapped_point_by_snapstrategy",
        "_get_reference_vertex_priority_sets",
        "_get_ref_objects",
        "_get_snapped_coordinates",
        "_get_sublinestring_coordinates",
        "_get_line_substring",
        # postprocessing.qmd
        "get_shape_index",
        "geometric_equality",
        "buffer_neg_pos",
        "fill_and_remove_gaps",
        "ensure_valid",
        "ensure_valid_output",
    ):
        assert callable(_geometry_function(name)), name
        assert f"`{name}`" in SNAP + POST, name
    for name in (
        "check_area_limit",
        "local_polygonal_reference_union",
        "_calculate_inner_outer",
        "_create_virtual_reference",
        "_postprocess_preresult",
        "_postprocess_returns_input",
        "_delegate",
        "process",
    ):
        assert callable(getattr(BaseProcessor, name)), name
    for name in (
        "_process_core",
        "uses_reference_elements",
        "preselect_reference_union",
    ):
        assert name in vars(SnapGeometryProcessor), name
    for name in (
        "_process_core",
        "uses_reference_elements",
        "preselect_reference_union",
        "plan_distance_groups",
        "derive_process_result",
    ):
        assert name in vars(AlignerGeometryProcessor), name


# ------------------------------------------------------- the dispatcher's rules
def _aligner(processor, thematic, reference):
    aligner = Aligner(
        crs=CRS, processor=processor, config=AlignerConfig(max_workers=-1)
    )
    aligner.load_thematic_data(DictLoader({"t": thematic}))
    aligner.load_reference_data(DictLoader(reference))
    return aligner


def _spy_calls(monkeypatch):
    calls = []
    for cls in (DieussaertGeometryProcessor, NetworkGeometryProcessor):
        original = cls.process

        def spy(self, _original=original, _name=cls.__name__, **kwargs):
            calls.append(_name)
            return _original(self, **kwargs)

        monkeypatch.setattr(cls, "process", spy)
    return calls


def test_dispatcher_polygon_on_polygons_runs_dieussaert_only(monkeypatch):
    calls = _spy_calls(monkeypatch)
    aligner = _aligner(AlignerGeometryProcessor(ProcessorConfig()), THEMATIC, REFERENCE)
    result = aligner.process([2.0]).results["t"][2.0]["result"]
    assert calls == ["DieussaertGeometryProcessor"]
    # parcel A: the worked example of the pipeline page
    assert result.symmetric_difference(REFERENCE["A"]).area < 1e-6


def test_dispatcher_line_runs_network(monkeypatch):
    calls = _spy_calls(monkeypatch)
    road = LineString([(0, 0), (12, 0), (20, 8), (30, 8)])
    wavy = LineString([(0, 0.8), (6, -0.7), (12, 0.6), (17, 5.2), (21, 8.7), (30, 7.3)])
    aligner = _aligner(AlignerGeometryProcessor(ProcessorConfig()), wavy, {"r": road})
    result = aligner.process([2.0]).results["t"][2.0]["result"]
    assert calls == ["NetworkGeometryProcessor"]
    assert result.hausdorff_distance(road) < 0.01  # follows the road


def test_dispatcher_falls_back_to_network_for_a_polygon_on_lines(monkeypatch):
    """Dieussaert raises BrdrConfigError (a ValueError) for a line reference;
    the dispatcher catches it and Network runs (aligner-processor.qmd)."""
    calls = _spy_calls(monkeypatch)
    ring = LineString([(0, 0), (0, 20), (20, 20), (20, 0)])
    aligner = _aligner(
        AlignerGeometryProcessor(ProcessorConfig()), THEMATIC, {"r": ring}
    )
    result = aligner.process([2.0]).results["t"][2.0]["result"]
    assert calls == ["DieussaertGeometryProcessor", "NetworkGeometryProcessor"]
    # follows the line on three sides; the south side (no line) is as drawn
    assert result.area == pytest.approx(392.0)


def test_dieussaert_alone_does_not_fall_back():
    from brdr.errors import BrdrConfigError

    ring = LineString([(0, 0), (0, 20), (20, 20), (20, 0)])
    aligner = _aligner(
        DieussaertGeometryProcessor(ProcessorConfig()), THEMATIC, {"r": ring}
    )
    with pytest.raises(BrdrConfigError):
        aligner.process([2.0])


def test_dispatcher_distance_zero_and_area_limit(monkeypatch):
    calls = _spy_calls(monkeypatch)
    aligner = _aligner(AlignerGeometryProcessor(ProcessorConfig()), THEMATIC, REFERENCE)
    result = aligner.process([0]).results["t"][0]
    assert result["result"].equals(THEMATIC)
    assert result["properties"][REMARK_FIELD_NAME] == [ProcessRemark.RESULT_UNCHANGED]
    assert calls == []

    # too large: raised before the try block: no fallback, result is None
    aligner = _aligner(
        AlignerGeometryProcessor(ProcessorConfig(area_limit=10)),
        box(0, 0, 20, 20),
        REFERENCE,
    )
    assert aligner.process([1.0]).results["t"][1.0] is None
    assert calls == []


def test_dispatcher_geometrycollection_is_not_supported():
    processor = AlignerGeometryProcessor(ProcessorConfig())
    aligner = _aligner(processor, box(0, 0, 5, 5), REFERENCE)
    with pytest.raises(ValueError, match="GeometryCollection"):
        processor._process_core(
            correction_distance=CD,
            reference_data=aligner.reference_data,
            input_geometry=GeometryCollection([Point(0, 0), box(0, 0, 1, 1)]),
            mitre_limit=MITRE,
            relevant_distance=1.0,
        )


# ------------------------------------------------- the post-processing's rules
def _post(pre, thematic, rd, od_union=None):
    processor = DieussaertGeometryProcessor(ProcessorConfig())
    union = od_union if od_union is not None else box(-30, -30, 60, 60)
    return processor._postprocess_preresult(
        pre, thematic, None, None, rd, union, MITRE, CD
    )


@pytest.mark.parametrize(
    "width, expected_area",
    [
        (1.98, 439.6),  # narrower than rd = 2: kept
        (2.0, 400.0),  # as wide as rd: undone
        (5.0, 400.0),  # wider: undone
    ],
)
def test_postprocess_undoes_an_added_strip_that_is_not_narrower_than_rd(
    width, expected_area
):
    thematic = box(0, 0, 20, 20)
    out = _post(thematic.union(box(20, 0, 20 + width, 20)), thematic, 2.0)
    assert out["result"].area == pytest.approx(expected_area)


def test_postprocess_the_worked_example_of_the_page():
    thematic = box(0, 0, 20, 20)
    pre = (
        thematic.difference(box(5, 5, 6.5, 6.5))  # hole 1.5 m
        .difference(box(10, 10, 14, 14))  # hole 4 m
        .union(box(20, 0, 21, 20))  # strip 1 m
        .union(box(-6.5, 5, -5, 6.5))  # island 1.5 m
        .union(box(-14, 8, -9, 13))  # island 5 m
    )
    assert pre.area == pytest.approx(429.0)
    out = _post(pre, thematic, 2.0)
    assert out["result"].area == pytest.approx(420.0)  # input + the 1 m strip
    assert out["result"].geom_type == "Polygon"
    out = _post(pre, thematic, 0.5)
    assert out["result"].area == pytest.approx(400.0)  # everything is wider


def test_postprocess_early_returns_hand_back_the_input():
    thematic = box(0, 0, 20, 20)
    out = _post(box(0, 0, 20, 20.005), thematic, 1.0)
    assert out["properties"][REMARK_FIELD_NAME] == [ProcessRemark.RESULT_UNCHANGED]
    assert out["result"].equals(thematic)
    assert out["result_diff"].is_empty and out["result_relevant_diff"].is_empty

    circle = Point(0, 0).buffer(10)
    out = _post(circle.buffer(1), circle, 1.0)
    assert out["properties"][REMARK_FIELD_NAME] == [ProcessRemark.INPUT_CIRCLE]
    assert out["result"].equals(circle)


def test_postprocess_empty_and_wrong_type_give_an_empty_result():
    thematic = box(0, 0, 20, 20)
    for pre, th in (
        (Polygon(), thematic),
        (thematic, LineString([(0, 0), (5, 5)])),
    ):
        out = _post(pre, th, 1.0)
        assert out["result"].is_empty
        assert out["properties"][REMARK_FIELD_NAME] == [
            ProcessRemark.INVALID_EMPTY_RETURNED
        ]
    assert _post(Polygon(), thematic, 1.0)["result_diff_min"].area == pytest.approx(400)


def test_postprocess_line_path_is_not_cleaned_and_has_no_remark():
    line = LineString([(0, 0.5), (10, 0.7), (20, 0.4)])
    pre = LineString([(0, 0), (10, 0), (20, 0)])
    out = _post(pre, line, 1.0)
    assert out["result"].equals(pre)
    assert out["result_diff_plus"].equals(pre)
    assert out["result_diff_min"].equals(line)
    assert out["properties"][REMARK_FIELD_NAME] == []
    # an unchanged line: empty differences, still no remark
    out = _post(line, line, 1.0)
    assert out["result_diff"].is_empty
    assert out["properties"][REMARK_FIELD_NAME] == []


# ------------------------------------------------------------ the Snap page
def test_snap_worked_example_numbers():
    """snap.qmd: the table of areas and the vertex counts of the example."""
    expected = {0.3: 422.24, 0.5: 435.86, 1.0: 424.61, 2.0: 400.0}
    aligner = _aligner(SnapGeometryProcessor(ProcessorConfig()), THEMATIC, REFERENCE)
    results = aligner.process(list(expected)).results["t"]
    for rd, area in expected.items():
        assert results[rd]["result"].area == pytest.approx(area, abs=0.01), rd


def test_snap_prefers_a_vertex_over_a_nearer_edge_point():
    """snap.qmd, "Points and lines": (0.5 0.5) next to the line (0 0)-(20 0)
    goes to the vertex (0 0) at rd = 1, not to the edge point (0.5 0)."""
    reference = {"l": LineString([(0, 0), (20, 0)])}
    aligner = _aligner(
        SnapGeometryProcessor(ProcessorConfig()), Point(0.5, 0.5), reference
    )
    results = aligner.process([0.4, 1.0]).results["t"]
    assert (results[0.4]["result"].x, results[0.4]["result"].y) == (0.5, 0.5)
    assert (results[1.0]["result"].x, results[1.0]["result"].y) == (0.0, 0.0)
    aligner = _aligner(
        SnapGeometryProcessor(
            ProcessorConfig(snap_strategy=SnapStrategy.NO_PREFERENCE)
        ),
        Point(0.5, 0.5),
        reference,
    )
    snapped = aligner.process([1.0]).results["t"][1.0]["result"]
    assert (snapped.x, snapped.y) == (0.5, 0.0)  # nearest point on the line


def test_snap_snaps_interior_rings():
    """snap.qmd, edge cases: a hole 0.3 m off the reference hole is snapped onto
    it by Snap, as by Dieussaert (#468; Snap used to keep it as drawn)."""
    outer = box(0, 0, 20, 20).exterior.coords
    thematic = Polygon(outer, [box(5.3, 5.3, 8.3, 8.3).exterior.coords])
    reference = {"A": Polygon(outer, [box(5, 5, 8, 8).exterior.coords])}
    snap = _aligner(SnapGeometryProcessor(ProcessorConfig()), thematic, reference)
    hole = snap.process([1.0]).results["t"][1.0]["result"].interiors[0]
    assert tuple(round(b, 2) for b in hole.bounds) == (5.0, 5.0, 8.0, 8.0)
    die = _aligner(DieussaertGeometryProcessor(ProcessorConfig()), thematic, reference)
    hole = die.process([1.0]).results["t"][1.0]["result"].interiors[0]
    assert tuple(round(b, 2) for b in hole.bounds) == (5.0, 5.0, 8.0, 8.0)
