"""Figures and printed numbers for the algorithm pages ``snap.qmd``,
``aligner-processor.qmd`` and ``postprocessing.qmd`` (issue #455).

Run from the repository root (needs brdr and matplotlib)::

    python docs/algorithms/_figures/make_snap_aligner_postprocessing_figures.py
    python docs/algorithms/_figures/make_snap_aligner_postprocessing_figures.py snap

Everything is computed with brdr itself from small made-up scenes in metres (no
network, no data files). The scene of ``make_figures.py`` (two reference parcels
A and B and a thematic polygon drawn about half a metre off) is reused for the
Snap page. Intermediate steps are computed with the functions the pages name,
and the script asserts that recombining them gives what ``Aligner.process``
gives and that the numbers quoted on the pages hold, so it fails when the
algorithm changes and the pages need an update.
"""

from __future__ import annotations

import os
import sys

# Use the brdr of this checkout, also when another version is installed.
sys.path.insert(
    0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
)

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from shapely import GeometryCollection, get_parts  # noqa: E402
from shapely.geometry import LineString, MultiPoint, Point, Polygon, box  # noqa: E402

from make_figures import (  # noqa: E402
    C_DIFF,
    C_INTER,
    C_MIN,
    C_PLUS,
    C_REF,
    C_RESULT,
    C_THEME,
    CD,
    CRS,
    MITRE,
    REFERENCE,
    THEMATIC,
    VIEW_A,
    draw,
    draw_references,
    make_aligner,
    panel,
    result_at,
)

from brdr.aligner import Aligner  # noqa: E402
from brdr.configs import AlignerConfig, ProcessorConfig  # noqa: E402
from brdr.enums import ProcessRemark, SnapStrategy  # noqa: E402
from brdr.geometry_utils import (  # noqa: E402
    _refine_multipolygon_near_reference_vertices,
    buffer_neg_pos,
    fill_and_remove_gaps,
    safe_difference,
    safe_intersection,
    safe_union,
    snap_geometry_to_reference,
    to_multi,
)
from brdr.loader import DictLoader  # noqa: E402
from brdr.processor import (  # noqa: E402
    AlignerGeometryProcessor,
    DieussaertGeometryProcessor,
    NetworkGeometryProcessor,
    SnapGeometryProcessor,
)

OUT = os.path.dirname(os.path.abspath(__file__))


def coords_of(geom):
    out = []
    for poly in getattr(geom, "geoms", [geom]):
        out.extend(list(poly.exterior.coords)[:-1])
    return out


def scatter(ax, coords, **kw):
    if coords:
        xs, ys = zip(*coords)
        ax.scatter(xs, ys, **kw)


# ------------------------------------------------------------------ Snap page
def figure_snap_steps(rd=1.0):
    """The steps of `SnapGeometryProcessor._process_core`, for one distance."""
    config = ProcessorConfig()  # PREFER_VERTICES, snap_max_segment_length 2
    proc = SnapGeometryProcessor(config)
    aligner = make_aligner(SnapGeometryProcessor(ProcessorConfig()))
    ref_data = aligner.reference_data

    union = proc.local_polygonal_reference_union(
        ref_data, THEMATIC, rd, CD, config.buffer_multiplication_factor
    )
    virtual = proc._create_virtual_reference(THEMATIC, rd, union, CD, MITRE, False)
    targets = GeometryCollection([*REFERENCE.values(), virtual])

    refined = _refine_multipolygon_near_reference_vertices(
        to_multi(THEMATIC, geomtype="Polygon"),
        targets,
        rd,
        config.snap_max_segment_length,
    )
    snapped = snap_geometry_to_reference(
        THEMATIC,
        targets,
        snap_strategy=config.snap_strategy,
        max_segment_length=config.snap_max_segment_length,
        tolerance=rd,
        angle_threshold_degrees=config.angle_threshold_degrees,
    )
    final = proc._postprocess_preresult(
        snapped,
        THEMATIC,
        GeometryCollection(),
        GeometryCollection(),
        rd,
        union,
        MITRE,
        CD,
    )
    real = result_at(aligner, rd)["result"]
    assert real.symmetric_difference(final["result"]).area < 1e-6, "steps != Aligner"

    corners = coords_of(THEMATIC)
    moved = {}
    for c in corners:
        p = snap_geometry_to_reference(
            MultiPoint([c]),
            targets,
            snap_strategy=config.snap_strategy,
            tolerance=rd,
        )
        moved[c] = (p.x, p.y)
    ref_vertices = sorted({c for g in REFERENCE.values() for c in coords_of(g)})

    fig, axes = plt.subplots(2, 2, figsize=(11, 8.4), constrained_layout=True)
    ax = axes[0, 0]
    panel(ax, f"1  Input, snap targets and tolerance (rd = {rd:g} m)", VIEW_A)
    draw_references(ax, label=False)
    for geom in REFERENCE.values():
        draw(
            ax,
            geom.exterior.buffer(rd).difference(geom.exterior.buffer(0)),
            fc=C_REF,
            alpha=0.18,
            z=1,
        )
    draw(ax, virtual, ec=C_DIFF, lw=1.0, ls=(0, (3, 3)), z=2)
    draw(ax, THEMATIC, ec=C_THEME, lw=1.6, z=4)
    scatter(ax, corners, c=C_THEME, s=28, zorder=6)
    scatter(
        ax,
        [v for v in ref_vertices if -3 < v[0] < 26],
        c=C_REF,
        marker="s",
        s=22,
        zorder=5,
    )
    ax.text(
        10,
        24.3,
        "orange dashes: virtual reference (open domain)",
        ha="center",
        fontsize=7.5,
        color="#444",
    )
    ax.text(
        10,
        10,
        "grey band = tolerance rd\naround the reference borders",
        ha="center",
        fontsize=8,
    )

    ax = axes[0, 1]
    panel(ax, "2  Refine: extra vertices near reference vertices", VIEW_A)
    draw_references(ax, label=False)
    draw(ax, refined, ec=C_THEME, lw=1.2, z=3)
    scatter(ax, coords_of(refined), c=C_INTER, s=22, zorder=6)
    scatter(
        ax,
        [v for v in ref_vertices if -3 < v[0] < 26],
        c=C_REF,
        marker="s",
        s=22,
        zorder=5,
    )
    ax.text(
        10,
        10,
        f"{len(coords_of(THEMATIC))} -> {len(coords_of(refined))} vertices",
        ha="center",
        fontsize=8.5,
    )

    ax = axes[1, 0]
    panel(ax, "3  Snap every vertex (PREFER_VERTICES)", VIEW_A)
    draw_references(ax, label=False)
    draw(ax, THEMATIC, ec=C_THEME, lw=1.0, ls=(0, (4, 2)), z=3)
    draw(ax, snapped, ec=C_RESULT, lw=2.0, z=4)
    for c, target in moved.items():
        ax.annotate(
            "",
            xy=target,
            xytext=c,
            arrowprops=dict(
                arrowstyle="->", color=C_PLUS, lw=1.4, shrinkA=2, shrinkB=2
            ),
            zorder=7,
        )
    scatter(ax, coords_of(snapped), c=C_RESULT, s=16, zorder=6)
    ax.text(
        10,
        10,
        "red arrows: corners that move.\nThe north corners stay: their\nedge is 1.2 m (> rd) from the border",
        ha="center",
        fontsize=8,
    )

    ax = axes[1, 1]
    panel(ax, "4  Pre-result, post-processing and the changes", VIEW_A)
    draw_references(ax, label=False)
    draw(ax, snapped, fc=C_RESULT, alpha=0.2, ec=C_RESULT, lw=1.0, ls=(0, (3, 2)), z=2)
    draw(ax, final["result"], ec=C_RESULT, lw=2.4, z=4)
    draw(ax, final["result_diff_plus"], fc=C_PLUS, alpha=0.8, z=3)
    draw(ax, final["result_diff_min"], fc=C_MIN, alpha=0.8, z=3)
    draw(ax, THEMATIC, ec=C_THEME, lw=1.0, ls=(0, (4, 2)), z=3)
    ax.text(
        10,
        -3.2,
        "red: added   pink: removed   (the north strip stays: not within rd of a border)",
        ha="center",
        fontsize=7,
        color="#444",
    )
    fig.savefig(os.path.join(OUT, "snap_steps.png"), dpi=130)
    plt.close(fig)

    print(
        f"[snap steps] rd={rd}: vertices input {len(coords_of(THEMATIC))}, refined {len(coords_of(refined))}, snapped {len(coords_of(snapped))}"
    )
    print(
        "[snap steps] corners moved:",
        {
            tuple(round(v, 2) for v in k): tuple(round(v, 2) for v in t)
            for k, t in moved.items()
        },
    )
    print(
        f"[snap steps] pre-result area {snapped.area:.2f}, result area {final['result'].area:.2f}"
    )
    return final


def figure_snap_strategies(rd=1.0):
    """The same input, three `snap_strategy` values, and Dieussaert."""
    variants = [
        (
            "ONLY_VERTICES",
            SnapGeometryProcessor(
                ProcessorConfig(snap_strategy=SnapStrategy.ONLY_VERTICES)
            ),
        ),
        ("PREFER_VERTICES (default)", SnapGeometryProcessor(ProcessorConfig())),
        (
            "NO_PREFERENCE",
            SnapGeometryProcessor(
                ProcessorConfig(snap_strategy=SnapStrategy.NO_PREFERENCE)
            ),
        ),
        ("Dieussaert (for comparison)", DieussaertGeometryProcessor(ProcessorConfig())),
    ]
    fig, axes = plt.subplots(1, 4, figsize=(13, 4.8), constrained_layout=True)
    areas = {}
    for ax, (label, proc) in zip(axes, variants):
        pr = result_at(make_aligner(proc), rd)
        panel(ax, label, VIEW_A)
        draw_references(ax, label=False)
        draw(ax, pr["result"], fc=C_RESULT, alpha=0.3, ec=C_RESULT, lw=2.2, z=3)
        draw(ax, THEMATIC, ec=C_THEME, lw=1.0, ls=(0, (4, 2)), z=4)
        scatter(ax, coords_of(pr["result"]), c=C_RESULT, s=12, zorder=6)
        areas[label] = (round(pr["result"].area, 2), len(coords_of(pr["result"])))
        ax.text(
            10,
            -3.6,
            f"area {pr['result'].area:.1f} m², {len(coords_of(pr['result']))} vertices",
            ha="center",
            fontsize=8,
        )
    fig.savefig(os.path.join(OUT, "snap_strategies.png"), dpi=130)
    plt.close(fig)
    print(f"[snap strategies] rd={rd}:", areas)


def print_snap_sweep():
    rows = {}
    for rd in (0.3, 0.5, 1.0, 2.0):
        snap = result_at(make_aligner(SnapGeometryProcessor(ProcessorConfig())), rd)[
            "result"
        ]
        die = result_at(
            make_aligner(DieussaertGeometryProcessor(ProcessorConfig())), rd
        )["result"]
        rows[rd] = (round(snap.area, 2), round(die.area, 2))
        print(
            f"[snap sweep] rd={rd}: snap area {snap.area:.2f}, dieussaert area {die.area:.2f}"
        )
    assert rows[2.0] == (400.0, 400.0)
    assert rows[1.0][0] == 424.61


def print_snap_geometry_types():
    line_ref = {"l": LineString([(0, 0), (20, 0)])}
    for name, geom in {
        "point": Point(0.5, 0.5),
        "line": LineString([(0, 0.5), (10, 0.7), (20, 0.4)]),
    }.items():
        aligner = Aligner(
            crs=CRS,
            processor=SnapGeometryProcessor(ProcessorConfig()),
            config=AlignerConfig(max_workers=-1),
        )
        aligner.load_thematic_data(DictLoader({"t": geom}))
        aligner.load_reference_data(DictLoader(line_ref))
        for rd in (0.4, 1.0):
            res = aligner.process([rd]).results["t"][rd]["result"]
            print(f"[snap types] {name} rd={rd}: {res.wkt[:110]}")
    # interior rings are not snapped: the thematic hole is 0.3 m off the reference hole
    th = Polygon(
        box(0, 0, 20, 20).exterior.coords, [box(5.3, 5.3, 8.3, 8.3).exterior.coords]
    )
    ref = {
        "A": Polygon(
            box(0, 0, 20, 20).exterior.coords, [box(5, 5, 8, 8).exterior.coords]
        )
    }
    for label, proc in (
        ("snap", SnapGeometryProcessor(ProcessorConfig())),
        ("dieussaert", DieussaertGeometryProcessor(ProcessorConfig())),
    ):
        aligner = Aligner(crs=CRS, processor=proc, config=AlignerConfig(max_workers=-1))
        aligner.load_thematic_data(DictLoader({"t": th}))
        aligner.load_reference_data(DictLoader(ref))
        res = aligner.process([1.0]).results["t"][1.0]["result"]
        hole = res.interiors[0].bounds
        print(f"[snap hole] {label}: hole bounds {tuple(round(b, 2) for b in hole)}")
        if label == "snap":
            assert tuple(round(b, 2) for b in hole) == (5.3, 5.3, 8.3, 8.3)  # unchanged
        else:
            assert tuple(round(b, 2) for b in hole) == (5.0, 5.0, 8.0, 8.0)


# -------------------------------------------------------------- Aligner page
class _Spy:
    """Count the calls of `process` of the processors the dispatcher uses."""

    def __init__(self):
        self.calls = []
        self._orig = {}

    def __enter__(self):
        for cls in (DieussaertGeometryProcessor, NetworkGeometryProcessor):
            self._orig[cls] = cls.process

            def make(cls=cls):
                orig = self._orig[cls]

                def spy(inner, **kw):
                    self.calls.append(cls.__name__)
                    return orig(inner, **kw)

                return spy

            cls.process = make()
        return self

    def __exit__(self, *exc):
        for cls, orig in self._orig.items():
            cls.process = orig


def _run(thematic, reference, rd, processor=None):
    aligner = Aligner(
        crs=CRS,
        processor=processor or AlignerGeometryProcessor(ProcessorConfig()),
        config=AlignerConfig(max_workers=-1),
    )
    aligner.load_thematic_data(DictLoader({"t": thematic}))
    aligner.load_reference_data(DictLoader(reference))
    return aligner.process([rd]).results["t"][rd]


def figure_dispatch(rd=2.0):
    """What `AlignerGeometryProcessor._process_core` does for three inputs."""
    ring = LineString([(0, 0), (0, 20), (20, 20), (20, 0)])
    road = LineString([(0, 0), (12, 0), (20, 8), (30, 8)])
    wavy = LineString([(0, 0.8), (6, -0.7), (12, 0.6), (17, 5.2), (21, 8.7), (30, 7.3)])
    scenes = [
        ("polygon on polygon references", THEMATIC, REFERENCE, 1),
        ("line on a line reference", wavy, {"road": road}, 2),
        ("polygon on a line reference", THEMATIC, {"ring": ring}, 3),
    ]
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.9), constrained_layout=True)
    summary = {}
    for ax, (label, thematic, reference, _) in zip(axes, scenes):
        with _Spy() as spy:
            pr = _run(thematic, reference, rd)
        summary[label] = list(spy.calls)
        res_geom = pr["result"]
        print(
            f"[dispatch] {label}: area {res_geom.area:.2f}, length {res_geom.length:.2f}"
        )
        poly = thematic.geom_type == "Polygon"
        view = VIEW_A if poly else (-2, 32, -4, 12)
        panel(
            ax,
            label
            + "\n-> "
            + " then ".join(c.replace("GeometryProcessor", "") for c in spy.calls),
            view,
        )
        for g in reference.values():
            if g.geom_type == "Polygon":
                draw(ax, g, fc="#f2f2f2", ec=C_REF, lw=1.2, z=1)
            else:
                ax.plot(*g.xy, color=C_REF, lw=3, solid_capstyle="round", zorder=1)
        res = pr["result"]
        if poly:
            draw(ax, res, fc=C_RESULT, alpha=0.3, ec=C_RESULT, lw=2.2, z=3)
            draw(ax, thematic, ec=C_THEME, lw=1.0, ls=(0, (4, 2)), z=4)
        else:
            ax.plot(*thematic.xy, color=C_THEME, lw=1.2, ls=(0, (4, 2)), zorder=4)
            ax.plot(*res.xy, color=C_RESULT, lw=2.4, zorder=3)
    fig.savefig(os.path.join(OUT, "aligner_dispatch.png"), dpi=130)
    plt.close(fig)
    print("[dispatch] processors that ran:", summary)
    assert summary["polygon on polygon references"] == ["DieussaertGeometryProcessor"]
    assert summary["line on a line reference"] == ["NetworkGeometryProcessor"]
    assert summary["polygon on a line reference"] == [
        "DieussaertGeometryProcessor",
        "NetworkGeometryProcessor",
    ]


def print_dispatch_edge_cases():
    # distance 0: polygon -> input with RESULT_UNCHANGED, line -> Network (no remark)
    poly0 = _run(THEMATIC, REFERENCE, 0)
    line0 = _run(
        LineString([(0, 0.5), (10, 0.7), (20, 0.4)]),
        {"l": LineString([(0, 0), (20, 0)])},
        0,
    )
    print(
        "[dispatch rd=0] polygon remarks:",
        poly0["properties"]["brdr_remark"],
        "| line remarks:",
        line0["properties"]["brdr_remark"],
    )
    assert poly0["properties"]["brdr_remark"] == [ProcessRemark.RESULT_UNCHANGED]
    assert line0["properties"]["brdr_remark"] == []
    # area limit: raised before the try block, so no fallback to Network
    with _Spy() as spy:
        res = _run(
            box(0, 0, 20, 20),
            REFERENCE,
            1.0,
            AlignerGeometryProcessor(ProcessorConfig(area_limit=10)),
        )
    print("[dispatch area_limit] processors that ran:", spy.calls, "result:", res)
    assert res is None and spy.calls == []
    # Dieussaert on its own with a line reference stops the run
    try:
        _run(
            THEMATIC,
            {"l": LineString([(0, 0), (0, 20)])},
            1.0,
            DieussaertGeometryProcessor(ProcessorConfig()),
        )
    except Exception as exc:  # noqa: BLE001
        print("[dispatch] Dieussaert alone with a line reference:", type(exc).__name__)
        assert type(exc).__name__ == "BrdrConfigError"


# ------------------------------------------------------- Post-processing page
def postprocessing_scene():
    """Input 20 x 20 m and a pre-result with five kinds of change."""
    thematic = box(0, 0, 20, 20)
    pre = thematic
    pre = safe_difference(pre, box(5, 5, 6.5, 6.5))  # hole 1.5 m
    pre = safe_difference(pre, box(10, 10, 14, 14))  # hole 4 m
    pre = safe_union(pre, box(20, 0, 21, 20))  # strip 1 m along the east side
    pre = safe_union(pre, box(-6.5, 5, -5, 6.5))  # island 1.5 m
    pre = safe_union(pre, box(-14, 8, -9, 13))  # island 5 m
    return thematic, pre


def figure_postprocessing():
    thematic, pre = postprocessing_scene()
    union = box(-30, -30, 60, 60)
    proc = DieussaertGeometryProcessor(ProcessorConfig())
    view = (-16, 24, -3, 23)
    results = {
        rd: proc._postprocess_preresult(pre, thematic, None, None, rd, union, MITRE, CD)
        for rd in (0.5, 2.0)
    }

    # the steps of `_postprocess_preresult` at rd = 2, with the same helpers
    rd = 2.0
    h = rd / 2

    def smooth(g):
        # `_smooth_geom`: grow by CD, shrink by 2 CD, grow by CD
        kw = dict(join_style="mitre", mitre_limit=MITRE)
        return g.buffer(CD, **kw).buffer(-2 * CD, **kw).buffer(CD, **kw)

    dissolved = smooth(pre)
    added = safe_difference(dissolved, thematic)  # what the pre-result adds
    removed = safe_difference(thematic, dissolved)  # what it drops
    step4 = smooth(
        safe_union(
            safe_difference(
                dissolved,
                safe_intersection(added, buffer_neg_pos(added, h, mitre_limit=MITRE)),
            ),
            safe_intersection(removed, buffer_neg_pos(removed, h, mitre_limit=MITRE)),
        )
    )
    step5 = fill_and_remove_gaps(step4, h)

    fig, axes = plt.subplots(1, 4, figsize=(14, 4.6), constrained_layout=True)
    panels = [
        ("1  pre-result (dotted: input)", pre, C_INTER),
        ("2  undo changes wider than rd = 2 m", step4, C_DIFF),
        ("3  fill holes, drop small parts (rd = 2 m)", step5, C_RESULT),
        ("same pre-result, rd = 0.5 m", results[0.5]["result"], C_RESULT),
    ]
    for ax, (title, geom, color) in zip(axes, panels):
        panel(ax, title, view)
        draw(ax, geom, fc=color, alpha=0.3, ec=color, lw=1.8, z=2)
        draw(ax, thematic, ec=C_THEME, lw=1.0, ls=(0, (4, 2)), z=3)
        n_holes = sum(len(p.interiors) for p in get_parts(geom))
        ax.text(
            -14,
            -2.2,
            f"area {geom.area:.2f} m2, {len(get_parts(geom))} part(s), {n_holes} hole(s)",
            fontsize=7.5,
        )
    labels = {
        "hole\n1.5 m": (5.75, 7.8),
        "hole 4 m": (12, 15),
        "strip 1 m": (20.5, 21.2),
        "island\n1.5 m": (-5.75, 8.2),
        "island 5 m": (-11.5, 14),
    }
    for text, xy in labels.items():
        axes[0].text(*xy, text, ha="center", fontsize=7)
    fig.savefig(os.path.join(OUT, "postprocessing_cleaning.png"), dpi=130)
    plt.close(fig)

    holes = sum(len(p.interiors) for p in get_parts(step4))
    print(
        f"[post steps] rd=2: pre-result {pre.area:.2f}; after step 4 {step4.area:.2f}, "
        f"parts {[round(p.area, 2) for p in get_parts(step4)]}, holes {holes}"
    )
    print(
        f"[post steps] rd=2: after step 5 {step5.area:.2f}, "
        f"parts {[round(p.area, 2) for p in get_parts(step5)]}"
    )
    for rd_, out in results.items():
        print(
            f"[post] rd={rd_}: area {out['result'].area:.2f}, "
            f"parts {[round(p.area, 2) for p in get_parts(out['result'])]}, "
            f"remarks {out['properties']['brdr_remark']}"
        )
    assert abs(results[2.0]["result"].area - 420.0) < 1e-6
    assert abs(results[0.5]["result"].area - 400.0) < 1e-6
    assert abs(step5.area - results[2.0]["result"].area) < 1e-6


def print_postprocessing_edge_cases():
    proc = DieussaertGeometryProcessor(ProcessorConfig())
    thematic = box(0, 0, 20, 20)
    union = box(-30, -30, 60, 60)

    def post(pre, th=thematic, rd=1.0):
        return proc._postprocess_preresult(pre, th, None, None, rd, union, MITRE, CD)

    out = post(Polygon())
    print(
        "[post empty] result",
        out["result"].wkt,
        out["properties"]["brdr_remark"],
        "diff_min area",
        out["result_diff_min"].area,
    )
    assert out["properties"]["brdr_remark"] == [ProcessRemark.INVALID_EMPTY_RETURNED]
    out = post(thematic, th=LineString([(0, 0), (5, 5)]))
    print(
        "[post type mismatch] result",
        out["result"].wkt,
        out["properties"]["brdr_remark"],
    )
    circle = Point(0, 0).buffer(10)
    out = post(circle.buffer(1), th=circle)
    print(
        "[post circle]", out["properties"]["brdr_remark"], out["result"].equals(circle)
    )
    assert out["properties"]["brdr_remark"] == [ProcessRemark.INPUT_CIRCLE]
    out = post(box(0, 0, 20, 20.005))
    print(
        "[post unchanged]",
        out["properties"]["brdr_remark"],
        "relevant intersection:",
        out["result_relevant_intersection"],
    )
    assert out["properties"]["brdr_remark"] == [ProcessRemark.RESULT_UNCHANGED]
    out = post(thematic.union(box(20, 5, 20.015, 6)))
    print(
        "[post sliver 1.5 cm]",
        out["properties"]["brdr_remark"],
        round(out["result"].area, 2),
    )
    # the boundary of "wider than rd": a strip added along one side
    for width in (1.98, 2.0, 2.02):
        out = post(thematic.union(box(20, 0, 20 + width, 20)), rd=2.0)
        print(
            f"[post strip] rd=2, strip {width} m: result area {out['result'].area:.2f}"
        )
    assert (
        abs(post(thematic.union(box(20, 0, 21.98, 20)), rd=2.0)["result"].area - 439.6)
        < 1e-6
    )
    assert (
        abs(post(thematic.union(box(20, 0, 22.0, 20)), rd=2.0)["result"].area - 400.0)
        < 1e-6
    )
    line = LineString([(0, 0.5), (10, 0.7), (20, 0.4)])
    out = post(LineString([(0, 0), (10, 0), (20, 0)]), th=line)
    print(
        "[post line] result",
        out["result"].wkt,
        "| diff_plus",
        out["result_diff_plus"].wkt,
        "| diff_min",
        out["result_diff_min"].wkt,
    )
    # the first part is never removed by fill_and_remove_gaps: an extra part
    # narrower than rd survives or not depending on the order of the parts
    for name, island in {
        "east": box(25, 5, 26.5, 6.5),
        "west": box(-6.5, 5, -5, 6.5),
    }.items():
        out = post(thematic.union(island), rd=2.0)
        print(
            f"[post first part] island {name}: parts {[round(p.area, 2) for p in get_parts(out['result'])]}"
        )


if __name__ == "__main__":
    which = sys.argv[1:] or ["snap", "dispatch", "post"]
    if "snap" in which:
        figure_snap_steps()
        figure_snap_strategies()
        print_snap_sweep()
        print_snap_geometry_types()
    if "dispatch" in which:
        figure_dispatch()
        print_dispatch_edge_cases()
    if "post" in which:
        figure_postprocessing()
        print_postprocessing_edge_cases()
