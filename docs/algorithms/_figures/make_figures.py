"""Regenerates the figures of the algorithm pages (docs/algorithms/*.qmd).

Run from the repository root (needs brdr and matplotlib)::

    python docs/algorithms/_figures/make_figures.py

The example is a made-up scene in metres (no network, no data files): two
reference parcels A and B side by side and one thematic polygon that was drawn
about half a metre off. The numbers quoted in the pages come from this script.

Intermediate steps are computed with the processor's own methods (the ones the
pages name), not re-implemented, and the script checks that recombining them
gives the same geometry as ``Aligner.process``.
"""

from __future__ import annotations

import os
import sys

import matplotlib

# Use the brdr of this checkout, also when another version is installed.
sys.path.insert(
    0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
)

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import PathPatch  # noqa: E402
from matplotlib.path import Path  # noqa: E402
from shapely.geometry import box  # noqa: E402

from brdr.aligner import Aligner  # noqa: E402
from brdr.configs import AlignerConfig, ProcessorConfig  # noqa: E402
from brdr.enums import OpenDomainStrategy  # noqa: E402
from brdr.geometry_utils import (  # noqa: E402
    safe_difference,
    safe_intersection,
    safe_unary_union,
)
from brdr.loader import DictLoader  # noqa: E402
from brdr.processor import AlignerGeometryProcessor  # noqa: E402
from brdr.processor import DieussaertGeometryProcessor  # noqa: E402
from brdr.processor.base import BaseProcessor  # noqa: E402

OUT = os.path.dirname(os.path.abspath(__file__))
CRS = "EPSG:31370"
MITRE = 10  # AlignerConfig default
CD = 0.01  # AlignerConfig.correction_distance default

# Colour-blind safe palette (Okabe-Ito); the same meaning on every figure.
C_REF = "#9a9a9a"  # reference borders
C_THEME = "#1b1b1b"  # thematic (input) geometry
C_INTER = "#0072B2"  # intersection with a reference
C_DIFF = "#E69F00"  # part of the reference outside the thematic geometry
C_RESULT = "#009E73"  # result
C_PLUS = "#D55E00"  # result_diff_plus (added)
C_MIN = "#CC79A7"  # result_diff_min (removed)

REFERENCE = {"A": box(0, 0, 20, 20), "B": box(20, 0, 40, 20)}
# ~0.5 m off to the west and south of parcel A, 0.8 m into parcel B and
# 1.2 m into the open domain (no reference) to the north.
THEMATIC = box(0.5, 0.4, 20.8, 21.2)
VIEW = (-3.5, 44, -3, 25)  # xmin, xmax, ymin, ymax of the panels
VIEW_A = (-3.5, 26, -4.5, 25)  # zoom on parcel A and the strip of B


# --------------------------------------------------------------------- helpers
def _rings(geom):
    for poly in getattr(geom, "geoms", [geom]):
        if poly.is_empty or poly.geom_type != "Polygon":
            continue
        yield poly


def _path(poly):
    verts, codes = [], []
    for ring in [poly.exterior, *poly.interiors]:
        coords = list(ring.coords)
        verts += coords
        codes += [Path.MOVETO] + [Path.LINETO] * (len(coords) - 2) + [Path.CLOSEPOLY]
    return Path(verts, codes)


def draw(ax, geom, *, fc="none", ec="none", lw=1.0, ls="-", alpha=1.0, hatch=None, z=2):
    if geom is None or geom.is_empty:
        return
    for poly in _rings(geom):
        ax.add_patch(
            PathPatch(
                _path(poly),
                facecolor=fc,
                edgecolor=ec,
                lw=lw,
                ls=ls,
                alpha=alpha,
                hatch=hatch,
                zorder=z,
            )
        )


def panel(ax, title, view=VIEW):
    ax.set_xlim(view[0], view[1])
    ax.set_ylim(view[2], view[3])
    ax.set_aspect("equal")
    ax.set_title(title, fontsize=9.5, loc="left")
    ax.tick_params(labelsize=7)
    ax.grid(alpha=0.15)


def draw_references(ax, label=True):
    for name, geom in REFERENCE.items():
        draw(ax, geom, fc="#f2f2f2", ec=C_REF, lw=1.2, z=1)
        if label:
            ax.text(
                10 if name == "A" else 23.2,
                -1.6,
                f"reference {name}",
                ha="center",
                fontsize=8,
                color="#555",
            )
    ax.text(
        10, 23.3, "open domain (no reference)", ha="center", fontsize=7.5, color="#555"
    )


def make_aligner(processor=None, config=None, thematic=THEMATIC):
    aligner = Aligner(
        crs=CRS,
        processor=processor,
        config=config or AlignerConfig(max_workers=-1),
    )
    aligner.load_thematic_data(DictLoader({"t": thematic}))
    aligner.load_reference_data(DictLoader(REFERENCE))
    return aligner


def result_at(aligner, rd):
    return aligner.process([rd]).results["t"][rd]


def pct(a, b):
    return 100 * a / b


# --------------------------------------------------------------- Dieussaert page
def figure_dieussaert_steps(rd=2.0):
    """Steps of one `DieussaertGeometryProcessor.process` call, for one rd."""
    config = ProcessorConfig()  # SNAP_ALL_SIDE (default)
    proc = DieussaertGeometryProcessor(config)
    buffer_distance = rd / 2
    inner, outer = BaseProcessor._calculate_inner_outer(
        THEMATIC, rd, config.max_outer_buffer
    )
    per_ref = {}
    for name, ref in REFERENCE.items():
        inter = safe_intersection(outer, ref)
        diff = safe_difference(ref, inter)
        geom, rel_int, rel_diff = proc._calculate_geom_by_intersection_and_reference(
            geom_intersection=inter,
            geom_reference=ref,
            input_geometry_inner=inner,
            is_open_domain=False,
            buffer_distance=buffer_distance,
            mitre_limit=MITRE,
        )
        per_ref[name] = dict(
            inter=inter,
            diff=diff,
            overlap=pct(inter.area, ref.area),
            geom=geom,
            rel_int=rel_int,
            rel_diff=rel_diff,
        )
    union = safe_unary_union(list(REFERENCE.values()))
    od_parts, _, _ = proc._calculate_intersection_between_geometry_and_od(
        outer, inner, rd, union, MITRE, CD
    )
    pre = safe_unary_union(
        [per_ref[n]["geom"] for n in REFERENCE] + list(od_parts) + [inner]
    )
    final = proc._postprocess_preresult(pre, THEMATIC, None, None, rd, union, MITRE, CD)

    # The recombined steps must give what the Aligner gives.
    aligner = make_aligner(DieussaertGeometryProcessor(ProcessorConfig()))
    real = result_at(aligner, rd)["result"]
    assert real.symmetric_difference(final["result"]).area < 1e-6, "steps != Aligner"

    fig, axes = plt.subplots(2, 2, figsize=(11, 8.4), constrained_layout=True)
    ax = axes[0, 0]
    panel(ax, f"1  Input and references (rd = {rd:g} m)", VIEW_A)
    draw_references(ax)
    draw(ax, THEMATIC, fc=C_THEME, ec=C_THEME, lw=1.6, alpha=0.12, z=3)
    draw(ax, THEMATIC, ec=C_THEME, lw=1.6, z=4)
    draw(ax, inner, ec=C_THEME, lw=1.0, ls=(0, (3, 3)), z=4)
    ax.annotate(
        "inner = buffer_neg(input, rd)\nkept as is",
        (10.5, 10),
        ha="center",
        fontsize=7.5,
    )

    ax = axes[0, 1]
    panel(ax, "2  Per reference: intersection and difference", VIEW_A)
    for name, d in per_ref.items():
        draw(ax, REFERENCE[name], ec=C_REF, lw=1.2, z=1)
        draw(ax, d["diff"], fc=C_DIFF, alpha=0.35, z=2)
        draw(ax, d["inter"], fc=C_INTER, alpha=0.45, z=3)
    draw(ax, THEMATIC, ec=C_THEME, lw=1.2, ls=(0, (4, 2)), z=4)
    ax.text(
        10,
        10,
        f"A: {per_ref['A']['overlap']:.1f} % of A\nis covered",
        ha="center",
        fontsize=8,
    )
    ax.text(
        24, 10, f"B: {per_ref['B']['overlap']:.1f} %\ncovered", ha="center", fontsize=8
    )
    ax.text(
        10,
        23.3,
        "blue = intersection, orange = rest of the reference",
        ha="center",
        fontsize=7.5,
        color="#444",
    )

    ax = axes[1, 0]
    panel(ax, f"3  Relevant parts: buffer_neg(., rd/2 = {buffer_distance:g} m)", VIEW_A)
    for name, d in per_ref.items():
        draw(ax, REFERENCE[name], ec=C_REF, lw=1.0, z=1)
        draw(ax, d["inter"], fc=C_INTER, alpha=0.12, z=2)
        draw(ax, d["diff"], fc=C_DIFF, alpha=0.12, z=2)
        draw(ax, d["rel_int"], fc=C_INTER, alpha=0.8, z=3)
        draw(ax, d["rel_diff"], fc=C_DIFF, alpha=0.8, z=3)
    ax.text(
        10,
        10,
        "A: relevant intersection,\nno relevant difference\n-> whole A",
        ha="center",
        color="white",
        fontsize=8,
        fontweight="bold",
    )
    ax.text(
        23.6, 10, "B: left out\n(no relevant\nintersection)", ha="center", fontsize=7.5
    )
    ax.text(
        10,
        23.3,
        "strong colour = survives the negative buffer",
        ha="center",
        fontsize=7.5,
        color="#444",
    )

    ax = axes[1, 1]
    panel(ax, "4  Pre-result and post-processing", VIEW_A)
    draw_references(ax, label=False)
    draw(ax, pre, fc=C_RESULT, alpha=0.25, ec=C_RESULT, lw=1.0, ls=(0, (3, 2)), z=2)
    draw(ax, final["result"], ec=C_RESULT, lw=2.4, z=4)
    draw(ax, final["result_diff_plus"], fc=C_PLUS, alpha=0.8, z=3)
    draw(ax, final["result_diff_min"], fc=C_MIN, alpha=0.8, z=3)
    draw(ax, THEMATIC, ec=C_THEME, lw=1.0, ls=(0, (4, 2)), z=3)
    ax.text(10, 10, "result = parcel A", ha="center", fontsize=8.5, color="#064")
    ax.text(
        10,
        -3.2,
        "red: added (result_diff_plus)   pink: removed (result_diff_min)",
        ha="center",
        fontsize=7.5,
        color="#444",
    )
    fig.savefig(os.path.join(OUT, "dieussaert_steps.png"), dpi=130)
    plt.close(fig)

    print(
        f"[steps] rd={rd}: overlap A {per_ref['A']['overlap']:.2f} %, B {per_ref['B']['overlap']:.2f} %"
    )
    print(
        "[steps] relevant intersection/difference empty? "
        + ", ".join(
            f"{n}: int={'empty' if d['rel_int'].is_empty else 'yes'}, diff={'empty' if d['rel_diff'].is_empty else 'yes'}"
            for n, d in per_ref.items()
        )
    )
    print(
        f"[steps] result area {final['result'].area:.2f} m2 (A = {REFERENCE['A'].area:.0f})"
    )


def figure_dieussaert_sweep():
    """The same input at three relevant distances + the distance groups."""
    rds = [0.5, 1.0, 2.0]
    aligner = make_aligner(DieussaertGeometryProcessor(ProcessorConfig()))
    series = [round(0.1 * i, 1) for i in range(1, 31)]
    groups = aligner.processor.plan_distance_groups(
        input_geometry=THEMATIC,
        reference_data=aligner.reference_data,
        relevant_distances=series,
        mitre_limit=MITRE,
        correction_distance=CD,
    )
    fig = plt.figure(figsize=(11, 6.6), constrained_layout=True)
    gs = fig.add_gridspec(2, 3, height_ratios=[3, 1])
    for i, rd in enumerate(rds):
        ax = fig.add_subplot(gs[0, i])
        pr = result_at(aligner, rd)
        panel(ax, f"rd = {rd:g} m", VIEW_A)
        draw_references(ax, label=False)
        draw(ax, pr["result"], fc=C_RESULT, alpha=0.3, ec=C_RESULT, lw=2.2, z=3)
        draw(ax, THEMATIC, ec=C_THEME, lw=1.0, ls=(0, (4, 2)), z=4)
        print(
            f"[sweep] rd={rd}: result bounds {tuple(round(b, 2) for b in pr['result'].bounds)}, area {pr['result'].area:.2f}"
        )
    ax = fig.add_subplot(gs[1, :])
    ax.set_title(
        "Groups of relevant distances with the same decisions (plan_distance_groups)",
        fontsize=9.5,
        loc="left",
    )
    if groups is None:
        groups = [[rd] for rd in series]
    colors = ["#56B4E9", "#E69F00"]
    for k, group in enumerate(groups):
        ax.barh(
            0,
            group[-1] - group[0] + 0.1,
            left=group[0] - 0.05,
            color=colors[k % 2],
            edgecolor="white",
            height=0.6,
        )
        if len(group) > 1:
            ax.text(
                (group[0] + group[-1]) / 2,
                0,
                f"{len(group)} distances: one process() call",
                ha="center",
                va="center",
                fontsize=8,
            )
    ax.set_xlim(0.05, 3.05)
    ax.set_yticks([])
    ax.set_xlabel(
        "relevant distance (m); every bar of width 0.1 m is a separate call", fontsize=8
    )
    ax.tick_params(labelsize=8)
    fig.savefig(os.path.join(OUT, "dieussaert_sweep.png"), dpi=130)
    plt.close(fig)
    print(
        "[sweep] groups:",
        [(g[0], g[-1], len(g)) for g in groups if len(g) > 1],
        "single:",
        sum(1 for g in groups if len(g) == 1),
    )


def figure_dieussaert_open_domain(rd=2.0):
    """Open-domain strategies on a thin and on a deep strip of open domain."""
    scenes = {
        "1.2 m open domain strip (thin)": box(0.5, 0.4, 20.8, 21.2),
        "6.2 m open domain strip (deep)": box(0.5, 0.4, 20.8, 26.2),
    }
    strategies = [
        OpenDomainStrategy.EXCLUDE,
        OpenDomainStrategy.AS_IS,
        OpenDomainStrategy.SNAP_ALL_SIDE,
    ]
    view = (-3.5, 26, -3, 29)
    fig, axes = plt.subplots(2, 3, figsize=(11, 8.6), constrained_layout=True)
    for r, (label, thematic) in enumerate(scenes.items()):
        for c, strategy in enumerate(strategies):
            aligner = make_aligner(
                DieussaertGeometryProcessor(ProcessorConfig(od_strategy=strategy)),
                thematic=thematic,
            )
            pr = result_at(aligner, rd)
            ax = axes[r, c]
            panel(ax, f"{strategy.name}\n{label}", view)
            draw_references(ax, label=False)
            draw(ax, pr["result"], fc=C_RESULT, alpha=0.3, ec=C_RESULT, lw=2.2, z=3)
            draw(ax, thematic, ec=C_THEME, lw=1.0, ls=(0, (4, 2)), z=4)
            print(f"[od] {label[:12]} {strategy.name}: area {pr['result'].area:.2f}")
    fig.savefig(os.path.join(OUT, "dieussaert_open_domain.png"), dpi=130)
    plt.close(fig)


# ---------------------------------------------------------------- overview page
def figure_pipeline_example():
    """The default Aligner on the example: results per rd and the diff curve."""
    aligner = make_aligner(AlignerGeometryProcessor(ProcessorConfig()))
    rds = [round(0.1 * i, 1) for i in range(0, 31)]
    results = aligner.process(rds)
    diffs = aligner.get_difference_metrics_for_thematic_data(results.results)["t"]
    predicted = aligner.predict(rds).results["t"]
    scored = {
        rd: pr["properties"]["brdr_prediction_score"]
        for rd, pr in predicted.items()
        if "brdr_prediction_score" in pr["properties"]
    }

    show = [0.0, 0.5, 1.0, 2.0]
    fig = plt.figure(figsize=(11, 7.6), constrained_layout=True)
    gs = fig.add_gridspec(2, 4, height_ratios=[3, 2])
    for i, rd in enumerate(show):
        ax = fig.add_subplot(gs[0, i])
        pr = results.results["t"][rd]
        panel(ax, f"rd = {rd:g} m", VIEW_A)
        draw_references(ax, label=False)
        draw(ax, pr["result"], fc=C_RESULT, alpha=0.3, ec=C_RESULT, lw=2.0, z=3)
        draw(ax, THEMATIC, ec=C_THEME, lw=1.0, ls=(0, (4, 2)), z=4)
        remarks = [
            str(r.value if hasattr(r, "value") else r)
            for r in pr["properties"]["brdr_remark"]
        ]
        print(f"[pipeline] rd={rd}: area {pr['result'].area:.2f}, remarks {remarks}")
    ax = fig.add_subplot(gs[1, :])
    ax.set_title(
        "difference between input and result per relevant distance (DiffMetric.SYMMETRICAL_AREA_CHANGE)",
        fontsize=9.5,
        loc="left",
    )
    ax.plot(
        list(diffs.keys()), list(diffs.values()), color=C_INTER, lw=2, marker="o", ms=3
    )
    for rd, score in scored.items():
        ax.axvline(rd, color=C_RESULT, lw=1.2, ls=":")
        ax.annotate(
            f"predicted\nscore {score:g}",
            (rd, max(diffs.values()) * 0.6),
            fontsize=7.5,
            ha="left",
            xytext=(3, 0),
            textcoords="offset points",
        )
    ax.set_xlabel("relevant distance (m)", fontsize=8)
    ax.set_ylabel("m²", fontsize=8)
    ax.tick_params(labelsize=8)
    fig.savefig(os.path.join(OUT, "pipeline_example.png"), dpi=130)
    plt.close(fig)
    print("[pipeline] predicted scores:", scored)
    print("[pipeline] diff at rd 0 / 0.5 / 2.0:", diffs[0.0], diffs[0.5], diffs[2.0])


def print_relevance_cap(rd=2.0):
    """Text only: what `_postprocess_preresult` does with a change that is
    narrower / wider than the relevant distance (quoted on the pages)."""
    proc = DieussaertGeometryProcessor(ProcessorConfig())
    thematic = box(0, 0, 20, 20)
    union = box(-10, -10, 50, 50)
    cases = {
        "adds a 1 m strip": box(0, 0, 21, 20),
        "adds a 5 m strip": box(0, 0, 25, 20),
        "removes a 1 m strip": box(0, 0, 19, 20),
        "removes a 5 m strip": box(0, 0, 15, 20),
    }
    for name, pre in cases.items():
        out = proc._postprocess_preresult(
            pre, thematic, None, None, rd, union, MITRE, CD
        )
        print(
            f"[cap] rd={rd:g}, pre-result {name}: result area {out['result'].area:.1f} (input 400)"
        )


if __name__ == "__main__":
    which = sys.argv[1:] or ["steps", "sweep", "od", "pipeline", "cap"]
    if "cap" in which:
        print_relevance_cap()
    if "steps" in which:
        figure_dieussaert_steps()
    if "sweep" in which:
        figure_dieussaert_sweep()
    if "od" in which:
        figure_dieussaert_open_domain()
    if "pipeline" in which:
        figure_pipeline_example()
