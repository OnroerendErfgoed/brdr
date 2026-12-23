"""Figures and numbers for the pages ``network.qmd``, ``anchor.qmd`` and
``topology.qmd`` (issue #455).

Run from the repository root (needs brdr and matplotlib)::

    python docs/algorithms/_figures/make_network_anchor_topology_figures.py

Everything is a small made-up scene in metres (no network access, no random
data). The intermediate steps are computed with the functions the pages name
(``build_custom_network``, ``find_best_path_in_network``, ``_anchor_points``,
``_resolve_arcs``, ...), not re-implemented, and the script asserts that they
give the same geometry as ``Aligner.process``. It also asserts every number
the pages quote, so it fails when the algorithm changes and the pages need an
update. It writes the PNG files next to this script and prints the tables that
are copied into the pages.
"""

from __future__ import annotations

import math
import os
import sys

import matplotlib

# Use the brdr of this checkout, also when another version is installed.
sys.path.insert(
    0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
)

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import shapely  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from shapely import LineString, Point, Polygon  # noqa: E402
from shapely.ops import polygonize, unary_union  # noqa: E402

import brdr.processor.anchor as anchor_module  # noqa: E402
from brdr.aligner import Aligner  # noqa: E402
from brdr.configs import AlignerConfig, ProcessorConfig  # noqa: E402
from brdr.enums import ProcessRemark  # noqa: E402
from brdr.geometry_utils import (  # noqa: E402
    buffer_pos,
    safe_intersection,
    safe_unary_union,
)
from brdr.graph_backend import all_simple_paths, new_graph  # noqa: E402
from brdr.graph.build import build_custom_network  # noqa: E402
from brdr.graph.paths import (  # noqa: E402
    _prepare_network_path_search,
    find_best_path_in_network,
)
from brdr.loader import DictLoader  # noqa: E402
from brdr.path_scoring import available_path_scorers, get_path_scorer  # noqa: E402
from brdr.processor import (  # noqa: E402
    AnchorGeometryProcessor,
    DirectedAnchorGeometryProcessor,
    DirectedNetworkGeometryProcessor,
    NetworkGeometryProcessor,
    TopologyProcessor,
)
from brdr.processor.base import (  # noqa: E402
    _difference_with_part_buffers,
    _to_multi_network_fast,
)
from brdr.processor.network import _path_search_options  # noqa: E402
from brdr.topo_utils import _resolve_crossing_arcs  # noqa: E402

OUT = os.path.dirname(os.path.abspath(__file__))
CRS = "EPSG:31370"

# Colour-blind safe palette (Okabe-Ito); the same meaning on every figure.
C_REF = "#8c8c8c"  # reference
C_THEME = "#0072B2"  # thematic (input)
C_RESULT = "#009E73"  # result
C_THEME_EDGE = "#E69F00"  # theme edges / connectors / unmatched anchors
C_BAD = "#D55E00"  # problems (overlap, dropped spur)
C_PINK = "#CC79A7"  # pseudonodes projected from the thematic vertices


# --------------------------------------------------------------------- helpers
def align(cls, thematic, reference, rd, props=None, **cfg):
    """One `Aligner.process` call with processor class ``cls``.

    Returns the ProcessResult of the one thematic feature ``t`` at ``rd``."""
    aligner = Aligner(
        crs=CRS,
        processor=cls(ProcessorConfig(**cfg)),
        config=AlignerConfig(max_workers=-1),
    )
    aligner.load_thematic_data(DictLoader({"t": thematic}))
    aligner.load_reference_data(DictLoader(reference, data_dict_properties=props))
    return aligner.process([rd]).results["t"][rd]


def panel(ax, title, xlim, ylim):
    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    ax.set_aspect("equal")
    ax.set_title(title, fontsize=9, loc="left")
    ax.tick_params(labelsize=7)
    ax.grid(alpha=0.15)


def line(ax, geom, **kw):
    for part in getattr(geom, "geoms", [geom]):
        if part.is_empty:
            continue
        x, y = part.xy
        ax.plot(x, y, solid_capstyle="round", **kw)


def poly(ax, geom, **kw):
    for part in getattr(geom, "geoms", [geom]):
        if part.is_empty or part.geom_type != "Polygon":
            continue
        x, y = part.exterior.xy
        ax.fill(x, y, **kw)


def dots(ax, coords, **kw):
    xs, ys = zip(*coords) if coords else ([], [])
    ax.scatter(xs, ys, **kw)


def legend(ax, handles, **kw):
    ax.legend(handles=handles, fontsize=7, frameon=False, **kw)


def save(fig, name):
    fig.savefig(os.path.join(OUT, name), dpi=130, bbox_inches="tight")
    plt.close(fig)


def same(a, b):
    return a.equals_exact(b, 1e-6)


def deviation(result, reference):
    """Largest distance of a vertex of ``result`` to ``reference``."""
    return max(Point(c).distance(reference) for c in result.coords)


# ------------------------------------------------------------------ Network: graph
NET_REF = {
    "main1": LineString([(0, 0), (20, 0), (40, 0)]),
    "main2": LineString([(48, 0), (70, 0), (90, 0)]),  # gap between x=40 and 48
    "loop": LineString([(20, 0), (24, 4), (36, 4), (40, 0)]),  # parallel side route
}
NET_THEME = LineString(
    [(0, 1.4), (15, 1.0), (30, 1.6), (45, 1.5), (60, 1.2), (75, 1.6), (90, 1.4)]
)
NET_RD = 3.0

TAG_STYLE = {  # node tag -> (colour, marker, label)
    "ref_vertex": ("black", "s", "reference vertex (`ref_vertex`)"),
    "pseudo_ref_vertex_1": (
        C_THEME,
        "D",
        "thematic line crosses a reference line (`pseudo_ref_vertex_1`)",
    ),
    "pseudo_ref_vertex_2": (
        C_PINK,
        "o",
        "projection of a thematic vertex (`pseudo_ref_vertex_2`)",
    ),
    "theme_vertex": (C_THEME_EDGE, "o", "thematic vertex in a gap (`theme_vertex`)"),
}


def network_steps(thematic, reference, rd, config=None, correction_distance=0.01):
    """The steps of `NetworkGeometryProcessor._process_by_network` for one line,
    computed with the functions it calls. Returns a dict."""
    config = config or ProcessorConfig()
    reference = safe_unary_union(list(reference.values()))
    buffered = buffer_pos(thematic, rd)
    reference_intersection = _to_multi_network_fast(
        safe_intersection(reference, buffered)
    )
    theme_difference = _to_multi_network_fast(
        _difference_with_part_buffers(thematic, reference_intersection, rd)
    )
    graph = build_custom_network(
        input_geometry=thematic,
        theme_multiline=theme_difference,
        reference=reference,
        reference_intersection=reference_intersection,
        relevant_distance=rd,
        gap_threshold=0.1,
        snap_dist=correction_distance,
        backend=config.network_graph_backend,
    )
    options = _path_search_options(config, rd)
    path = find_best_path_in_network(
        thematic,
        graph,
        snap_strategy=config.snap_strategy,
        tolerance=rd,
        angle_threshold_degrees=config.angle_threshold_degrees,
        **options,
    )
    return {
        "reference": reference,
        "buffered": buffered,
        "reference_intersection": reference_intersection,
        "theme_difference": theme_difference,
        "graph": graph,
        "path": path,
        "options": options,
        "config": config,
    }


def draw_graph(ax, graph, node_alpha=1.0):
    styles = {
        "ref_lines": (C_REF, "-", 2.0),
        "theme_lines": (C_THEME_EDGE, "-", 2.0),
    }
    for u, v, data in graph.edges(data=True):
        colour, ls, lw = styles.get(data.get("tag"), (C_THEME_EDGE, "--", 1.6))
        ax.plot([u[0], v[0]], [u[1], v[1]], color=colour, ls=ls, lw=lw, zorder=2)
    for tag, (colour, marker, _) in TAG_STYLE.items():
        coords = [n for n, d in graph.nodes(data=True) if d.get("tag") == tag]
        if coords:
            dots(
                ax,
                coords,
                s=26 if marker != "s" else 22,
                c=colour,
                marker=marker,
                zorder=4,
                alpha=node_alpha,
                edgecolors="white",
                linewidths=0.5,
            )


def figure_network_graph():
    steps = network_steps(NET_THEME, NET_REF, NET_RD)
    graph, path = steps["graph"], steps["path"]
    # the same line as Aligner.process (the post-processing leaves it as is)
    processed = align(NetworkGeometryProcessor, NET_THEME, NET_REF, NET_RD)["result"]
    assert same(processed, path), (processed.wkt, path.wkt)

    tags = {}
    for _, _, d in graph.edges(data=True):
        tags[d["tag"]] = tags.get(d["tag"], 0) + 1
    ntags = {}
    for _, d in graph.nodes(data=True):
        ntags[d["tag"]] = ntags.get(d["tag"], 0) + 1
    print("N1 edges", tags, "nodes", ntags)
    assert tags == {"ref_lines": 13, "connection_pseudo_theme_vertex_removed": 2}
    assert ntags == {
        "ref_vertex": 8,
        "pseudo_ref_vertex_1": 2,
        "pseudo_ref_vertex_2": 4,
        "theme_vertex": 1,
    }, ntags
    theme_difference = steps["theme_difference"]
    assert theme_difference.length > 0

    fig, axes = plt.subplots(3, 1, figsize=(9, 6.4))
    xlim, ylim = (-4, 94), (-4, 10.5)
    ax = axes[0]
    panel(ax, f"(1) input and search area, rd = {NET_RD:g} m", xlim, ylim)
    poly(ax, steps["buffered"], fc="#e8f1f8", ec="none", zorder=0)
    line(ax, steps["reference"], color=C_REF, lw=1.0, ls=":", zorder=1)
    line(ax, steps["reference_intersection"], color=C_REF, lw=3.0, zorder=2)
    line(ax, NET_THEME, color=C_THEME, lw=1.6, zorder=3)
    dots(ax, list(NET_THEME.coords), s=14, c=C_THEME, zorder=3)
    line(ax, theme_difference, color=C_THEME_EDGE, lw=3.5, zorder=4)
    legend(
        ax,
        [
            Line2D([], [], color=C_THEME, lw=1.6, label="thematic line"),
            Line2D(
                [],
                [],
                color=C_REF,
                lw=3,
                label="reference within rd (`reference_intersection`)",
            ),
            Line2D(
                [],
                [],
                color=C_THEME_EDGE,
                lw=3.5,
                label="farther than rd from the reference (`thematic_difference`)",
            ),
        ],
        loc="upper right",
        ncol=1,
    )

    ax = axes[1]
    panel(ax, "(2) graph from `build_custom_network`", xlim, ylim)
    draw_graph(ax, graph)
    legend(
        ax,
        [
            Line2D([], [], color=C_REF, lw=2, label="`ref_lines` edge"),
            Line2D(
                [],
                [],
                color=C_THEME_EDGE,
                lw=1.6,
                ls="--",
                label="connector edge (gap)",
            ),
        ]
        + [
            Line2D([], [], color=c, marker=m, ls="", markersize=5, label=lab)
            for c, m, lab in TAG_STYLE.values()
        ],
        loc="upper right",
        ncol=2,
    )

    ax = axes[2]
    panel(ax, "(3) candidate paths and the best one", xlim, ylim)
    prep = _prepare_network_path_search(
        NET_THEME,
        graph,
        steps["config"].snap_strategy,
        NET_RD,
        steps["config"].angle_threshold_degrees,
    )
    candidates = [
        LineString(p)
        for p in all_simple_paths(graph, prep["start_node"], prep["end_node"])
    ]
    scorer = get_path_scorer(None)
    rows = []
    for cand in candidates:
        rows.append((scorer(cand, NET_THEME), cand))
    rows.sort(key=lambda r: r[0])
    print("N1 candidates (score distance, length):")
    for score, cand in rows:
        print(f"   {score:.3f}  {cand.length:.1f}  {len(cand.coords)} vertices")
    assert len(rows) == 2 and same(rows[0][1], path)
    assert rows[0][0] < rows[1][0]
    line(ax, NET_THEME, color=C_THEME, lw=1.2, ls=":", zorder=1)
    line(ax, rows[1][1], color=C_REF, lw=2.2, ls="--", zorder=2)
    line(ax, path, color=C_RESULT, lw=3.0, zorder=3)
    ax.text(
        26,
        5.2,
        f"via the side route: score {rows[1][0]:.2f}",
        fontsize=7.5,
        color="#555",
    )
    ax.text(48, -3.6, f"best: score {rows[0][0]:.2f}", fontsize=7.5, color=C_RESULT)
    legend(
        ax,
        [
            Line2D([], [], color=C_RESULT, lw=3, label="best path = result"),
            Line2D([], [], color=C_REF, lw=2.2, ls="--", label="other candidate"),
            Line2D([], [], color=C_THEME, lw=1.2, ls=":", label="thematic line"),
        ],
        loc="upper right",
    )
    fig.tight_layout()
    save(fig, "network_graph.png")
    return {"nodes": graph.number_of_nodes(), "edges": graph.number_of_edges()}


# -------------------------------------------------------------- Network: scoring
SCORE_THEME = LineString([(0, 0), (10, 0), (20, 0), (30, 0), (40, 0)])
ZIGZAG = [(0, 0), (10, 1.5), (20, -1.5), (30, 1.5), (40, 0)]
OFFSET = [(0, 0), (5, 3), (35, 3), (40, 0)]


def figure_network_scoring():
    graph = new_graph()
    for route in (ZIGZAG, OFFSET):
        for u, v in zip(route, route[1:]):
            graph.add_edge(
                u,
                v,
                length=math.dist(u, v),
                tag="ref_lines",
                geometry=LineString([u, v]),
            )
    zig, off = LineString(ZIGZAG), LineString(OFFSET)
    table = []
    for name in available_path_scorers():
        scorer = get_path_scorer(name)
        best = find_best_path_in_network(
            SCORE_THEME,
            graph,
            tolerance=1.0,
            path_scoring=name,
            max_paths=50,
            weight="closeness",
        )
        picked = "zigzag" if same(best, zig) else "offset"
        table.append((name, scorer(zig, SCORE_THEME), scorer(off, SCORE_THEME), picked))
    print("scoring table (strategy, zigzag, offset, picks):")
    for row in table:
        print(f"   {row[0]:14s} {row[1]:7.3f} {row[2]:7.3f} {row[3]}")
    expected = {
        "distance": (0.881, 1.667, "zigzag"),
        "hausdorff": (1.5, 3.0, "zigzag"),
        "frechet": (1.5, 3.041, "zigzag"),
        "turning_angle": (12.615, 8.67, "offset"),
    }
    assert {r[0] for r in table} == set(expected)
    for name, a, b, picked in table:
        assert (round(a, 3), round(b, 3), picked) == expected[name], (
            name,
            a,
            b,
            picked,
        )

    fig, ax = plt.subplots(figsize=(9, 2.6))
    panel(
        ax, "two candidate routes between the same start and end", (-3, 43), (-4.5, 5)
    )
    line(ax, SCORE_THEME, color=C_THEME, lw=1.6, ls=":", zorder=3)
    dots(ax, list(SCORE_THEME.coords), s=14, c=C_THEME, zorder=3)
    line(ax, zig, color=C_RESULT, lw=2.4, zorder=2)
    line(ax, off, color=C_BAD, lw=2.4, zorder=2)
    legend(
        ax,
        [
            Line2D([], [], color=C_THEME, lw=1.6, ls=":", label="thematic line"),
            Line2D(
                [], [], color=C_RESULT, lw=2.4, label="ZIGZAG: jagged, within 1.5 m"
            ),
            Line2D(
                [], [], color=C_BAD, lw=2.4, label="OFFSET: smooth, 3 m beside the line"
            ),
        ],
        loc="lower center",
        ncol=3,
    )
    fig.tight_layout()
    save(fig, "network_scoring.png")
    return table


# ----------------------------------------------------------------- Network: ring
ROOM_REF = {
    "outer": LineString([(0, 0), (16, 0), (16, 10), (0, 10), (0, 0)]),
    "wall": LineString([(10, 0), (10, 10)]),
}
ROOM_THEME = Polygon([(1, 0.8), (10.9, 0.8), (10.9, 10.8), (1, 10.8)])
ROOM_RD = 6.0


def figure_network_ring():
    ring = ROOM_THEME.exterior
    steps = network_steps(ring, ROOM_REF, ROOM_RD)
    graph = steps["graph"]
    faces = list(polygonize([d["geometry"] for _, _, d in graph.edges(data=True)]))
    original = Polygon(ring)
    rows = []
    for face in faces:
        rows.append((face, face.intersection(original).area / face.area))
    selected = [f for f, ratio in rows if ratio > 0.5]
    print("ring faces (area, share inside the input):")
    for face, ratio in rows:
        print(f"   {face.area:6.1f}  {ratio:.3f}")
    assert len(faces) == 2 and len(selected) == 1
    # the processor's own answer for the polygon
    result = align(NetworkGeometryProcessor, ROOM_THEME, ROOM_REF, ROOM_RD)["result"]
    assert same(result, selected[0]) or result.equals(selected[0]), result.wkt
    assert abs(result.area - 100.0) < 1e-6

    fig, axes = plt.subplots(1, 3, figsize=(10, 3.4))
    for ax, title in zip(
        axes,
        (
            "(1) input ring and reference lines",
            "(2) faces of the graph",
            "(3) the selected face = result",
        ),
    ):
        panel(ax, title, (-2.5, 18.5), (-2.5, 12.5))
    ax = axes[0]
    for geom in ROOM_REF.values():
        line(ax, geom, color=C_REF, lw=2.5)
    line(ax, ring, color=C_THEME, lw=1.8)
    ax = axes[1]
    for face, ratio in rows:
        chosen = any(face.equals(s) for s in selected)
        poly(
            ax,
            face,
            fc=C_RESULT if chosen else "#dddddd",
            ec="none",
            alpha=0.45,
            zorder=1,
        )
        c = face.centroid
        ax.text(
            c.x,
            c.y,
            f"{ratio * 100:.0f} %\ninside the input",
            ha="center",
            va="center",
            fontsize=7.5,
        )
    line(ax, ring, color=C_THEME, lw=1.2, ls=":", zorder=3)
    draw_graph(ax, graph)
    ax = axes[2]
    for geom in ROOM_REF.values():
        line(ax, geom, color=C_REF, lw=2.5)
    poly(ax, result, fc=C_RESULT, ec=C_RESULT, alpha=0.4, lw=2)
    line(ax, ring, color=C_THEME, lw=1.2, ls=":")
    fig.tight_layout()
    save(fig, "network_ring.png")
    return [(round(f.area, 1), round(r * 100)) for f, r in rows]


# ------------------------------------------------------------- Network: directed
DIR_REF = {
    "south": LineString([(0, 0), (50, 0), (100, 0)]),
    "north": LineString([(0, 8), (50, 8), (100, 8)]),
    "link_w": LineString([(0, 0), (0, 8)]),
    "link_e": LineString([(100, 0), (100, 8)]),
}
# `yes` = drive in the direction of the digitisation, `-1` = against it
DIR_PROPS = {
    "south": {"oneway": "yes"},
    "north": {"oneway": "-1"},
    "link_w": {},
    "link_e": {},
}
DIR_EAST = LineString([(0, 6.5), (50, 6), (100, 6.5)])
DIR_WEST = LineString(list(DIR_EAST.coords)[::-1])
DIR_RD = 7.0


def figure_network_directed():
    cases = [
        (
            "`NetworkGeometryProcessor`, eastbound line",
            NetworkGeometryProcessor,
            DIR_EAST,
        ),
        (
            "`DirectedNetworkGeometryProcessor`, eastbound",
            DirectedNetworkGeometryProcessor,
            DIR_EAST,
        ),
        (
            "`DirectedNetworkGeometryProcessor`, westbound",
            DirectedNetworkGeometryProcessor,
            DIR_WEST,
        ),
    ]
    results = []
    fig, axes = plt.subplots(3, 1, figsize=(8, 5.6), sharex=True)
    for ax, (title, cls, theme) in zip(axes, cases):
        res = align(cls, theme, DIR_REF, DIR_RD, props=DIR_PROPS)["result"]
        results.append(res)
        panel(ax, title, (-8, 108), (-4.5, 13))
        ax.set_aspect("auto")
        ax.title.set_fontsize(8)
        for geom in DIR_REF.values():
            line(ax, geom, color=C_REF, lw=2.2)
        # one-way arrows: south east, north west
        for x0, y0, x1, y1 in ((30, 0, 38, 0), (70, 8, 62, 8)):
            ax.annotate(
                "",
                xy=(x1, y1),
                xytext=(x0, y0),
                arrowprops=dict(arrowstyle="-|>", color="#444", lw=1.2),
            )
        line(ax, theme, color=C_THEME, lw=1.2, ls=":")
        dots(ax, [theme.coords[0]], s=18, c=C_THEME, zorder=5)
        line(ax, res, color=C_RESULT, lw=2.6, zorder=4, alpha=0.9)
    axes[0].text(
        102,
        10.6,
        "north: westbound only",
        fontsize=7,
        va="center",
        ha="right",
        color="#555",
    )
    axes[0].text(
        102,
        -2.8,
        "south: eastbound only",
        fontsize=7,
        va="center",
        ha="right",
        color="#555",
    )
    fig.tight_layout()
    save(fig, "network_directed.png")
    # the Anchor processors on the same scene (eastbound line)
    anchor_east = align(
        AnchorGeometryProcessor, DIR_EAST, DIR_REF, DIR_RD, props=DIR_PROPS
    )["result"]
    directed_anchor_east = align(
        DirectedAnchorGeometryProcessor, DIR_EAST, DIR_REF, DIR_RD, props=DIR_PROPS
    )["result"]
    print("anchor:", anchor_east.wkt, "| directed anchor:", directed_anchor_east.wkt)
    assert anchor_east.bounds[1] == 8.0
    assert list(directed_anchor_east.coords) == [
        (0.0, 8.0),
        (0.0, 0.0),
        (50.0, 0.0),
        (100.0, 0.0),
        (100.0, 8.0),
    ]
    undirected, east, west = results
    print("directed results:", undirected.wkt, "|", east.wkt, "|", west.wkt)
    assert (
        undirected.bounds[1] == 8.0 and east.bounds[1] == 0.0 and west.bounds[1] == 8.0
    )
    assert east.bounds[3] == 8.0  # via the two connecting links
    return results


# ----------------------------------------------------------------------- Anchor
ANCHOR_REF = {
    "leg1": shapely.segmentize(LineString([(0, 0), (120, 0)]), 20),
    "leg2": LineString([(120, 0), (120, 100)]),
    "leg3": LineString([(120, 100), (190, 100), (260, 100)]),
}
ANCHOR_THEME = LineString([(0, 3), (60, 4), (116, 3), (116, 103), (260, 103)])
ANCHOR_RD = 6.0


def anchor_matches(thematic, reference, rd, cls=AnchorGeometryProcessor):
    """The anchors of the line and the reference node each one is matched to
    (None: unmatched), recorded from the processor's own calls."""
    recorded = []
    original = anchor_module._select_network_node_by_snap_strategy

    def recording(point, graph, **kwargs):
        node = original(point, graph, **kwargs)
        if kwargs.get("tolerance"):  # the first lookup: the match within rd
            recorded.append((point, node))
        return node

    anchor_module._select_network_node_by_snap_strategy = recording
    try:
        result = align(cls, thematic, reference, rd)["result"]
    finally:
        anchor_module._select_network_node_by_snap_strategy = original
    processor = cls(ProcessorConfig())
    anchors = processor._anchor_points(thematic)
    assert len(anchors) == len(recorded)
    kinds = []
    coords = list(thematic.coords)
    corner_distances = [thematic.project(Point(c)) for c in coords[1:-1]]
    for a in anchors:
        d = thematic.project(a)
        if d in (0.0, thematic.length):
            kinds.append("start / end")
        elif any(abs(d - c) < 1e-6 for c in corner_distances):
            kinds.append("sharp angle")
        else:
            kinds.append("periodic")
    rows = []
    for a, kind, (_point, node) in zip(anchors, kinds, recorded):
        matched = node is not None and Point(node).distance(a) <= rd
        rows.append((a, kind, node if matched else None))
    return rows, result


def figure_anchor_steps():
    rows, result = anchor_matches(ANCHOR_THEME, ANCHOR_REF, ANCHOR_RD)
    print("anchors (x, y, kind, matched vertex):")
    for a, kind, node in rows:
        print(f"   ({a.x:7.2f}, {a.y:6.2f})  {kind:12s} {node}")
    unmatched = [a for a, _, n in rows if n is None]
    assert [k for _, k, _ in rows] == [
        "start / end",
        "periodic",
        "sharp angle",
        "periodic",
        "sharp angle",
        "periodic",
        "start / end",
    ]
    assert len(unmatched) == 2 and all(k == "periodic" for _, k, n in rows if n is None)
    # the distance of an unmatched anchor to the nearest reference vertex
    vertices = [Point(c) for geom in ANCHOR_REF.values() for c in geom.coords]
    nearest = [round(min(a.distance(v) for v in vertices), 1) for a in unmatched]
    print("A unmatched anchors: nearest vertex at", nearest, "m")
    assert nearest == [13.6, 10.4], nearest
    network = align(NetworkGeometryProcessor, ANCHOR_THEME, ANCHOR_REF, ANCHOR_RD)[
        "result"
    ]
    reference = unary_union(list(ANCHOR_REF.values()))
    dev_anchor, dev_network = deviation(result, reference), deviation(
        network, reference
    )
    print(
        f"A deviation from the reference: Anchor {dev_anchor:.2f} m, Network {dev_network:.2f} m"
    )
    print("A anchor result:", result.wkt)
    assert dev_network < 1e-6 and 3.99 < dev_anchor < 4.01, (dev_anchor, dev_network)

    # without the periodic anchors (spacing longer than the line) every anchor
    # is matched and the route follows the reference
    no_periodic = align(
        AnchorGeometryProcessor,
        ANCHOR_THEME,
        ANCHOR_REF,
        ANCHOR_RD,
        max_anchor_distance=400.0,
    )["result"]
    print("A without periodic anchors:", no_periodic.wkt)
    assert deviation(no_periodic, reference) < 1e-6

    fig, axes = plt.subplots(2, 1, figsize=(9, 7.6))
    xlim, ylim = (-10, 275), (-14, 118)
    ax = axes[0]
    panel(
        ax,
        f"(1) anchors on the thematic line and the reference vertex each is matched to (rd = {ANCHOR_RD:g} m)",
        xlim,
        ylim,
    )
    for geom in ANCHOR_REF.values():
        line(ax, geom, color=C_REF, lw=2.2, zorder=1)
        dots(ax, list(geom.coords), s=16, c="black", marker="s", zorder=2)
    line(ax, ANCHOR_THEME, color=C_THEME, lw=1.4, zorder=3)
    marker = {"start / end": "o", "sharp angle": "D", "periodic": "^"}
    for a, kind, node in rows:
        if node is not None:
            ax.plot([a.x, node[0]], [a.y, node[1]], color=C_RESULT, lw=1.6, zorder=3)
            ax.scatter(
                [a.x],
                [a.y],
                s=46,
                c=C_RESULT,
                marker=marker[kind],
                zorder=5,
                edgecolors="white",
            )
        else:
            ax.add_patch(
                plt.Circle(
                    (a.x, a.y),
                    ANCHOR_RD,
                    fill=False,
                    ec=C_BAD,
                    ls="--",
                    lw=1.0,
                    zorder=3,
                )
            )
            ax.scatter(
                [a.x],
                [a.y],
                s=46,
                c=C_BAD,
                marker=marker[kind],
                zorder=5,
                edgecolors="white",
            )
    legend(
        ax,
        [
            Line2D([], [], color=C_REF, lw=2.2, label="reference"),
            Line2D(
                [],
                [],
                color="black",
                marker="s",
                ls="",
                markersize=4,
                label="reference vertex",
            ),
            Line2D([], [], color=C_THEME, lw=1.4, label="thematic line"),
            Line2D(
                [],
                [],
                color=C_RESULT,
                marker="o",
                ls="",
                markersize=6,
                label="anchor, matched (o end, D angle, ^ periodic)",
            ),
            Line2D(
                [],
                [],
                color=C_BAD,
                marker="^",
                ls="",
                markersize=6,
                label="anchor without a vertex within rd (circle: rd)",
            ),
        ],
        loc="center right",
    )
    ax = axes[1]
    panel(
        ax,
        "(2) route between the anchors (green) and, for comparison, the Network result (dashed)",
        xlim,
        ylim,
    )
    for geom in ANCHOR_REF.values():
        line(ax, geom, color=C_REF, lw=2.2, zorder=1)
    line(ax, ANCHOR_THEME, color=C_THEME, lw=1.0, ls=":", zorder=2)
    line(ax, network, color="#444444", lw=1.6, ls="--", zorder=3)
    line(ax, result, color=C_RESULT, lw=2.8, zorder=4)
    for a in unmatched:
        ax.annotate(
            "unmatched anchor stays\nat its original position",
            xy=(a.x, a.y),
            xytext=(a.x + 14, a.y - 30 if a.y > 50 else a.y + 25),
            fontsize=7.5,
            arrowprops=dict(arrowstyle="-", color=C_BAD),
            color=C_BAD,
        )
    legend(
        ax,
        [
            Line2D([], [], color=C_RESULT, lw=2.8, label="Anchor result"),
            Line2D([], [], color="#444444", lw=1.6, ls="--", label="Network result"),
            Line2D([], [], color=C_THEME, lw=1.0, ls=":", label="thematic line"),
        ],
        loc="center right",
    )
    fig.tight_layout()
    save(fig, "anchor_steps.png")
    return rows, result, dev_anchor


# ---------------------------------------------------------- Network vs Anchor
SPUR_REF = {
    "main_w": LineString([(0, 0), (100, 0), (200, 0)]),
    "main_e": LineString([(200, 0), (300, 0), (400, 0)]),
    "spur": LineString([(200, 0), (200, 50), (200, 100)]),
}
SPUR_THEME = LineString(
    [(0, 3), (100, 3), (197, 3), (197, 100), (203, 100), (203, 3), (300, 3), (400, 3)]
)
SPUR_RD = 10.0

POOR_REF = {"street": LineString([(0, 0), (150, 0), (300, 0)])}
RICH_REF = {"street": shapely.segmentize(LineString([(0, 0), (150, 0), (300, 0)]), 25)}
STREET_THEME = LineString(
    [(0, 3), (50, 4), (100, 2), (150, 4), (200, 2), (250, 4), (300, 3)]
)
STREET_RD = 6.0


def figure_network_vs_anchor():
    cases = [
        (
            "(a) the line makes an out-and-back trip into a dead-end street",
            SPUR_THEME,
            SPUR_REF,
            SPUR_RD,
            (-10, 410),
            (-12, 112),
        ),
        (
            "(b) reference centreline with vertices only at the junction (y scale x 8)",
            STREET_THEME,
            POOR_REF,
            STREET_RD,
            (-10, 310),
            (-6, 9),
        ),
        (
            "(c) the same street with a vertex every 25 m (y scale x 8)",
            STREET_THEME,
            RICH_REF,
            STREET_RD,
            (-10, 310),
            (-6, 9),
        ),
    ]
    heights = [2.6, 1.5, 1.5]
    fig, axes = plt.subplots(
        3, 3, figsize=(11, sum(heights) + 1.2), gridspec_kw={"height_ratios": heights}
    )
    numbers = {}
    for row, (title, theme, reference, rd, xlim, ylim) in enumerate(cases):
        net = align(NetworkGeometryProcessor, theme, reference, rd)["result"]
        anc = align(AnchorGeometryProcessor, theme, reference, rd)["result"]
        ref_union = unary_union(list(reference.values()))
        numbers[row] = (net, anc, ref_union)
        for col, (name, res) in enumerate(
            (("input", None), ("Network", net), ("Anchor", anc))
        ):
            ax = axes[row, col]
            panel(ax, f"{title}\n{name}" if col == 0 else name, xlim, ylim)
            ax.set_aspect("auto")
            ax.title.set_fontsize(8)
            for geom in reference.values():
                line(ax, geom, color=C_REF, lw=2.2, zorder=1)
                if row > 0:
                    dots(ax, list(geom.coords), s=9, c="black", marker="s", zorder=2)
            line(
                ax,
                theme,
                color=C_THEME,
                lw=1.2,
                ls=":" if res is not None else "-",
                zorder=2,
            )
            if res is not None:
                line(ax, res, color=C_RESULT, lw=2.6, zorder=4)
                if row > 0:
                    dots(ax, list(res.coords), s=9, c=C_RESULT, zorder=5)
    legend(
        axes[0, 0],
        [
            Line2D([], [], color=C_REF, lw=2.2, label="reference"),
            Line2D([], [], color=C_THEME, lw=1.2, label="thematic line"),
            Line2D([], [], color=C_RESULT, lw=2.6, label="result"),
            Line2D(
                [],
                [],
                color="black",
                marker="s",
                ls="",
                markersize=3,
                label="reference vertex (b, c)",
            ),
        ],
        loc="upper right",
    )
    fig.tight_layout()
    save(fig, "network_vs_anchor.png")

    # the numbers quoted on the pages
    net_a, anc_a, _ = numbers[0]
    tip = Point(197, 100)
    out = {
        "spur_tip_network": tip.distance(net_a),
        "spur_tip_anchor": tip.distance(anc_a),
        "len_network": net_a.length,
        "len_anchor": anc_a.length,
    }
    net_b, anc_b, ref_b = numbers[1]
    net_c, anc_c, ref_c = numbers[2]
    out.update(
        poor_network=deviation(net_b, ref_b),
        poor_anchor=deviation(anc_b, ref_b),
        rich_network=deviation(net_c, ref_c),
        rich_anchor=deviation(anc_c, ref_c),
    )
    # why Network drops the spur: its paths are simple paths (no node twice), and
    # a trip into a dead end passes the junction twice
    steps = network_steps(SPUR_THEME, SPUR_REF, SPUR_RD)
    prep = _prepare_network_path_search(
        SPUR_THEME,
        steps["graph"],
        steps["config"].snap_strategy,
        SPUR_RD,
        steps["config"].angle_threshold_degrees,
    )
    paths = [
        list(p)
        for p in all_simple_paths(steps["graph"], prep["start_node"], prep["end_node"])
    ]
    print("spur: simple paths in the Network graph:", len(paths))
    assert len(paths) == 1 and all((200.0, 100.0) not in p for p in paths)
    # why Anchor keeps it: the anchors at both corners of the spur are matched to
    # its tip, so the route is forced into and out of the dead end
    rows, _ = anchor_matches(SPUR_THEME, SPUR_REF, SPUR_RD)
    print("spur anchors (x, y, kind, matched vertex):")
    for a, kind, node in rows:
        print(f"   ({a.x:7.2f}, {a.y:6.2f})  {kind:12s} {node}")
    tips = [n for _, _, n in rows if n == (200.0, 100.0)]
    assert len(tips) == 2, rows
    print("comparison numbers:", {k: round(v, 2) for k, v in out.items()})
    print("(b) Anchor:", anc_b.wkt)
    assert out["spur_tip_network"] > 90 and out["spur_tip_anchor"] < 4, out
    assert out["len_anchor"] - out["len_network"] > 190, out
    assert out["poor_network"] < 1e-6 and out["rich_network"] < 1e-6, out
    assert out["poor_anchor"] > 1.5 and out["rich_anchor"] < 1e-6, out
    return out


# --------------------------------------------------------------------- Topology
def figure_topology():
    import sys as _sys

    _sys.path.insert(0, os.path.join(OUT, "..", "..", "..", "tests"))
    from test_topology import _GRID_2X2_420

    from shapely import from_wkt

    thematic = {k: from_wkt(v) for k, v in _GRID_2X2_420[0].items()}
    reference = {k: from_wkt(v) for k, v in _GRID_2X2_420[1].items()}
    rd = 2.0
    results = {}
    aligners = {}
    for name, cls in (
        ("network", NetworkGeometryProcessor),
        ("topology", TopologyProcessor),
    ):
        aligner = Aligner(
            crs=CRS,
            processor=cls(ProcessorConfig()),
            config=AlignerConfig(max_workers=-1),
        )
        aligner.load_thematic_data(DictLoader(thematic))
        aligner.load_reference_data(DictLoader(reference))
        res = aligner.process([rd]).results
        results[name] = res
        aligners[name] = aligner
    geoms = {n: {k: r[k][rd]["result"] for k in r} for n, r in results.items()}

    def overlaps(g):
        keys = sorted(g)
        out = []
        for i, a in enumerate(keys):
            for b in keys[i + 1 :]:
                o = g[a].intersection(g[b])
                if o.area > 1e-6:
                    out.append((a, b, o))
        return out

    over_network, over_topology = overlaps(geoms["network"]), overlaps(
        geoms["topology"]
    )
    union_topology = unary_union(list(geoms["topology"].values()))
    union_network = unary_union(list(geoms["network"].values()))
    area_input = unary_union(list(thematic.values())).area
    sum_network = sum(g.area for g in geoms["network"].values())
    overlap_area = sum(o.area for _, _, o in over_network)
    print(
        f"T input area {area_input:.2f}; Network: sum {sum_network:.2f}, union {union_network.area:.2f}, overlap {overlap_area:.2f}; Topology: union {union_topology.area:.2f}, overlaps {len(over_topology)}"
    )
    print(
        "T areas network:", {k: round(g.area, 2) for k, g in geoms["network"].items()}
    )
    print(
        "T areas topology:", {k: round(g.area, 2) for k, g in geoms["topology"].items()}
    )
    assert round(area_input, 2) == 400.0
    assert round(overlap_area, 2) == 10.12 and not over_topology
    assert (
        round(union_topology.area, 2) == 400.0 and union_topology.geom_type == "Polygon"
    )
    assert all(
        g.geom_type == "Polygon" and g.is_valid for g in geoms["topology"].values()
    )

    processor = aligners["topology"].processor
    resolved = next(iter(processor._resolved_cache.values()))
    arcs = processor.thematic_geometries_to_process
    reverted = [k for k, v in resolved["arcs"].items() if v["result"] is None]
    nodes = resolved["node_positions"]
    print("T arcs:", {k: len(a.coords) for k, a in arcs.items()}, "reverted:", reverted)
    print("T node positions:", nodes)
    remarks = {
        k: r[rd]["properties"].get("brdr_remark")
        for k, r in results["topology"].items()
    }
    print("T remarks:", remarks)
    assert reverted == [5], reverted
    # the four-way junction: the nearest reference vertex is just outside rd
    assert round(Point(9.9, 11.1).distance(Point(8.6, 9.5)), 2) == 2.06
    # which step reverted arc 5? Redo the steps of `_resolve_arcs` by hand.
    network = processor._delegate(NetworkGeometryProcessor)
    reference_data = aligners["topology"].reference_data
    raw = {
        k: network.process(
            correction_distance=0.01,
            mitre_limit=10,
            reference_data=reference_data,
            input_geometry=g,
            relevant_distance=rd,
        )
        for k, g in arcs.items()
    }
    after_crossing = _resolve_crossing_arcs(raw, arcs, nodes)
    reverted_by_crossing = [k for k, v in after_crossing.items() if v["result"] is None]
    print("T arcs reverted by _resolve_crossing_arcs:", reverted_by_crossing)
    print(
        "T arcs without a result from the Network processor:",
        [k for k, v in raw.items() if v["result"] is None or v["result"].is_empty],
    )
    assert reverted_by_crossing == [5], reverted_by_crossing
    assert (
        ProcessRemark.TOPOLOGY_ARC_REVERTED_TO_KEEP_TOPOLOGY in remarks["p01"]
    ), remarks
    assert (
        ProcessRemark.TOPOLOGY_ARC_REVERTED_TO_KEEP_TOPOLOGY in remarks["p11"]
    ), remarks

    fig, axes = plt.subplots(1, 3, figsize=(11, 3.9))
    view = ((-1.5, 22), (-1.5, 22))
    titles = (
        "(1) arcs of the input (`_generate_topo`)",
        f"(2) each polygon on its own: overlap {overlap_area:.1f} m²",
        "(3) `TopologyProcessor`: no gap, no overlap",
    )
    for ax, title in zip(axes, titles):
        panel(ax, title, *view)
        ax.title.set_fontsize(8)
        for geom in reference.values():
            line(ax, geom.exterior, color=C_REF, lw=1.2, ls="--")
    ax = axes[0]
    palette = [
        "#0072B2",
        "#E69F00",
        "#009E73",
        "#CC79A7",
        "#56B4E9",
        "#D55E00",
        "#F0E442",
        "#000000",
    ]
    for k, arc in arcs.items():
        line(ax, arc, color=palette[k % len(palette)], lw=2.4)
        mid = arc.interpolate(0.5, normalized=True)
        ax.text(
            mid.x,
            mid.y,
            str(k),
            fontsize=8,
            weight="bold",
            ha="center",
            va="center",
            bbox=dict(fc="white", ec="none", alpha=0.8, pad=0.5),
        )
    dots(ax, list(nodes), s=30, c="black", zorder=5)
    ax = axes[1]
    for geom in geoms["network"].values():
        poly(ax, geom, fc=C_RESULT, ec=C_RESULT, alpha=0.18, lw=1.4)
    for _, _, o in over_network:
        poly(ax, o, fc=C_BAD, ec=C_BAD, alpha=0.85)
    ax = axes[2]
    for geom in geoms["topology"].values():
        poly(ax, geom, fc=C_RESULT, ec=C_RESULT, alpha=0.25, lw=1.6)
    for k in reverted:
        line(ax, arcs[k], color=C_BAD, lw=1.8, ls=":")
    for node, position in nodes.items():
        if node != position:
            ax.annotate(
                "",
                xy=position,
                xytext=node,
                arrowprops=dict(arrowstyle="-|>", color="black", lw=1.0),
            )
    dots(ax, list(nodes.values()), s=30, c="black", zorder=5)
    legend(
        ax,
        [
            Line2D([], [], color=C_REF, lw=1.2, ls="--", label="reference"),
            Line2D([], [], color=C_RESULT, lw=1.6, label="aligned"),
            Line2D(
                [], [], color=C_BAD, lw=1.8, ls=":", label="arc 5: original returned"
            ),
            Line2D(
                [],
                [],
                color="black",
                marker="o",
                ls="",
                markersize=4,
                label="node: original -> resolved",
            ),
        ],
        loc="lower right",
        bbox_to_anchor=(1.0, -0.02),
    )
    axes[1].legend(
        handles=[Line2D([], [], color=C_BAD, lw=6, alpha=0.85, label="overlap")],
        fontsize=7,
        frameon=False,
        loc="lower right",
    )
    fig.tight_layout()
    save(fig, "topology_grid.png")
    return {
        "overlap": overlap_area,
        "arcs": len(arcs),
        "nodes": len(nodes),
        "reverted": reverted,
    }


if __name__ == "__main__":
    print(figure_network_graph())
    print(figure_network_scoring())
    print(figure_network_ring())
    figure_network_directed()
    figure_anchor_steps()
    print(figure_network_vs_anchor())
    print(figure_topology())
