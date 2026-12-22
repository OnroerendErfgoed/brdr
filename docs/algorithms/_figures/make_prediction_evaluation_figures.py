"""
Figures and printed tables for the algorithm pages ``prediction.qmd`` and
``evaluation.qmd`` (issue #455).

Everything is computed with the brdr code itself from one small, fixed example
(no network, no random data), so the pages can be regenerated and checked:

    python docs/algorithms/_figures/make_prediction_evaluation_figures.py

Needs matplotlib (``pip install matplotlib``; brdr's ``viz`` extra). It writes
the PNG files next to this script and prints the tables that are copied into
the pages. The script asserts the numbers the pages quote, so it fails when the
algorithm changes and the pages need an update.
"""

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from brdr.aligner import Aligner  # noqa: E402
from brdr.configs import AlignerConfig  # noqa: E402
from brdr.constants import DIFF_AREA_FIELD_NAME  # noqa: E402
from brdr.constants import DIFF_PERCENTAGE_FIELD_NAME  # noqa: E402
from brdr.constants import EQUAL_REFERENCE_FEATURES_FIELD_NAME  # noqa: E402
from brdr.constants import EVALUATION_FIELD_NAME  # noqa: E402
from brdr.constants import FULL_ACTUAL_FIELD_NAME  # noqa: E402
from brdr.constants import FULL_BASE_FIELD_NAME  # noqa: E402
from brdr.constants import OD_ALIKE_FIELD_NAME  # noqa: E402
from brdr.constants import PREDICTION_COUNT  # noqa: E402
from brdr.constants import PREDICTION_SCORE  # noqa: E402
from brdr.constants import STABILITY  # noqa: E402
from brdr.constants import ZERO_STREAK  # noqa: E402
from brdr.enums import AlignerResultType  # noqa: E402
from brdr.enums import DiffMetric  # noqa: E402
from brdr.enums import FullReferenceStrategy  # noqa: E402
from brdr.geometry_utils import geom_from_wkt  # noqa: E402
from brdr.loader import DictLoader  # noqa: E402
from brdr.predictor import _drop_trivial_baseline_streak  # noqa: E402
from brdr.utils.metrics import determine_stability  # noqa: E402
from brdr.utils.metrics import (  # noqa: E402
    get_geometry_difference_metrics_from_processresults,
)

OUT = Path(__file__).resolve().parent
CRS = "EPSG:31370"
THEMATIC_WKT = "POLYGON ((0 0, 0 9, 5 10, 10 0, 0 0))"
REFERENCE_WKT = "POLYGON ((0 1, 0 10, 8 10, 10 1, 0 1))"
DISTANCES = [float(d) for d in np.arange(0, 3.1, 0.1).round(2)]

# Colour-blind safe (Okabe-Ito); the same meaning on every figure.
C_THEMATIC = "#0072B2"
C_REFERENCE = "#7f7f7f"
C_RESULT = "#009E73"
C_STREAK = "#E69F00"
C_UNSTABLE = "#D55E00"


def _aligner(thematic=THEMATIC_WKT, properties=None, reference=REFERENCE_WKT, **cfg):
    aligner = Aligner(crs=CRS, config=AlignerConfig(**cfg))
    aligner.load_thematic_data(
        DictLoader(
            {"t1": geom_from_wkt(thematic)},
            data_dict_properties={"t1": properties} if properties else None,
        )
    )
    aligner.load_reference_data(DictLoader({"r1": geom_from_wkt(reference)}))
    return aligner


def _draw_polygon(ax, geom, **kwargs):
    for part in getattr(geom, "geoms", [geom]):
        x, y = part.exterior.xy
        ax.fill(x, y, **kwargs)


def _geometry_panel(ax, result, title):
    reference = geom_from_wkt(REFERENCE_WKT)
    thematic = geom_from_wkt(THEMATIC_WKT)
    _draw_polygon(ax, reference, fc="none", ec=C_REFERENCE, lw=1.5, ls="--")
    _draw_polygon(ax, result, fc=C_RESULT, ec=C_RESULT, alpha=0.35, lw=0)
    _draw_polygon(ax, result, fc="none", ec=C_RESULT, lw=2)
    _draw_polygon(ax, thematic, fc="none", ec=C_THEMATIC, lw=1.2, ls=":")
    ax.set_aspect("equal")
    ax.set_xlim(-0.8, 10.8)
    ax.set_ylim(-0.8, 10.8)
    ax.set_title(title, fontsize=9)
    ax.set_xticks([])
    ax.set_yticks([])


def _legend(fig):
    from matplotlib.lines import Line2D

    handles = [
        Line2D([], [], color=C_THEMATIC, lw=1.2, ls=":", label="thematic (input)"),
        Line2D([], [], color=C_REFERENCE, lw=1.5, ls="--", label="reference"),
        Line2D([], [], color=C_RESULT, lw=2, label="aligned result"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=3, frameon=False, fontsize=8)


def prediction_series():
    """
    Redo, step by step, what AlignerPredictor.predict does for the example, and
    check that it agrees with Aligner.predict.
    """
    aligner = _aligner()
    # AlignerPredictor.predict: coverage_ratio > 0.75, so 0, max+0.1 and max+1 are added
    rd_prediction = sorted(set(DISTANCES + [0.0, 3.1, 4.0]))
    aligner_result = aligner.process(relevant_distances=rd_prediction)
    process_result = aligner_result.results["t1"]
    diffs = get_geometry_difference_metrics_from_processresults(
        process_result,
        aligner.thematic_data.features["t1"].geometry,
        None,
        diff_metric=DiffMetric.SYMMETRICAL_AREA_CHANGE,
    )
    stability = determine_stability(rd_prediction, list(diffs.values()))

    predicted = _aligner().predict(relevant_distances=DISTANCES)
    scores = {
        rd: pr["properties"][PREDICTION_SCORE]
        for rd, pr in predicted.results["t1"].items()
        if PREDICTION_SCORE in pr["properties"]
    }
    streaks = {
        rd: s[ZERO_STREAK] for rd, s in stability.items() if s[ZERO_STREAK] is not None
    }
    assert {rd: s[3] for rd, s in streaks.items()} == scores, (streaks, scores)
    assert scores == {0.0: 22.5, 1.1: 32.5, 2.5: 37.5}, scores
    return aligner, rd_prediction, process_result, diffs, stability, streaks, predicted


def figure_candidates(process_result):
    fig, axes = plt.subplots(1, 3, figsize=(8.6, 3.3))
    for ax, rd in zip(axes, (0.0, 1.1, 2.5)):
        _geometry_panel(
            ax, process_result[rd]["result"], f"candidate at relevant_distance = {rd}"
        )
    _legend(fig)
    fig.tight_layout(rect=(0, 0.07, 1, 1))
    fig.savefig(OUT / "prediction_candidates.png", dpi=130)
    plt.close(fig)


def figure_curve(rd_prediction, diffs, stability, streaks):
    fig, ax = plt.subplots(figsize=(8.6, 3.8))
    xs = list(diffs.keys())
    ys = list(diffs.values())
    for start, (_, end, _, score) in streaks.items():
        ax.axvspan(start, end, color=C_STREAK, alpha=0.25, lw=0)
        ax.text(
            (start + end) / 2,
            max(ys) * 1.06,
            f"zero-streak {start}–{end}\nscore {score}",
            ha="center",
            va="bottom",
            fontsize=8,
        )
    ax.plot(xs, ys, color="#444444", lw=1, zorder=2)
    for x, y in zip(xs, ys):
        added = x not in DISTANCES
        stable = stability.get(x, {}).get(STABILITY, False)
        ax.scatter(
            [x],
            [y],
            s=28,
            zorder=3,
            facecolor="white" if added else (C_RESULT if stable else C_UNSTABLE),
            edgecolor="#444444" if added else (C_RESULT if stable else C_UNSTABLE),
        )
    ax.set_xlabel("relevant_distance (m)")
    ax.set_ylabel("symmetrical area change (m²)")
    ax.set_ylim(-1, max(ys) * 1.3)
    from matplotlib.lines import Line2D

    ax.legend(
        handles=[
            Line2D(
                [],
                [],
                marker="o",
                ls="",
                color=C_RESULT,
                label=f"{STABILITY} = True",
            ),
            Line2D(
                [],
                [],
                marker="o",
                ls="",
                color=C_UNSTABLE,
                label=f"{STABILITY} = False",
            ),
            Line2D(
                [],
                [],
                marker="o",
                ls="",
                mfc="white",
                mec="#444444",
                color="#444444",
                label="added by predict (3.1 and 4.0), not returned",
            ),
        ],
        loc="center right",
        fontsize=8,
        frameon=False,
    )
    fig.tight_layout()
    fig.savefig(OUT / "prediction_stability_curve.png", dpi=130)
    plt.close(fig)


def trivial_streak_demo():
    """The #374 case: a changing series whose only flat step is 0.0-0.1."""
    rds = [0.0, 0.1, 0.2, 0.3, 0.4, 0.5]
    rows = []
    for label, diffs in (
        ("keeps changing", [0.0, 0.0, 2.1, 4.8, 7.7, 11.0]),
        ("later plateau", [0.0, 0.0, 2.1, 4.8, 4.8, 4.8]),
    ):
        before = determine_stability(rds, diffs)
        after = {rd: dict(v) for rd, v in before.items()}
        _drop_trivial_baseline_streak(rds, after)
        rows.append((label, diffs, before[0.0][ZERO_STREAK], after[0.0][ZERO_STREAK]))
    assert rows[0][2] is not None and rows[0][3] is None
    assert rows[1][3] is not None
    return rows


def figure_trivial(rows):
    rds = [0.0, 0.1, 0.2, 0.3, 0.4, 0.5]
    fig, axes = plt.subplots(1, 2, figsize=(8.6, 3.0), sharey=True)
    for ax, (label, diffs, before, after) in zip(axes, rows):
        ax.plot(rds, diffs, "o-", color="#444444", lw=1)
        if before is not None:
            ax.axvspan(before[0], before[1], color=C_STREAK, alpha=0.3, lw=0)
        verdict = (
            "streak kept: a later plateau exists"
            if after is not None
            else "streak dropped (#374): no prediction"
        )
        ax.set_title(f"{label}\n{verdict}", fontsize=9)
        ax.set_xlabel("relevant_distance (m)")
    axes[0].set_ylabel("difference metric")
    fig.tight_layout()
    fig.savefig(OUT / "prediction_trivial_streak.png", dpi=130)
    plt.close(fig)


def _base_observation(relevant_distance):
    """The stored description (brdr_observations) of an earlier alignment."""
    base = _aligner(log_metadata=True, add_observations=True)
    result = base.process(relevant_distances=[relevant_distance])
    process_result = result.get_results(aligner=base)["t1"][relevant_distance]
    return process_result["result"], json.dumps(process_result["observations"])


def evaluation_scenarios():
    """Run evaluate() with the settings the page compares; return the rows."""
    scenarios = []

    def run(label, aligner, **kwargs):
        result = aligner.evaluate(relevant_distances=DISTANCES, **kwargs)
        evaluated = result.get_results(
            aligner=aligner, result_type=AlignerResultType.EVALUATED_PREDICTIONS
        )["t1"]
        rows = []
        for rd, pr in sorted(evaluated.items()):
            props = pr["properties"]
            rows.append(
                (
                    rd,
                    props[EVALUATION_FIELD_NAME].name,
                    props[PREDICTION_SCORE],
                    props.get(PREDICTION_COUNT),
                )
            )
        scenarios.append((label, rows))

    run("default", _aligner())
    run("max_predictions=1", _aligner(), max_predictions=1)
    run(
        "max_predictions=1, multi_to_best_prediction=False",
        _aligner(),
        max_predictions=1,
        multi_to_best_prediction=False,
    )
    run(
        "PREFER_FULL_REFERENCE",
        _aligner(),
        full_reference_strategy=FullReferenceStrategy.PREFER_FULL_REFERENCE,
    )
    run(
        "ONLY_FULL_REFERENCE",
        _aligner(),
        full_reference_strategy=FullReferenceStrategy.ONLY_FULL_REFERENCE,
    )
    geom, observation = _base_observation(2.5)
    run(
        "stored observation of the 2.5 m result",
        _aligner(
            thematic=geom.wkt,
            properties={"brdr_observations": observation},
            add_observations=True,
        ),
        metadata_field="brdr_observations",
    )
    by_label = dict(scenarios)
    assert by_label["default"] == [
        (0.0, "TO_CHECK_PREDICTION_MULTI", 22.5, 3),
        (1.1, "TO_CHECK_PREDICTION_MULTI", 32.5, 3),
        (2.5, "TO_CHECK_PREDICTION_MULTI_FULL", 37.5, 3),
    ], by_label["default"]
    assert by_label["max_predictions=1"] == [
        (2.5, "TO_CHECK_PREDICTION_MULTI_FULL", 37.5, 3)
    ]
    assert by_label["max_predictions=1, multi_to_best_prediction=False"][0][:3] == (
        0.0,
        "TO_CHECK_ORIGINAL",
        -1,
    )
    assert by_label["PREFER_FULL_REFERENCE"][2] == (
        2.5,
        "TO_CHECK_PREDICTION_FULL",
        87.5,
        3,
    )
    assert by_label["ONLY_FULL_REFERENCE"] == [
        (2.5, "PREDICTION_UNIQUE_AND_FULL_REFERENCE", 87.5, 3)
    ]
    assert by_label["stored observation of the 2.5 m result"] == [
        (0.0, "EQUALITY_BY_ID_AND_FULL_REFERENCE", 100, 1)
    ], by_label["stored observation of the 2.5 m result"]
    return scenarios


def figure_evaluation(scenarios):
    """One bar per returned candidate: score, coloured by automatic / to check."""
    labels = []
    bars = []
    for label, rows in scenarios:
        for rd, name, score, _ in rows:
            labels.append(f"{label}  |  rd {rd}")
            bars.append((max(score, 0), name))
        labels.append("")
        bars.append(None)
    fig, ax = plt.subplots(figsize=(8.6, 6.0))
    for i, bar in enumerate(bars):
        if bar is None:
            continue
        score, name = bar
        color = C_UNSTABLE if name.startswith("TO_CHECK") else C_RESULT
        ax.barh(i, score, color=color, height=0.7)
        ax.text(
            score + 2,
            i,
            f"{name} ({score})" if score else name,
            va="center",
            fontsize=7,
        )
    ax.set_yticks(range(len(labels)), labels, fontsize=7)
    ax.invert_yaxis()
    ax.set_xlim(0, 190)
    ax.set_xlabel("brdr_prediction_score (-1 is shown as 0)")
    ax.set_title(
        "evaluate() on the example: green = can be automated, orange = to check",
        fontsize=9,
    )
    fig.tight_layout()
    fig.savefig(OUT / "evaluation_scenarios.png", dpi=130)
    plt.close(fig)


def comparison_table():
    """
    The comparison properties of get_observation_comparison_properties for the
    candidates, when the stored observation is the one of the 1.1 m result.
    """
    geom, observation = _base_observation(1.1)
    aligner = _aligner(
        thematic=geom.wkt,
        properties={"brdr_observations": observation},
        add_observations=True,
    )
    result = aligner.evaluate(
        relevant_distances=DISTANCES, metadata_field="brdr_observations"
    )
    evaluated = result.get_results(
        aligner=aligner, result_type=AlignerResultType.EVALUATED_PREDICTIONS
    )["t1"]
    rows = []
    for rd, pr in sorted(evaluated.items()):
        props = pr["properties"]
        rows.append(
            (
                rd,
                props[FULL_BASE_FIELD_NAME],
                props[FULL_ACTUAL_FIELD_NAME],
                props[EQUAL_REFERENCE_FEATURES_FIELD_NAME],
                props[OD_ALIKE_FIELD_NAME],
                round(props[DIFF_AREA_FIELD_NAME], 2),
                round(props[DIFF_PERCENTAGE_FIELD_NAME], 1),
                props[EVALUATION_FIELD_NAME].name,
                props[PREDICTION_SCORE],
            )
        )
    assert [r[7] for r in rows] == [
        "EQUALITY_BY_ID",
        "TO_CHECK_PREDICTION_MULTI_FULL",
    ], rows
    return rows


def diff_metric_table(process_result):
    """Value of each polygon metric for the example at the three candidates."""
    from brdr.utils.metrics import get_geometry_difference_metrics_from_processresult

    thematic = geom_from_wkt(THEMATIC_WKT)
    reference_union = geom_from_wkt(REFERENCE_WKT)
    rows = []
    for metric in DiffMetric:
        if metric == DiffMetric.LINE_CHANGE_BETWEEN_DISTANCES:
            continue
        rows.append(
            (
                metric.name,
                [
                    get_geometry_difference_metrics_from_processresult(
                        process_result[rd], thematic, reference_union, metric
                    )
                    for rd in (0.0, 1.1, 2.5)
                ],
            )
        )
    return rows


def main():
    aligner, rd_prediction, process_result, diffs, stability, streaks, _ = (
        prediction_series()
    )
    figure_candidates(process_result)
    figure_curve(rd_prediction, diffs, stability, streaks)
    rows = trivial_streak_demo()
    figure_trivial(rows)
    scenarios = evaluation_scenarios()
    figure_evaluation(scenarios)

    print("== series (rd, diff, brdr_stability, zero_streak)")
    for rd in rd_prediction:
        print(rd, diffs[rd], stability.get(rd, {}).get(STABILITY), end=" ")
        print(stability.get(rd, {}).get(ZERO_STREAK))
    print("== #374 demo (label, diffs, streak before, streak after)")
    for row in rows:
        print(row)
    print("== evaluate scenarios")
    for label, srows in scenarios:
        print(label)
        for srow in srows:
            print("   ", srow)
    print("== comparison properties (base = 1.1 m result)")
    for row in comparison_table():
        print(row)
    print("== diff metrics at 0.0 / 1.1 / 2.5")
    for name, values in diff_metric_table(process_result):
        print(name, values)


if __name__ == "__main__":
    main()
