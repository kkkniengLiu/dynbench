#!/usr/bin/env python3
"""Render the prospective Lockbox-36 validation as Extended Data Fig. 6.

The script reads only the completed PBC-v2 audit artifacts. It does not rescore
models or alter the frozen ATLAS scorecard. BioKinema is shown only through its
contract-support audit because technical failures are NA and the Broad 10-ns
contract is not reportable under the primary criterion.
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
AUDIT = ROOT / "experiments" / "lockbox36" / "audits" / "pbc_v2"
BROAD_JSON = AUDIT / "broad_analysis.json"
DEEP_JSON = AUDIT / "deep_analysis.json"
MECHANISM_JSON = AUDIT / "failure_mode_audit.json"
OVERLAP_JSON = AUDIT / "training_overlap_sensitivity.json"
OUT = HERE / "ed6_lockbox36"
MM = 1 / 25.4

COLORS = {
    "ink": "#24282D",
    "muted": "#68717A",
    "grid": "#D8DDE2",
    "reference": "#22456F",
    "floor": "#C2384A",
    "confrover": "#7A4A9E",
    "mdgen": "#7E858D",
    "biokinema": "#D99A00",
    "temporal": "#2E8B7A",
    "geometry": "#8B5FA8",
}

mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans", "sans-serif"],
    "font.size": 6.4,
    "axes.labelsize": 6.8,
    "axes.titlesize": 7.2,
    "axes.titleweight": "normal",
    "axes.linewidth": 0.65,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "xtick.labelsize": 6.0,
    "ytick.labelsize": 6.0,
    "legend.fontsize": 6.0,
    "legend.frameon": False,
    "svg.fonttype": "none",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})


def load_json(path: Path, schema: str) -> dict:
    if not path.is_file():
        raise FileNotFoundError(f"required completed audit is missing: {path}")
    data = json.loads(path.read_text(encoding="utf-8"))
    if data.get("schema_version") != schema or data.get("status") != "PASS":
        raise RuntimeError(f"unexpected or incomplete audit: {path}")
    return data


def dump_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        raise RuntimeError(f"refusing to write empty source data: {path}")
    keys = list(rows[0])
    if any(list(row) != keys for row in rows):
        raise RuntimeError(f"inconsistent source-data columns: {path}")
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=keys)
        writer.writeheader()
        writer.writerows(rows)


def panel_label(ax, label: str, x: float = -0.055) -> None:
    ax.text(x, 1.10, label, transform=ax.transAxes, fontsize=8.5,
            fontweight="bold", ha="left", va="bottom", color=COLORS["ink"])


def error_point(ax, x: float, value: float, lo: float, hi: float,
                color: str, marker: str, label: str | None = None) -> None:
    ax.errorbar(x, value, yerr=[[value - lo], [hi - value]], fmt=marker,
                ms=5.0, mfc=color, mec="white", mew=0.4, color=color,
                ecolor=color, elinewidth=1.0, capsize=2.0, label=label, zorder=4)


def render() -> None:
    broad = load_json(BROAD_JSON, "lockbox36-broad-analysis-pbc-v2")
    deep = load_json(DEEP_JSON, "lockbox36-deep-analysis-pbc-v2")
    mechanism = load_json(MECHANISM_JSON, "lockbox36-pbc-v2-failure-mode-audit")
    overlap = load_json(OVERLAP_JSON, "lockbox36-pbc-v2-training-overlap-sensitivity")

    if not broad.get("analysis_frozen_before_scores") or not deep.get("analysis_frozen_before_scores"):
        raise RuntimeError("prospective analyses were not frozen before scoring")
    if overlap["screen_definition"]["flagged"] != [
        "26JK_1", "27AH_1", "9KVU_1", "9N2X_1", "9N2Y_1",
        "9PIR_1", "9VAI_1", "9VKD_1", "9W18_1",
    ]:
        raise RuntimeError("unexpected overlap-screen membership")

    # Panel a source data: primary prospective cohort and post-result overlap sensitivity.
    panel_a = []
    for cohort, label in (("full", "Full cohort"), ("unflagged", "Unflagged subset")):
        source = overlap["results"]["broad"][cohort]
        n = source["confrover"]["n"]
        for model in ("confrover", "mdgen"):
            row = source[model]
            panel_a.append({
                "cohort": label,
                "n_proteins": n,
                "model": "ConfRover" if model == "confrover" else "MDGen",
                "postgate_kinetic_pass": row["point"],
                "ci95_lo": row["ci95"][0],
                "ci95_hi": row["ci95"][1],
                "reference_anchor": 1.0,
                "iid_floor": 0.0,
                "bootstrap_draws": 2000,
            })

    # Panel b source data: independent temporal and Layer-4 components.
    panel_b = []
    for model in ("confrover", "mdgen"):
        row = mechanism["broad"][model]
        for metric, key in (
            ("Temporal majority", "temporal_majority_pass_fraction"),
            ("Layer-4 valid", "l4_valid_fraction"),
            ("Post-gate pass", "post_gate_pass_fraction"),
        ):
            panel_b.append({
                "model": "ConfRover" if model == "confrover" else "MDGen",
                "metric": metric,
                "fraction": row[key],
                "n_proteins": row["n_proteins"],
            })

    # Panel c source data: ten 100-frame windows are averaged within each Deep protein.
    panel_c = []
    for model in ("confrover", "mdgen"):
        row = deep["deep_1ns"][model]["anchor_gap_attainment"]
        panel_c.append({
            "model": "ConfRover" if model == "confrover" else "MDGen",
            "n_proteins": deep["deep_1ns"][model]["n_proteins"],
            "windows_per_protein": 10,
            "attainment": row["point"],
            "ci95_lo": row["lo"],
            "ci95_hi": row["hi"],
            "reference_anchor": 1.0,
            "iid_floor": 0.0,
            "bootstrap_draws": 2000,
        })

    # Panel d source data: reportability only, never a BioKinema performance ranking.
    broad_support = broad["reportability"]["10ns_biokinema_secondary"]
    deep_support = deep["reportability"]["10ns_biokinema_secondary"]
    panel_d = [
        {
            "reference_horizon": "Broad, 200 ns",
            "reference_frames_at_10ns": 21,
            "median_informative_temporal_metrics": broad_support["median_informative_temporal_metrics"],
            "p10_informative_temporal_metrics": broad_support["p10_informative_temporal_metrics"],
            "resolved_grid_cells": broad_support["resolved_cells"],
            "grid_cells": broad_support["grid_cells"],
            "primary_resolved": broad_support["primary_resolved"],
            "technical_coverage": broad["biokinema_10ns_secondary"]["coverage"],
            "technical_na": len(broad["biokinema_10ns_secondary"]["technical_failure_ids"]),
        },
        {
            "reference_horizon": "Deep, 1 us",
            "reference_frames_at_10ns": 101,
            "median_informative_temporal_metrics": deep_support["median_informative_temporal_metrics"],
            "p10_informative_temporal_metrics": deep_support["p10_informative_temporal_metrics"],
            "resolved_grid_cells": deep_support["resolved_cells"],
            "grid_cells": deep_support["grid_cells"],
            "primary_resolved": deep_support["primary_resolved"],
            "technical_coverage": deep["biokinema_10ns_secondary"]["coverage"],
            "technical_na": len(deep["biokinema_10ns_secondary"]["technical_failure_ids"]),
        },
    ]

    source_files = []
    for suffix, rows in (("a", panel_a), ("b", panel_b), ("c", panel_c), ("d", panel_d)):
        path = HERE / f"ed6_lockbox36_{suffix}_source_data.csv"
        dump_csv(path, rows)
        source_files.append(path.name)

    # Balanced 2 x 2 layout. Panel a carries the primary result through its
    # anchor lines and uncertainty, not through disproportionate panel area.
    fig = plt.figure(figsize=(180 * MM, 106 * MM), facecolor="white")
    grid = fig.add_gridspec(
        2, 2,
        left=0.075, right=0.975, bottom=0.12, top=0.91,
        wspace=0.34, hspace=0.67,
    )
    ax_a = fig.add_subplot(grid[0, 0])
    ax_b = fig.add_subplot(grid[0, 1])
    ax_c = fig.add_subplot(grid[1, 0])
    ax_d = fig.add_subplot(grid[1, 1])

    # a, prospective Broad comparison and overlap sensitivity.
    ax_a.axhline(1.0, color=COLORS["reference"], lw=0.8, ls=(0, (4, 2)), zorder=1)
    ax_a.axhline(0.0, color=COLORS["floor"], lw=0.8, ls=(0, (4, 2)), zorder=1)
    ax_a.text(-0.12, 0.985, "held-out reference", color=COLORS["reference"],
              fontsize=5.6, ha="left", va="top")
    ax_a.text(-0.12, 0.018, "i.i.d. floor", color=COLORS["floor"],
              fontsize=5.6, ha="left", va="bottom")
    cohort_x = {"Full cohort": 0.0, "Unflagged subset": 1.0}
    for model in ("ConfRover", "MDGen"):
        color = COLORS[model.lower()]
        marker = "o" if model == "ConfRover" else "s"
        model_rows = [r for r in panel_a if r["model"] == model]
        xs, ys = [], []
        for row in model_rows:
            x = cohort_x[row["cohort"]] + (-0.10 if model == "ConfRover" else 0.10)
            xs.append(x)
            ys.append(row["postgate_kinetic_pass"])
            error_point(ax_a, x, row["postgate_kinetic_pass"], row["ci95_lo"],
                        row["ci95_hi"], color, marker)
        ax_a.plot(xs, ys, color=color, lw=1.15, zorder=2)
        ax_a.text(1.15, ys[-1], f"{model}  {ys[-1]:.2f}", color=color,
                  fontsize=5.8, fontweight="bold", ha="left", va="center")
    ax_a.set_xlim(-0.24, 1.55)
    ax_a.set_ylim(-0.03, 1.05)
    ax_a.set_xticks([0, 1])
    ax_a.set_xticklabels(["Full\n(n = 36)", "Unflagged\n(n = 27)"])
    ax_a.set_ylabel("post-gate kinetic pass rate")
    ax_a.set_title("Prospective model-order reversal", loc="left", pad=9)
    ax_a.grid(axis="y", color=COLORS["grid"], lw=0.5, zorder=0)
    ax_a.text(0.50, -0.22, "same direction after overlap screening",
              transform=ax_a.transAxes, ha="center", va="top",
              fontsize=5.6, color=COLORS["muted"])
    panel_label(ax_a, "a", x=-0.12)

    # b, mechanism decomposition.
    metric_labels = ["Temporal majority", "Layer-4 valid", "Post-gate pass"]
    x = np.arange(3)
    for model, offset, marker in (("ConfRover", -0.07, "o"), ("MDGen", 0.07, "s")):
        vals = [next(r["fraction"] for r in panel_b if r["model"] == model and r["metric"] == metric)
                for metric in metric_labels]
        ax_b.plot(x + offset, vals, marker=marker, ms=4.8, lw=1.1,
                  color=COLORS[model.lower()], mec="white", mew=0.35, zorder=3)
        for xi, yi in zip(x + offset, vals):
            dy = 0.045 if model == "MDGen" else -0.055
            va = "bottom" if model == "MDGen" else "top"
            ax_b.text(xi, yi + dy, f"{yi:.2f}", color=COLORS[model.lower()],
                      fontsize=5.3, ha="center", va=va)
        ax_b.text(2.20, vals[-1], model, color=COLORS[model.lower()],
                  fontsize=5.8, fontweight="bold", ha="left", va="center")
    ax_b.set_xlim(-0.30, 2.72)
    ax_b.set_ylim(-0.02, 0.90)
    ax_b.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8])
    ax_b.set_xticks(x)
    ax_b.set_xticklabels(["Temporal\nmajority", "Layer-4\nvalid", "Post-gate\npass"])
    ax_b.set_ylabel("fraction of proteins")
    ax_b.set_title("Temporal and geometric components", loc="left", pad=9)
    ax_b.grid(axis="y", color=COLORS["grid"], lw=0.5, zorder=0)
    panel_label(ax_b, "b", x=-0.12)

    # c, Deep anchor-gap attainment.
    y_positions = {"ConfRover": 1.0, "MDGen": 0.0}
    ax_c.axvline(0.0, color=COLORS["floor"], lw=0.8, ls=(0, (4, 2)), zorder=1)
    ax_c.axvline(1.0, color=COLORS["reference"], lw=0.8, ls=(0, (4, 2)), zorder=1)
    for row in panel_c:
        model = row["model"]
        val, lo, hi = row["attainment"], row["ci95_lo"], row["ci95_hi"]
        ax_c.errorbar(val, y_positions[model], xerr=[[val - lo], [hi - val]],
                      fmt="o" if model == "ConfRover" else "s", ms=5.0,
                      mfc=COLORS[model.lower()], mec="white", mew=0.4,
                      color=COLORS[model.lower()], ecolor=COLORS[model.lower()],
                      elinewidth=1.0, capsize=2.0, zorder=3)
        ax_c.text(hi + 0.035, y_positions[model], f"{val:.2f}",
                  color=COLORS[model.lower()], fontsize=5.5,
                  fontweight="bold", ha="left", va="center")
    ax_c.set_xlim(-0.05, 1.05)
    ax_c.set_ylim(-0.55, 1.55)
    ax_c.set_yticks([0, 1])
    ax_c.set_yticklabels(["MDGen", "ConfRover"])
    ax_c.set_xlabel("fraction of reference-to-floor gap closed")
    ax_c.set_title("Deep references retain the reversal", loc="left", pad=9)
    ax_c.grid(axis="x", color=COLORS["grid"], lw=0.5, zorder=0)
    ax_c.text(0.5, -0.34, "10 windows per protein; n = 8",
              fontsize=5.4, color=COLORS["muted"], ha="center", va="top")
    panel_label(ax_c, "c", x=-0.12)

    # d, BioKinema reportability as a support table, not a score comparison.
    ax_d.axis("off")
    ax_d.set_title("Longer references restore reportability", loc="left", pad=9)
    columns = [0.64, 0.93]
    ax_d.text(columns[0], 0.94, "Broad\n200 ns", transform=ax_d.transAxes,
              ha="center", va="center", fontsize=6.0, fontweight="bold")
    ax_d.text(columns[1], 0.94, "Deep\n1 µs", transform=ax_d.transAxes,
              ha="center", va="center", fontsize=6.0, fontweight="bold")
    labels = ["Reference frames", "Median metrics", "Reportability"]
    values = [("21", "101"), ("2.0", "5.5"), ("5 / 15", "15 / 15")]
    ys = [0.68, 0.43, 0.18]
    for label, pair, y in zip(labels, values, ys):
        ax_d.text(0.00, y, label, transform=ax_d.transAxes, ha="left", va="center",
                  fontsize=5.6, color=COLORS["ink"])
        ax_d.plot(columns, [y, y], transform=ax_d.transAxes, color=COLORS["grid"],
                  lw=1.0, zorder=1, clip_on=False)
        for x0, value in zip(columns, pair):
            ax_d.scatter([x0], [y], transform=ax_d.transAxes, s=18,
                         facecolor=COLORS["biokinema"], edgecolor="white",
                         linewidth=0.5, zorder=2, clip_on=False)
            ax_d.text(x0, y + 0.075, value, transform=ax_d.transAxes,
                      ha="center", va="bottom", fontsize=5.4,
                      color=COLORS["biokinema"], fontweight="bold", zorder=3)
    ax_d.text(columns[0], 0.015, "unresolved", transform=ax_d.transAxes,
              ha="center", va="bottom", fontsize=5.3, color=COLORS["muted"])
    ax_d.text(columns[1], 0.015, "resolved", transform=ax_d.transAxes,
              ha="center", va="bottom", fontsize=5.3,
              color=COLORS["biokinema"], fontweight="bold")
    ax_d.set_xlim(0, 2)
    ax_d.set_ylim(0, 1)
    panel_label(ax_d, "d", x=-0.12)

    fig.canvas.draw()

    # Hard title-safe-zone and canvas-bound checks. The generic layout audit is
    # useful, but it does not guarantee that a legend or annotation has not
    # entered the title band. This figure uses no legends, and every title must
    # remain disjoint from all panel annotations.
    renderer = fig.canvas.get_renderer()
    fig_box = fig.bbox
    manual_problems = []
    for ax_name, ax in (("a", ax_a), ("b", ax_b), ("c", ax_c), ("d", ax_d)):
        title_box = ax.title.get_window_extent(renderer).expanded(1.02, 1.12)
        if not fig_box.contains(title_box.x0, title_box.y0) or not fig_box.contains(title_box.x1, title_box.y1):
            manual_problems.append(f"{ax_name}: title outside canvas")
        for text_artist in ax.texts:
            if text_artist is ax.title or text_artist.get_text() == ax_name:
                continue
            box = text_artist.get_window_extent(renderer)
            if title_box.overlaps(box):
                manual_problems.append(
                    f"{ax_name}: title overlaps annotation {text_artist.get_text()!r}"
                )

    # Use the same font-metric QA as the established figure pipeline.
    qa_path = ROOT / "submission_NMI" / "release" / "github_dynbench" / "figures" / "final_v5"
    sys.path.insert(0, str(qa_path))
    from qa_layout import audit, collisions, nmi_compliance  # type: ignore

    problems = []
    problems.extend(audit(fig, OUT.name, thresh=0.10, pad=1.0))
    problems.extend(collisions(fig, OUT.name, min_px2=4.0))
    problems.extend(nmi_compliance(fig, OUT.name))
    problems.extend(manual_problems)

    for suffix, kwargs in {
        ".svg": {}, ".pdf": {}, ".eps": {},
        ".png": {"dpi": 600}, ".tiff": {"dpi": 600},
    }.items():
        fig.savefig(OUT.with_suffix(suffix), facecolor="white", **kwargs)

    qa = {
        "schema": "lockbox36-ed6-figure-qa-v1",
        "status": "CLEAN" if not problems else "FAIL",
        "width_mm": 180.0,
        "height_mm": 106.0,
        "backend": "python-matplotlib",
        "editable_text": True,
        "panels": 4,
        "source_data": source_files,
        "text_qa_problems": problems,
        "claim_boundary": [
            "the prospective result does not replace the ATLAS scorecard",
            "the overlap-screened subset is post-result sensitivity analysis",
            "BioKinema is shown only through temporal-contract reportability",
            "technical failures are NA rather than zero",
        ],
    }
    (OUT.with_name(OUT.name + "_QA.json")).write_text(
        json.dumps(qa, indent=2) + "\n", encoding="utf-8")
    plt.close(fig)

    if problems:
        raise RuntimeError(f"figure QA failed with {len(problems)} problem(s)")


if __name__ == "__main__":
    render()
