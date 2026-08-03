#!/usr/bin/env python3
"""Render the learned-order and temporal-support audits as Extended Data.

The script is fail-closed: it requires the completed remote audit and never
generates placeholder values. All drawing and export steps use matplotlib.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
AUDIT_ROOT = ROOT / "audits" / "lowcost_results_20260802"
AUDIT = AUDIT_ROOT / "full50_v2"
MODEL_JSON = AUDIT / "model_order_stress" / "model_order_stress_summary.json"
CURVE_JSON = AUDIT / "temporal_resolution_curve" / "temporal_resolution_curve.json"
VERIFICATION_JSON = AUDIT_ROOT / "full50_v2_independent_verification.json"
OUT = HERE / "ed5_learned_order_and_temporal_support"
MM = 1 / 25.4

COLORS = {
    "ink": "#24282D",
    "muted": "#68717A",
    "grid": "#D8DDE2",
    "ensemble": "#6FA8CE",
    "temporal": "#E0895A",
    "horizon": "#337C80",
    "frames": "#8D72B4",
    "threshold": "#8A9299",
}

mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans", "sans-serif"],
    "font.size": 6.2,
    "axes.labelsize": 6.7,
    "axes.titlesize": 7.0,
    "axes.linewidth": 0.65,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "xtick.labelsize": 5.8,
    "ytick.labelsize": 5.8,
    "legend.fontsize": 5.7,
    "legend.frameon": False,
    "svg.fonttype": "none",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})


def load_json(path: Path) -> dict:
    if not path.is_file():
        raise FileNotFoundError(f"required completed audit is missing: {path}")
    return json.loads(path.read_text(encoding="utf-8"))


def dump_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        raise RuntimeError(f"refusing to write empty source data: {path}")
    keys = list(rows[0])
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=keys)
        writer.writeheader()
        writer.writerows(rows)


def panel_label(ax, label: str) -> None:
    ax.text(-0.12, 1.15, label, transform=ax.transAxes, fontsize=8,
            fontweight="bold", ha="left", va="bottom", color=COLORS["ink"])


def render() -> None:
    verification = load_json(VERIFICATION_JSON)
    model_data = load_json(MODEL_JSON)
    curve_data = load_json(CURVE_JSON)
    if verification.get("schema") != "dynbench-lowcost-independent-verification-v1":
        raise RuntimeError("unexpected independent-verification schema")
    if len(verification.get("temporal_resolution_curve", [])) != 12:
        raise RuntimeError("independent verification did not cover all 12 curve conditions")
    if model_data.get("schema") != "learned-ensemble-synthetic-order-summary-v1":
        raise RuntimeError("unexpected learned-order schema")
    if curve_data.get("schema") != "atlas-temporal-resolution-curve-v1":
        raise RuntimeError("unexpected temporal-resolution schema")

    model_rows = []
    for row in model_data["summary"]:
        model_rows.append({
            "model": {"bioemu": "BioEmu", "p2dflow": "P2DFlow",
                      "str2str": "Str2Str"}[row["model"]],
            "n_proteins": row["n_proteins"],
            "n_order_seeds": row["n_order_seeds"],
            "selected_frames_per_protein": model_data["selected_frames_per_protein"],
            "L2_ensemble": row["L2_mean"],
            "temporal_L3_mean": row["L3_temporal_mean"],
            "temporal_L3_min": row["L3_temporal_min"],
            "temporal_L3_max": row["L3_temporal_max"],
            "direct_reference_coordinate_matches": row["direct_copy_fingerprint_matches"],
        })

    curve_rows = []
    for row in curve_data["rows"]:
        curve_rows.append({
            "arm": row["arm"],
            "interval_ns": row["interval_ns"],
            "frames": row["frames"],
            "horizon_ns": row["horizon_ns"],
            "n_proteins": row["n_proteins"],
            "n_floor_seeds": row["n_floor_seeds"],
            "bootstrap_draws": row["bootstrap_draws"],
            "oracle": row["oracle_kinetic_pass"],
            "floor_mean": row["floor_kinetic_pass_mean"],
            "oracle_minus_floor": row["oracle_minus_floor"],
            "gap_ci95_lo": row["gap_ci95_lo"],
            "gap_ci95_hi": row["gap_ci95_hi"],
            "informative_metrics_median": row["informative_metrics_median"],
            "informative_metrics_p10": row["informative_metrics_p10"],
            "resolved_at_gap_0.30_support_3": row["resolved_at_gap_0.30_support_3"],
        })

    dump_csv(HERE / "ed5_learned_order_source_data.csv", model_rows)
    dump_csv(HERE / "ed5_temporal_resolution_source_data.csv", curve_rows)

    fig = plt.figure(figsize=(180 * MM, 76 * MM), facecolor="white")
    grid = fig.add_gridspec(1, 2, width_ratios=[0.82, 1.35],
                           left=0.075, right=0.985, bottom=0.22, top=0.80,
                           wspace=0.38)
    ax_a = fig.add_subplot(grid[0, 0])
    ax_b = fig.add_subplot(grid[0, 1])

    # Panel a: the fixed ensemble score and order-sensitive diagnostic.
    names = [row["model"] for row in model_rows]
    y = np.arange(len(names))[::-1]
    for yi, row in zip(y, model_rows):
        ax_a.plot(row["L2_ensemble"], yi + 0.12, marker="s", ms=4.2,
                  color=COLORS["ensemble"], mec="white", mew=0.35, ls="none", zorder=3)
        lo = row["temporal_L3_min"]
        hi = row["temporal_L3_max"]
        mean = row["temporal_L3_mean"]
        ax_a.hlines(yi - 0.12, lo, hi, color=COLORS["temporal"], lw=1.5, zorder=2)
        ax_a.plot(mean, yi - 0.12, marker="o", ms=4.0,
                  color=COLORS["temporal"], mec="white", mew=0.35, ls="none", zorder=3)
    ax_a.set_yticks(y)
    ax_a.set_yticklabels(names)
    ax_a.set_xlim(0, 0.75)
    ax_a.set_xticks([0, 0.25, 0.50, 0.75])
    ax_a.set_xlabel("informative-pass fraction")
    ax_a.set_title("Learned ensembles under synthetic order", loc="left",
                   y=1.15, pad=0)
    ax_a.grid(axis="x", color=COLORS["grid"], lw=0.5, zorder=0)
    ax_a.tick_params(axis="y", length=0)
    ax_a.scatter([], [], marker="s", s=16, color=COLORS["ensemble"], label="Layer 2, invariant")
    ax_a.plot([], [], marker="o", ms=4, color=COLORS["temporal"],
              label="temporal L3, mean and range")
    ax_a.legend(loc="lower left", bbox_to_anchor=(-0.02, 1.01), ncol=1,
                handletextpad=0.5, borderaxespad=0)
    ax_a.text(0, -0.20, "10 orders; 50 fixed frames per protein",
              transform=ax_a.transAxes, ha="left", va="top",
              fontsize=5.5, color=COLORS["muted"])
    panel_label(ax_a, "a")

    # Panel b: a reference-only resolution and support map.
    style = {
        "fixed_horizon": (COLORS["horizon"], "fixed 100-ns horizon"),
        "fixed_frames": (COLORS["frames"], "fixed 11-frame support"),
    }
    for arm in ("fixed_horizon", "fixed_frames"):
        rows = sorted((r for r in curve_rows if r["arm"] == arm),
                      key=lambda r: r["interval_ns"])
        x = np.asarray([r["interval_ns"] for r in rows], float)
        yv = np.asarray([r["oracle_minus_floor"] for r in rows], float)
        lo = np.asarray([r["gap_ci95_lo"] for r in rows], float)
        hi = np.asarray([r["gap_ci95_hi"] for r in rows], float)
        color, label = style[arm]
        ax_b.plot(x, yv, color=color, lw=1.25, label=label, zorder=2)
        for xi, yi, low, high, row in zip(x, yv, lo, hi, rows):
            marker_face = color if row["resolved_at_gap_0.30_support_3"] else "white"
            ax_b.errorbar(xi, yi, yerr=[[yi - low], [high - yi]], fmt="o",
                          ms=4.0, mfc=marker_face, mec=color, mew=0.8,
                          ecolor=color, elinewidth=0.8, capsize=1.5, zorder=3)
            label_text = f"{row['frames']}f"
            label_color = color
            if np.isclose(xi, 10):
                if arm == "fixed_horizon":
                    continue
                label_x, label_y, label_va = xi, high + 0.055, "bottom"
                label_text, label_color = "11f, both arms", COLORS["muted"]
            elif arm == "fixed_horizon" and yi >= 0.15:
                label_x, label_y, label_va = xi, low - 0.035, "top"
            elif arm == "fixed_horizon":
                label_x, label_y, label_va = xi * 0.94, high + 0.025, "bottom"
            else:
                label_x, label_y, label_va = xi * 1.06, high + 0.010, "bottom"
            ax_b.text(label_x, label_y, label_text,
                      ha="center", va=label_va, fontsize=5.0, color=label_color)
    ax_b.axhline(0.30, color=COLORS["threshold"], lw=0.8,
                 ls=(0, (4, 3)), zorder=1)
    ax_b.text(1.03, 0.315, "operational gap criterion", ha="left", va="bottom",
              fontsize=5.2, color=COLORS["threshold"])
    ax_b.set_xscale("log")
    ax_b.set_xlim(0.85, 58)
    ax_b.set_xticks([1, 2, 4, 5, 10, 20, 50])
    ax_b.get_xaxis().set_major_formatter(mpl.ticker.ScalarFormatter())
    ax_b.set_ylim(0, 1.05)
    ax_b.set_yticks([0, 0.25, 0.50, 0.75, 1.0])
    ax_b.set_xlabel("sampling interval (ns)")
    ax_b.set_ylabel("reference minus shuffled-floor gap")
    ax_b.set_title("Reference-only temporal-support audit", loc="left",
                   y=1.15, pad=0)
    ax_b.grid(axis="y", color=COLORS["grid"], lw=0.5, zorder=0)
    ax_b.legend(loc="lower left", bbox_to_anchor=(-0.01, 1.01), ncol=2,
                columnspacing=1.1, handlelength=1.7, borderaxespad=0)
    ax_b.text(0, -0.20, "Filled points meet gap 0.30 and median support 3; labels give frames",
              transform=ax_b.transAxes, ha="left", va="top",
              fontsize=5.5, color=COLORS["muted"])
    panel_label(ax_b, "b")

    for suffix, kwargs in {
        ".svg": {}, ".pdf": {}, ".eps": {},
        ".png": {"dpi": 600}, ".tiff": {"dpi": 600},
    }.items():
        fig.savefig(OUT.with_suffix(suffix), facecolor="white", **kwargs)

    fig.canvas.draw()
    qa = {
        "schema": "ed5-figure-qa-v1",
        "width_mm": 180.0,
        "height_mm": 76.0,
        "backend": "python-matplotlib",
        "editable_text": True,
        "panels": 2,
        "model_rows": len(model_rows),
        "curve_rows": len(curve_rows),
        "source_data": [
            "ed5_learned_order_source_data.csv",
            "ed5_temporal_resolution_source_data.csv",
        ],
        "claim_boundary": [
            "synthetic order does not create a physical clock",
            "the temporal-resolution curve is reference-only and post hoc",
            "the tested grid is not a universal resolution cutoff",
        ],
    }
    (OUT.with_name(OUT.name + "_QA.json")).write_text(
        json.dumps(qa, indent=2) + "\n", encoding="utf-8")
    plt.close(fig)


if __name__ == "__main__":
    render()
