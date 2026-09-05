#!/usr/bin/env python
"""Extended Data Fig. 7: stationary-matched transition-rate perturbation control.

Figure contract
---------------
Conclusion
    Systematic acceleration reduces temporal evidence even when every rate
    arm contains the exact same authentic coordinates and remains admissible.
Evidence logic
    a, the manipulation changes transitions; b, ensemble and Layer 4 stay
    fixed; c, temporal and post-gate evidence decline with acceleration.
Boundary
    The response is directional. The fitted 1x MSM is not a physical rate
    oracle, and this audit does not replace a leaderboard row.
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
AUDIT = ROOT / "audits" / "rate_distortion_control" / "atlas82_v2"
ANALYSIS = AUDIT / "rate_distortion_analysis.json"
RAW = AUDIT / "rate_distortion_source_data.csv"
OUT = HERE / "ed7_rate_distortion"
MM = 1 / 25.4
RATES = np.array([0.25, 0.5, 1.0, 2.0, 4.0])

COLORS = {
    "ink": "#24282D",
    "muted": "#68717A",
    "grid": "#D8DDE2",
    "ensemble": "#2E5FA3",
    "temporal": "#2E8B7A",
    "geometry": "#8B5FA8",
    "rate": "#D99A00",
}

mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans", "sans-serif"],
    "font.size": 6.4,
    "axes.labelsize": 6.8,
    "axes.titlesize": 7.0,
    "axes.titleweight": "normal",
    "axes.linewidth": 0.65,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "xtick.labelsize": 5.9,
    "ytick.labelsize": 5.9,
    "legend.frameon": False,
    "svg.fonttype": "none",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})


def load_inputs() -> tuple[dict, list[dict]]:
    analysis = json.loads(ANALYSIS.read_text(encoding="utf-8"))
    if analysis.get("schema_version") != "rate-distortion-analysis-v2":
        raise RuntimeError("unexpected analysis schema")
    with RAW.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    if len(rows) != 2050 or len({row["protein"] for row in rows}) != 82:
        raise RuntimeError("incomplete rate-distortion source data")
    return analysis, rows


def bootstrap_mean(values: np.ndarray, draws: int = 2000, seed: int = 0) -> tuple[float, float, float]:
    rng = np.random.default_rng(seed)
    n = len(values)
    boot = values[rng.integers(0, n, size=(draws, n))].mean(axis=1)
    return float(values.mean()), float(np.quantile(boot, 0.025)), float(np.quantile(boot, 0.975))


def state_change_summary(rows: list[dict]) -> list[dict]:
    grouped: dict[tuple[str, float], list[float]] = {}
    for row in rows:
        key = (row["protein"], float(row["rate_multiplier"]))
        grouped.setdefault(key, []).append(float(row["state_change_fraction"]))
    summary = []
    for rate in RATES:
        protein_values = np.array([
            np.mean(grouped[(protein, float(rate))])
            for protein in sorted({key[0] for key in grouped})
        ])
        point, lo, hi = bootstrap_mean(protein_values)
        summary.append({
            "rate_multiplier": rate,
            "state_change_fraction": point,
            "ci95_lo": lo,
            "ci95_hi": hi,
            "n_proteins": 82,
            "seeds_per_protein": 5,
            "bootstrap_draws": 2000,
        })
    return summary


def metric_summary(analysis: dict, key: str, label: str) -> list[dict]:
    result = analysis["results"][key]
    rows = []
    for rate in RATES:
        cell = result["rates"][str(float(rate))]
        rows.append({
            "metric": label,
            "rate_multiplier": rate,
            "estimate": cell["mean"],
            "ci95_lo": cell["ci95"][0],
            "ci95_hi": cell["ci95"][1],
            "n_proteins": result["n_proteins"],
            "seeds_per_protein": 5,
            "bootstrap_draws": 2000,
        })
    return rows


def dump_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        raise RuntimeError(f"empty source data: {path}")
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def panel_label(ax, label: str) -> None:
    ax.text(-0.02, 1.10, label, transform=ax.transAxes, fontsize=8.5,
            fontweight="bold", ha="left", va="bottom", color=COLORS["ink"])


def error_line(ax, rows: list[dict], *, color: str, marker: str, value_key: str,
               lo_key: str, hi_key: str, zorder: int = 3) -> None:
    x = np.array([float(row["rate_multiplier"]) for row in rows])
    y = np.array([float(row[value_key]) for row in rows])
    lo = np.array([float(row[lo_key]) for row in rows])
    hi = np.array([float(row[hi_key]) for row in rows])
    ax.plot(x, y, color=color, lw=1.35, marker=marker, ms=4.7,
            mfc=color, mec="white", mew=0.45, zorder=zorder)
    ax.fill_between(x, lo, hi, color=color, alpha=0.13, lw=0, zorder=zorder - 1)


def render() -> None:
    analysis, raw_rows = load_inputs()
    if analysis["stationary_residual_max"] > 1e-10:
        raise RuntimeError("stationary-distribution integrity check failed")

    panel_a = state_change_summary(raw_rows)
    panel_b = (
        metric_summary(analysis, "L2_pass_fraction", "Layer 2 ensemble")
        + metric_summary(analysis, "L4_valid", "Layer 4 valid")
    )
    panel_c = (
        metric_summary(analysis, "L3_temporal_pass_fraction", "Temporal Layer 3")
        + metric_summary(analysis, "postgate_kinetic_pass", "Post-gate pass")
    )
    dump_csv(HERE / "ed7_rate_distortion_a_source_data.csv", panel_a)
    dump_csv(HERE / "ed7_rate_distortion_b_source_data.csv", panel_b)
    dump_csv(HERE / "ed7_rate_distortion_c_source_data.csv", panel_c)

    fig = plt.figure(figsize=(180 * MM, 64 * MM), facecolor="white")
    gs = fig.add_gridspec(1, 3, left=0.065, right=0.978, bottom=0.22, top=0.84, wspace=0.34)
    ax_a, ax_b, ax_c = [fig.add_subplot(gs[0, i]) for i in range(3)]

    tick_labels = ["0.25x", "0.5x", "1x", "2x", "4x"]
    for ax in (ax_a, ax_b, ax_c):
        ax.set_xscale("log", base=2)
        ax.set_xlim(0.21, 5.5)
        ax.set_xticks(RATES)
        ax.set_xticklabels(tick_labels)
        ax.axvline(1.0, color=COLORS["muted"], lw=0.7, ls=(0, (3, 2)), zorder=0)
        ax.grid(axis="y", color=COLORS["grid"], lw=0.5, zorder=0)
        ax.set_xlabel("nominal dynamical-speed factor")

    error_line(ax_a, panel_a, color=COLORS["rate"], marker="o",
               value_key="state_change_fraction", lo_key="ci95_lo", hi_key="ci95_hi")
    ax_a.set_ylim(0.18, 0.69)
    ax_a.set_ylabel("fraction of adjacent\nframes changing state")
    ax_a.set_title("The intervention changes transitions", loc="left", pad=8)
    ax_a.text(4.15, panel_a[-1]["state_change_fraction"] + 0.016, "0.61",
              color=COLORS["rate"], fontsize=5.7, fontweight="bold", ha="left")
    panel_label(ax_a, "a")

    for label, color, marker in (
        ("Layer 2 ensemble", COLORS["ensemble"], "s"),
        ("Layer 4 valid", COLORS["geometry"], "D"),
    ):
        subset = [row for row in panel_b if row["metric"] == label]
        error_line(ax_b, subset, color=color, marker=marker,
                   value_key="estimate", lo_key="ci95_lo", hi_key="ci95_hi")
    ax_b.set_ylim(0.955, 1.009)
    ax_b.set_yticks([0.96, 0.98, 1.00])
    ax_b.set_ylabel("fraction passing")
    ax_b.set_title("Ensemble and geometry stay fixed", loc="left", pad=8)
    ax_b.text(0.28, 0.9888, "Layer 2  0.990", color=COLORS["ensemble"],
              fontsize=5.5, fontweight="bold", ha="left", va="top")
    ax_b.text(0.28, 1.0022, "Layer 4  0.998-1.000", color=COLORS["geometry"],
              fontsize=5.5, fontweight="bold", ha="left", va="bottom")
    panel_label(ax_b, "b")

    for label, color, marker in (
        ("Temporal Layer 3", COLORS["temporal"], "o"),
        ("Post-gate pass", COLORS["ink"], "s"),
    ):
        subset = [row for row in panel_c if row["metric"] == label]
        error_line(ax_c, subset, color=color, marker=marker,
                   value_key="estimate", lo_key="ci95_lo", hi_key="ci95_hi")
    ax_c.set_ylim(0.35, 0.91)
    ax_c.set_ylabel("fraction passing")
    ax_c.set_title("Faster arms reduce temporal evidence", loc="left", pad=8)
    ax_c.text(0.28, 0.655, "Temporal L3", color=COLORS["temporal"],
              fontsize=5.5, fontweight="bold", ha="left", va="bottom")
    ax_c.text(0.28, 0.815, "Post-gate", color=COLORS["ink"],
              fontsize=5.5, fontweight="bold", ha="left", va="bottom")
    panel_label(ax_c, "c")

    fig.canvas.draw()
    qa_path = ROOT / "figures" / "final_v5"
    sys.path.insert(0, str(qa_path))
    from qa_layout import audit, boxbounds, boxfit, collisions, nmi_compliance  # type: ignore

    problems = []
    problems.extend(audit(fig, OUT.name, thresh=0.10, pad=1.0))
    problems.extend(collisions(fig, OUT.name, min_px2=4.0))
    problems.extend(boxbounds(fig, OUT.name))
    problems.extend(boxfit(fig, OUT.name))
    problems.extend(nmi_compliance(fig, OUT.name))

    for suffix, kwargs in {
        ".svg": {}, ".pdf": {}, ".eps": {},
        ".png": {"dpi": 600}, ".tiff": {"dpi": 600, "pil_kwargs": {"compression": "tiff_lzw"}},
    }.items():
        fig.savefig(OUT.with_suffix(suffix), facecolor="white", **kwargs)

    qa = {
        "schema": "rate-distortion-ed7-figure-qa-v1",
        "status": "CLEAN" if not problems else "FAIL",
        "width_mm": 180.0,
        "height_mm": 64.0,
        "backend": "python-matplotlib",
        "editable_text": True,
        "panels": 3,
        "n_proteins": 82,
        "seeds_per_protein": 5,
        "bootstrap_draws": 2000,
        "source_data": [
            "ed7_rate_distortion_a_source_data.csv",
            "ed7_rate_distortion_b_source_data.csv",
            "ed7_rate_distortion_c_source_data.csv",
        ],
        "text_qa_problems": problems,
        "claim_boundary": "directional rate-error control; the fitted 1x MSM is not a physical rate oracle",
    }
    OUT.with_name(OUT.name + "_QA.json").write_text(json.dumps(qa, indent=2) + "\n", encoding="utf-8")
    plt.close(fig)
    if problems:
        raise RuntimeError(f"figure QA failed with {len(problems)} problem(s)")


if __name__ == "__main__":
    render()
