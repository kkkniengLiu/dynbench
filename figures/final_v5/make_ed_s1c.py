#!/usr/bin/env python
"""Extended Data: the S1c diagnostic audit.

Core conclusion the figure must defend:
    The S1c gain comes almost entirely from releasing the Layer-4 geometric gate, not
    from improved temporal fidelity -- so dynbench separates absent temporal ability
    from present-but-gated temporal ability.

Evidence chain, one unique piece per panel:
    a  a gain exists and is larger for MDGen           (paired attainment + CI)
    b  the gain is not an artefact of the operation    (three-arm operation cost)
    c  the gain is gate release, not temporal repair   (rescue decomposition)  <- hero

Panel c carries the claim, so it is the widest. Panel b exists because the correction is
NOT free: it costs the oracle arm 0.041, which is exactly why all three arms must be
corrected before any ratio is taken.

Style, palette, save()/dump()/QA are imported from make_v4_figures so this plate matches
the main figures. Run: python figures/final_v5/make_ed_s1c.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from make_v4_figures import (  # noqa: E402  reuse the exact v4/v5 style + helpers
    C, save, dump, plabel, ROOT, W2, MM,
)
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

RESULTS = ROOT / "audits" / "support_matched_s1c_results.json"
MODELS = [("confrover", "ConfRover"), ("mdgen", "MDGen")]
# Layer chips reused from Fig. 1 so the decomposition maps onto the four-layer protocol
CAT = [("L4-only", "Layer 4 only", C["l4e"]),
       ("L3-only", "Layer 3 only", C["l3e"]),
       ("both", "both layers", C["biokinema"]),
       ("lost", "lost", C["floor"])]


def load():
    return json.loads(RESULTS.read_text(encoding="utf-8"))


# ── a: paired attainment, RAW -> S1c ───────────────────────────────────────
def panel_a(ax, d, rows):  # noqa: C901
    x = np.array([0.0, 1.0])
    for i, (key, label) in enumerate(MODELS):
        m = d["models"][key]
        col = C[key if key in C else "mdgen"]
        vals = [m["raw"]["attainment"], m["s1c"]["attainment"]]
        cis = [m["raw"]["attainment_ci95"], m["s1c"]["attainment_ci95"]]
        off = (i - 0.5) * 0.16
        ax.plot(x + off, vals, "-", color=col, lw=1.3, zorder=3)
        for xi, v, ci in zip(x + off, vals, cis):
            ax.errorbar(xi, v, yerr=[[v - ci[0]], [ci[1] - v]], fmt="o", ms=4.2,
                        color=col, ecolor=col, elinewidth=1.0, capsize=2.2, zorder=4)
        dlt = m["delta_attainment"]
        dci = m["delta_attainment_ci95"]
        # Keep the model name and its paired-change statistic as separate text
        # rows. A two-line annotation was legible in the source PNG but its
        # line boxes touched after reduction in the manuscript PDF.
        label_y = vals[1] + (0.125 if key == "confrover" else 0.030)
        stat_y = vals[1] + (0.055 if key == "confrover" else -0.040)
        text_x = 1 + off + 0.10
        ax.text(text_x, label_y, label, fontsize=6.2, color=col,
                va="center", ha="left")
        ax.text(text_x, stat_y,
                f"+{dlt:.3f} [{dci[0]:.3f}, {dci[1]:.3f}]",
                fontsize=6.2, color=col, va="center", ha="left")
        for stage, v, ci in zip(("uncorrected", "S1c"), vals, cis):
            rows.append({"panel": "a", "model": key, "quantity": f"attainment_{stage}",
                         "value": round(v, 4),
                         "ci_lo": round(ci[0], 4), "ci_hi": round(ci[1], 4),
                         "n_proteins": m["n_proteins"], "n_floor_seeds": m["n_floor_seeds"],
                         "bootstrap_draws": m["bootstrap_draws"]})
        rows.append({"panel": "a", "model": key, "quantity": "delta_attainment",
                     "value": round(dlt, 4),
                     "ci_lo": round(dci[0], 4), "ci_hi": round(dci[1], 4),
                     "n_proteins": m["n_proteins"], "n_floor_seeds": m["n_floor_seeds"],
                     "bootstrap_draws": m["bootstrap_draws"]})
    # The interaction tests the BETWEEN-MODEL difference of these paired deltas, so it
    # belongs here and not under the panel-c bars, where it would read as if it came from
    # the category counts.
    inter = d["interaction_common_subset"]
    ax.text(-0.32, 0.038,
            f"interaction  +{inter['interaction_mdgen_minus_confrover']:.3f} "
            f"[{inter['interaction_ci95'][0]:.3f}, {inter['interaction_ci95'][1]:.3f}]"
            f"  (n = {inter['n_common_proteins']} shared)",
            fontsize=6.0, color=C["muted"], va="center")
    rows.append({"panel": "a", "model": "MDGen_minus_ConfRover",
                 "quantity": "interaction_delta_attainment",
                 "value": round(inter["interaction_mdgen_minus_confrover"], 4),
                 "ci_lo": round(inter["interaction_ci95"][0], 4),
                 "ci_hi": round(inter["interaction_ci95"][1], 4),
                 "n_proteins": inter["n_common_proteins"], "n_floor_seeds": 20,
                 "bootstrap_draws": inter["bootstrap_draws"]})
    ax.set_xticks([0, 1]); ax.set_xticklabels(["uncorrected", "S1c"])
    ax.set_xlim(-0.35, 1.95); ax.set_ylim(0, 0.68)
    ax.set_ylabel("attainment\n(fraction of anchor gap closed)")
    ax.tick_params(axis="x", length=0)


# ── b: three-arm operation cost ────────────────────────────────────────────
def panel_b(ax, d, rows):
    arms = [("delta_model_pass", "model"), ("delta_oracle_pass", "N1 oracle"),
            ("delta_floor_pass", "N2 floor")]
    ypos = []
    for j, (fld, arm_label) in enumerate(arms):
        for i, (key, label) in enumerate(MODELS):
            oc = d["models"][key]["operation_cost"]
            v, ci = oc[fld], oc[f"{fld}_ci95"]
            y = -(j * 2.4 + i * 0.85)
            ypos.append((y, arm_label if i == 0 else None))
            col = C[key if key in C else "mdgen"]
            ax.errorbar(v, y, xerr=[[v - ci[0]], [ci[1] - v]], fmt="o", ms=3.8,
                        color=col, ecolor=col, elinewidth=1.0, capsize=2.0, zorder=3)
            rows.append({"panel": "b", "model": key, "arm": arm_label,
                         "delta_pass": round(v, 4),
                         "ci_lo": round(ci[0], 4), "ci_hi": round(ci[1], 4)})
    ax.axvline(0, color=C["guide"], lw=0.8, zorder=1)
    lab_y, labs = zip(*[(y, l) for y, l in ypos if l])
    ax.set_yticks([y - 0.42 for y in lab_y]); ax.set_yticklabels(labs)
    ax.set_ylim(min(y for y, _ in ypos) - 0.9, 0.9)
    ax.set_xlabel("change in post-gate pass rate")
    ax.tick_params(axis="y", length=0)
    # The reading -- that the correction also moves the reference arm, which is why all
    # three arms are corrected before any ratio is formed -- belongs in the caption. This
    # panel carries data only, so no in-panel sentence can be mistaken for a row label.


# ── c (hero): rescue decomposition ─────────────────────────────────────────
def panel_c(ax, d, rows):
    h = 0.52
    for i, (key, label) in enumerate(MODELS):
        tax = d["rescue_taxonomy"][key]
        cats = tax["categories"]
        y = -i * 1.15
        left = 0.0
        for cid, cname, col in CAT:
            n = cats.get(cid, 0)
            if n == 0:
                continue
            ax.barh(y, n, height=h, left=left, color=col, edgecolor="white", lw=0.6,
                    zorder=3)
            if n >= 2:
                ax.text(left + n / 2, y, str(n), ha="center", va="center",
                        fontsize=6.4, color="white", fontweight="bold", zorder=4)
            left += n
        n_l4 = cats.get("L4-only", 0)
        gained = n_l4 + cats.get("L3-only", 0) + cats.get("both", 0) + cats.get("rescued-other", 0)
        note = f"{n_l4}/{gained} Layer-4 only"
        if cats.get("lost", 0):
            note += f", {cats['lost']} lost"
        ax.text(left + 0.6, y, f"{label}  (n = {tax['n_proteins']})",
                va="center", fontsize=6.6, color=C["ink"])
        # the 1-wide blocks vanish when the plate is scaled down, so name them in words
        # directly beneath their bar rather than in a right-hand margin that overflows
        ax.text(0.0, y - 0.42, note, va="center", fontsize=6.0, color=C["muted"])
        for cid, cname, _ in CAT:
            rows.append({"panel": "c", "model": key, "category": cid,
                         "n_proteins": cats.get(cid, 0),
                         "total_scored": tax["n_proteins"],
                         "net_change": round(tax["net_change"], 4)})
        for cid in ("unrescued", "already-passing"):
            rows.append({"panel": "c", "model": key, "category": cid,
                         "n_proteins": cats.get(cid, 0),
                         "total_scored": tax["n_proteins"],
                         "net_change": round(tax["net_change"], 4)})
    ax.set_xlim(0, 30); ax.set_ylim(-1.85, 0.72)
    ax.set_xticks([0, 10, 20, 30])
    ax.set_yticks([]); ax.set_xlabel("proteins whose post-gate verdict changed")
    ax.spines["left"].set_visible(False)
    handles = [Line2D([], [], marker="s", ls="none", ms=5, color=col, label=cname)
               for _, cname, col in CAT]
    ax.legend(handles=handles, loc="upper right", bbox_to_anchor=(1.03, 1.06),
              ncol=2, fontsize=6.0, handletextpad=0.4, columnspacing=0.9)


def main():
    d = load()
    rows_a, rows_b, rows_c = [], [], []
    fig = plt.figure(figsize=(W2 * MM, 62 * MM))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.0, 1.05, 1.45],
                          left=0.085, right=0.985, bottom=0.155, top=0.80,
                          wspace=0.62)
    ax_a, ax_b, ax_c = (fig.add_subplot(gs[0, i]) for i in range(3))

    panel_a(ax_a, d, rows_a)
    panel_b(ax_b, d, rows_b)
    panel_c(ax_c, d, rows_c)

    plabel(fig, ax_a, "a", "Calibration raises attainment")
    plabel(fig, ax_b, "b", "Calibration also shifts the reference arm")
    plabel(fig, ax_c, "c", "Most rescues are Layer-4 gate release")

    save(fig, "ed_s1c_diagnostic", ed=True)
    for suffix, rr in (("a", rows_a), ("b", rows_b), ("c", rows_c)):
        dump(f"ed_s1c_diagnostic_{suffix}", rr)


if __name__ == "__main__":
    main()
