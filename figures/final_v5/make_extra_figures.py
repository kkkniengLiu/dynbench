#!/usr/bin/env python
"""dynbench extra display figures (v4 style, reused pipeline).

Adds three showcase figures, all from the current candidate frozen board:
  E1  verdict census  — per-model composition of the five classified verdicts. The
      contribution ("a score becomes a verdict") made visible and regenerated whenever
      the formal roster changes.
  E2  per-protein spread — the distribution of per-protein Layer-3 pass behind each
      headline realdyn, with the 0.5 gate and Layer-4 validity shown.
  E3  ensemble-vs-dynamics schematic — same shapes, time-ordered vs shuffled: one
      ensemble, two dynamics. Pure schematic, no data.

Style, palette, fonts, save()/dump()/QA are imported from make_v4_figures.
Run: python figures/final_v4/make_extra_figures.py
"""
from __future__ import annotations
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from make_v4_figures import (  # noqa: E402  reuse the exact v4 style + helpers
    C, ROLE, save, dump, per_protein, plabel, OUT, ROOT, W1, W2, MM, TEMPORAL,
)
sys.path.insert(0, str(ROOT))
from dynbench.metrics import METRIC_CLASS  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Circle  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

# ── verdict palette: blue=pass, orange=fail (colourblind-safe), amber=partial,
#    purple=rare data-limited, grey=non-discriminating saturated ─────────────
VERDICTS = ["MODEL-OK", "MODEL-LIMITED", "MODEL-FAILS", "DATA-LIMITED", "SATURATED"]
# macaron / low-saturation pastel verdict palette, colourblind-safe: blue pass,
# orange fail (the deuteranope-safe axis), amber partial -- replaces the earlier
# green/coral pairing a red-green viewer could not separate
VC = {
    "MODEL-OK":      "#6FA8CE",   # soft blue (pass)
    "MODEL-LIMITED": "#F0CB8E",   # soft amber (partial)
    "MODEL-FAILS":   "#E0895A",   # soft orange (fail)
    "DATA-LIMITED":  "#B9A5D6",   # soft lavender
    "SATURATED":     "#D5D9DD",   # soft grey
}
VINK = "#3A3F44"                  # dark label on pastel bars (white would vanish)
VLABEL = {"MODEL-OK": "model-ok", "MODEL-LIMITED": "model-limited",
          "MODEL-FAILS": "model-fails", "DATA-LIMITED": "data-limited",
          "SATURATED": "saturated"}
GROUPS = [
    ("anchors",       ["classical_md", "tica_ou", "msm_generative", "iid_equilibrium"]),
    ("ordered deep",  ["confrover", "biokinema", "mdgen", "marsfm",
                       "protdyn_dynamics"]),
    ("ensemble deep", ["alphaflow", "p2dflow", "bioemu", "str2str"]),
]


LAYER_METRICS = {
    "L1 frame": {k for k, v in METRIC_CLASS.items() if v == "L1"},
    # The public schema retains the historical class-B tag for anm_disp_w1,
    # but the metric is order-invariant and belongs on the ensemble axis in
    # the manuscript. Keep every non-L1, non-temporal metric in Layer 2.
    "L2 ensemble": {
        k for k, v in METRIC_CLASS.items()
        if v != "L1" and k not in TEMPORAL
    },
    "L3 temporal": set(TEMPORAL),
}


def model_verdicts(m, metrics=None):
    c = Counter()
    for p in per_protein(m):
        for metric, mv in p["metrics"].items():
            if metrics is not None and metric not in metrics:
                continue
            v = mv.get("verdict")
            if v in VC:
                c[v] += 1
    return c


# ═══ E1 — verdict census ═════════════════════════════════════════════════════
def fig_verdict_census():
    """Layer-resolved census over every classified cell in each displayed layer."""
    order = [m for _, models in GROUPS for m in models]
    boundaries = []
    offset = 0
    for group, models in GROUPS:
        boundaries.append((group, offset, offset + len(models)))
        offset += len(models)

    n = len(order)
    ypos = np.arange(n)[::-1]
    fig = plt.figure(figsize=(180 * MM, 112 * MM))
    axes = [fig.add_axes(box) for box in (
        [0.205, 0.145, 0.225, 0.690],
        [0.485, 0.145, 0.225, 0.690],
        [0.765, 0.145, 0.225, 0.690],
    )]

    rows = []
    verdict_order = ("MODEL-OK", "MODEL-LIMITED", "MODEL-FAILS",
                     "DATA-LIMITED", "SATURATED")
    for ax, (layer, metrics) in zip(axes, LAYER_METRICS.items()):
        for i, model in enumerate(order):
            counts = model_verdicts(model, metrics)
            total = sum(counts.values())
            if total == 0:
                ax.text(50, ypos[i], "NA", ha="center", va="center",
                        fontsize=5.8, color=C["muted"], fontstyle="italic")
                rows.append({"model": ROLE[model][0], "layer": layer,
                             "verdict": "NA_BY_TASK", "n_cells": 0,
                             "pct_of_classified": "", "classified_cells": 0})
                continue

            left = 0.0
            for verdict in verdict_order:
                count = counts.get(verdict, 0)
                frac = 100.0 * count / total
                if frac > 0:
                    ax.barh(ypos[i], frac, left=left, height=0.67,
                            color=VC[verdict], edgecolor="white", linewidth=0.35,
                            zorder=2)
                    if frac >= 18:
                        ax.text(left + frac / 2, ypos[i], f"{frac:.0f}",
                                ha="center", va="center", fontsize=5.4,
                                color=VINK, fontweight="bold", zorder=3)
                rows.append({"model": ROLE[model][0], "layer": layer,
                             "verdict": VLABEL[verdict], "n_cells": count,
                             "pct_of_classified": round(frac, 1),
                             "classified_cells": total})
                left += frac

        ax.set_xlim(0, 100)
        ax.set_ylim(-0.6, n - 0.4)
        ax.set_xticks([0, 50, 100])
        ax.set_xlabel("classified cells (%)", fontsize=6.2)
        ax.tick_params(axis="y", length=0)
        ax.spines["left"].set_visible(False)
        ax.set_title(layer, fontsize=7.0, fontweight="bold", pad=8)

    axes[0].set_yticks(ypos)
    axes[0].set_yticklabels([ROLE[m][0] for m in order], fontsize=6.1)
    for ax in axes[1:]:
        ax.set_yticks(ypos)
        ax.set_yticklabels([])

    # Thin group separators preserve the benchmark taxonomy without ranking models
    # independently inside each panel.
    for _, lo, hi in boundaries[:-1]:
        y = (ypos[hi - 1] + ypos[hi]) / 2
        for ax in axes:
            ax.axhline(y, color=C["guide"], lw=0.55, zorder=1)
    for group, lo, hi in boundaries:
        yc = (ypos[lo] + ypos[hi - 1]) / 2
        fig.text(0.030, axes[0].transData.transform((0, yc))[1] / fig.bbox.height,
                 group, rotation=90, va="center", ha="center",
                 fontsize=6.0, color=C["muted"])

    handles = [plt.Rectangle((0, 0), 1, 1, color=VC[v]) for v in verdict_order]
    fig.legend(handles, [VLABEL[v] for v in verdict_order], ncol=5,
               loc="upper center", bbox_to_anchor=(0.59, 0.955), fontsize=6.0,
               handlelength=1.0, handleheight=1.0, columnspacing=1.0,
               borderpad=0.2, frameon=False)

    save(fig, "extra1_verdict_census")
    dump("extra1_verdict_census", rows)


# ═══ E2 — per-protein temporal spread and Layer-4 gate ═══════════════════════
def per_protein_L3(m):
    out = []
    for p in per_protein(m):
        inf = [mv["verdict"] for mk, mv in p["metrics"].items()
               if mk in TEMPORAL and mv.get("verdict") not in ("SATURATED", "NA", None)]
        if not inf:
            continue
        frac = sum(v == "MODEL-OK" for v in inf) / len(inf)
        valid = p["l4_validity"].get("status") == "VALID"
        out.append((frac, valid, p["name"]))
    return out


def fig_per_protein_spread():
    models = ["classical_md", "tica_ou", "msm_generative",
              "confrover", "biokinema", "mdgen", "marsfm", "protdyn_dynamics",
              "iid_equilibrium"]
    fig = plt.figure(figsize=(180 * MM, 66 * MM))
    ax = fig.add_axes([0.09, 0.20, 0.88, 0.70])
    rng = np.random.default_rng(0)
    rows = []
    unresolved = {
        "biokinema": "range-limited",
        "protdyn_dynamics": "range-limited",
        "marsfm": "support-limited",
    }
    for xi, m in enumerate(models):
        data = per_protein_L3(m)
        rd = None
        try:
            rd = __import__("make_v4_figures").ci(m, "realdyn")[0]
        except Exception:
            pass
        col = ROLE[m][1]
        for frac, valid, name in data:
            jx = xi + rng.uniform(-0.26, 0.26)
            jy = frac + rng.uniform(-0.012, 0.012)
            if valid:
                ax.plot(jx, jy, "o", ms=2.7, mfc=col, mec="white", mew=0.25,
                        alpha=0.85, zorder=3)
            else:
                # outline in the model's own colour, not grey: MDGen and MarS-FM are
                # almost entirely gated out, and a grey column read as background
                ax.plot(jx, jy, "o", ms=2.7, mfc="none", mec=col,
                        mew=0.6, alpha=0.55, zorder=2)
            rows.append({"model": ROLE[m][0], "protein": name,
                         "contract_status": unresolved.get(m, "resolved"),
                         "L3_pass_fraction": round(frac, 3),
                         "L4_valid": int(valid)})
        # Coarse-contract rows retain their raw post-gate value for provenance but must
        # not look like reportable realdyn estimates in the figure.
        if rd is not None:
            label = (f"NR\n(raw {rd:.2f})" if m in unresolved
                     else f"kinetic pass\n{rd:.2f}")
            ax.text(xi, -0.135, label, ha="center", va="top",
                    fontsize=5.9, color=C["muted"] if m in unresolved else col,
                    fontweight="bold")
    ax.axhline(0.5, color=C["ink"], lw=0.7, ls=(0, (4, 3)), zorder=1)
    ax.text(len(models) - 0.5, 0.52, "majority cut (0.5)", ha="right", va="bottom",
            fontsize=5.8, color=C["muted"])
    ax.set_xticks(range(len(models)))
    ax.set_xticklabels([ROLE[m][0] for m in models], fontsize=6.2)
    ax.set_ylim(-0.03, 1.03)
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_ylabel("per-protein Layer-3 pass fraction", fontsize=7.0)
    ax.set_xlim(-0.6, len(models) - 0.4)
    ax.tick_params(axis="x", length=0)
    # markers carry the model's colour now, so the legend must encode fill only
    leg = [Line2D([0], [0], marker="o", ls="none", mfc=C["ink"], mec="white",
              ms=3.2, label="Layer-4 valid (passes the geometric gate)"),
           Line2D([0], [0], marker="o", ls="none", mfc="none", mec=C["ink"],
                  mew=0.6, ms=3.2, label="Layer-4 invalid (gated out)")]
    ax.legend(handles=leg, loc="lower left", bbox_to_anchor=(-0.01, 1.0),
              ncol=2, fontsize=6.0, handletextpad=0.3, columnspacing=1.2)
    save(fig, "extra2_per_protein_spread")
    dump("extra2_per_protein_spread", rows)


# ═══ E3 — ensemble-vs-dynamics schematic (no data) ═══════════════════════════
def fig_concept_schematic():
    """Two orderings of the SAME six frames collapse to one identical shape-count
    histogram -- what an ensemble metric sees. The earlier version drew the ensemble
    as a box of floating glyphs, which did not read as 'the same distribution' and let
    a subtitle sit on the box border. The histogram makes 'same ensemble' concrete: an
    ensemble metric compares distributions, so identical bars = identical score."""
    fig = plt.figure(figsize=(150 * MM, 62 * MM))
    ax = fig.add_axes([0.0, 0.0, 1.0, 1.0]); ax.axis("off")
    ax.set_xlim(0, 100); ax.set_ylim(0, 100)
    shapes = ["o", "s", "^", "D", "p"]
    cols = ["#2E5FA3", "#1B7F70", "#C2384A", "#7A4A9E", "#E0A33C"]
    order_top = [0, 1, 2, 1, 3, 4]          # a time-ordered visiting sequence
    order_bot = [3, 0, 4, 1, 2, 1]          # same multiset, shuffled
    assert sorted(order_top) == sorted(order_bot), "rows must be permutations"

    def glyph(x, y, i, s=8, ax_=None):
        (ax_ or ax).plot(x, y, shapes[i], ms=s, mfc=cols[i], mec="white",
                         mew=0.6, zorder=3, clip_on=False)

    xs = np.linspace(11, 52, 6)
    # ── top: ordered trajectory ──
    yt = 74
    ax.text(5, yt + 13, "Time-ordered trajectory", fontsize=7.0, fontweight="bold",
            color=C["ink"], va="center")
    ax.text(5, yt + 6.5, "real dynamics; order and timing preserved", fontsize=6.0,
            color=C["muted"], va="center")
    for j, x in enumerate(xs):
        glyph(x, yt, order_top[j])
        if j < len(xs) - 1:
            ax.add_patch(FancyArrowPatch((x + 3.4, yt), (xs[j + 1] - 3.4, yt),
                         arrowstyle="-|>", mutation_scale=7, lw=0.9,
                         color=C["muted"], zorder=2))
    ax.annotate("", xy=(54, yt - 8), xytext=(11, yt - 8),
                arrowprops=dict(arrowstyle="-|>", lw=0.8, color=C["muted"]))
    ax.text(32, yt - 12.5, "time", fontsize=6.0, color=C["muted"], ha="center")

    # ── bottom: shuffled ──
    yb = 30
    ax.text(5, yb + 13, "Shuffled frames", fontsize=7.0, fontweight="bold",
            color=C["ink"], va="center")
    ax.text(5, yb + 6.5, "i.i.d. resample; time order destroyed", fontsize=6.0,
            color=C["muted"], va="center")
    for j, x in enumerate(xs):
        glyph(x, yb, order_bot[j])
    ax.text(32, yb - 9, "no time axis", fontsize=6.0, color=C["muted"], ha="center")

    # ── right: the ensemble both rows collapse to = one identical shape-count chart ──
    from collections import Counter
    counts = Counter(order_top)
    bx0, bw, bgap = 70, 4.6, 1.8          # bars in data coords
    base, unit = 34, 13.0                  # y base, height per count
    ax.text(84, 90, "Ensemble", fontsize=7.0, fontweight="bold", color=C["ink"], ha="center")
    ax.text(84, 84.5, "shape counts, identical for both rows", fontsize=6.0,
            color=C["muted"], ha="center")
    for k in range(5):
        x = bx0 + k * (bw + bgap)
        h = counts.get(k, 0) * unit
        ax.add_patch(plt.Rectangle((x, base), bw, h, facecolor=cols[k],
                     edgecolor="white", linewidth=0.5, zorder=2, clip_on=False))
        glyph(x + bw / 2, base - 4.5, k, s=7)               # shape label under each bar
        ax.text(x + bw / 2, base + h + 2.6, str(counts.get(k, 0)), ha="center",
                fontsize=6.0, color=C["ink"], fontweight="bold")
    ax.plot([bx0 - 2, bx0 + 5 * (bw + bgap) - bgap + 2], [base, base],
            lw=0.8, color=C["ink"], zorder=1)              # baseline

    # both rows collapse to the SAME chart
    for yr in (yt, yb):
        ax.add_patch(FancyArrowPatch((56, yr), (bx0 - 4, base + 12),
                     arrowstyle="-|>", mutation_scale=8, lw=1.0,
                     color="#3C8D5B", zorder=2))

    ax.text(50, 7, "Shuffling leaves this histogram unchanged, so an ensemble metric returns "
            "the identical score on both rows.\nOnly the top row carries dynamics.",
            fontsize=6.3, ha="center", va="center", color=C["ink"], linespacing=1.6)
    save(fig, "extra3_ensemble_vs_dynamics")


# ═══ E4 — structural failure: the MarS-FM rollout blows up ═══════════════════
def fig_structural_failure():
    """MarS-FM on 6kty_A. The board's highest pre-gate kinetic score is produced by a
    rollout that expands to 8x the reference radius and shreds the chain. Frames are
    drawn at ONE common scale against the reference-size circle, so the expansion is
    read directly rather than inferred; the endpoint is the pre-specified final frame."""
    import csv as _csv
    d = np.load(OUT / "data" / "fig4_structural_6kty_A_with_marsfm.npz", allow_pickle=True)
    ca = d["marsfm_ca"]                        # (100, 196, 3)
    ref = d["marsfm_reference_ca"]             # (101, 196, 3)

    def rg(x):
        return float(np.sqrt(((x - x.mean(0)) ** 2).sum(-1).mean()))

    ref_rg = float(np.median([rg(f) for f in ref]))

    rows = list(_csv.DictReader(
        open(OUT / "data" / "fig4_structural_6kty_A_frame_metrics.csv", encoding="utf-8")))
    mf = [r for r in rows if r["model"] == "marsfm"]
    fr = np.array([int(r["frame"]) for r in mf])
    rg_ratio = np.array([float(r["rg_angstrom"]) for r in mf]) / ref_rg
    band = np.array([float(r["ca_bond_fraction_3p5_to_4p3"]) for r in mf])

    fig = plt.figure(figsize=(W2 * MM, 92 * MM))
    picks = [0, 33, 66, 99]
    LIM = 195.0
    cmap = plt.matplotlib.colors.LinearSegmentedColormap.from_list(
        "deg", [C["oracle"], "#B06A4A", C["floor"]])

    for k, fi in enumerate(picks):
        x0 = 0.055 + k * 0.235
        ax = fig.add_axes([x0, 0.585, 0.205, 0.325])
        xy = ca[fi] - ca[fi].mean(0)
        col = cmap(k / (len(picks) - 1))
        ax.add_patch(plt.Circle((0, 0), ref_rg, fill=False, ls=(0, (3, 2)),
                                lw=0.8, ec=C["muted"], zorder=4))
        ax.plot(xy[:, 0], xy[:, 1], "-", lw=0.5, color=col, alpha=0.9, zorder=3)
        ax.set_xlim(-LIM, LIM); ax.set_ylim(-LIM, LIM)
        ax.set_aspect("equal"); ax.axis("off")
        r = rg(ca[fi])
        # labels live OUTSIDE the trace box, so they can never sit on the chain
        fig.text(x0 + 0.1025, 0.925, f"frame {fi}", ha="center", va="bottom",
                 fontsize=6.6, color=C["ink"], fontweight="bold")
        fig.text(x0 + 0.1025, 0.552, f"Rg {r:.0f} Å    {r / ref_rg:.1f}× ref",
                 ha="center", va="bottom", fontsize=6.2, color=col,
                 fontweight="bold")
        if k == 0:   # magnified inset: the rollout does start as a folded protein
            axi = fig.add_axes([x0 + 0.128, 0.585, 0.077, 0.115])
            axi.plot(xy[:, 0], xy[:, 1], "-", lw=0.45, color=col)
            axi.set_aspect("equal")
            m = ref_rg * 1.9
            axi.set_xlim(-m, m); axi.set_ylim(-m, m)
            axi.set_xticks([]); axi.set_yticks([])
            for sp in axi.spines.values():
                sp.set_linewidth(0.5); sp.set_edgecolor(C["guide"])
                sp.set_visible(True)
            axi.text(0.5, 1.02, "magnified", transform=axi.transAxes, ha="center",
                     va="bottom", fontsize=5.4, color=C["muted"])
        if k == 0:   # scale bar, in data units, inside the first box
            ax.plot([-LIM * 0.92, -LIM * 0.92 + 50], [-LIM * 0.88] * 2, "-",
                    lw=1.3, color=C["ink"], zorder=5)
            ax.text(-LIM * 0.92 + 25, -LIM * 0.80, "50 Å", ha="center", va="bottom",
                    fontsize=5.8, color=C["ink"])
    fig.text(0.5, 0.515, f"dashed circle = reference radius of gyration ({ref_rg:.0f} Å). "
             "All four frames share one scale.", ha="center",
             fontsize=6.0, color=C["muted"])

    axb = fig.add_axes([0.075, 0.10, 0.38, 0.31])
    axb.axhspan(0, 1.0, color=C["oracle"], alpha=0.07, zorder=0)
    axb.axhline(2.0, color=C["floor"], lw=0.8, ls=(0, (4, 3)), zorder=2)
    axb.plot(fr, rg_ratio, "-", lw=1.3, color=C["floor"], zorder=3)
    axb.text(99, rg_ratio[-1], f"  {rg_ratio[-1]:.1f}×", fontsize=6.2,
             color=C["floor"], va="center", fontweight="bold")
    axb.text(50, 2.25, "QC blow-up diagnostic (2×)", fontsize=5.9, color=C["floor"])
    axb.set_xlabel("rollout frame", fontsize=7.0)
    axb.set_ylabel("Rg / reference", fontsize=7.0)
    axb.set_xlim(0, 104); axb.set_ylim(0, 9)
    axb.set_xticks([0, 25, 50, 75, 100])

    axc = fig.add_axes([0.60, 0.10, 0.38, 0.31])
    axc.plot(fr, band, "-", lw=1.3, color=C["oracle"], zorder=3)
    axc.text(99, band[-1], f"  {band[-1]:.2f}", fontsize=6.2, color=C["oracle"],
             va="center", fontweight="bold")
    axc.axhspan(0.95, 1.0, color=C["oracle"], alpha=0.10, zorder=0)
    axc.text(50, 0.90, "reference-like band", fontsize=5.9, color=C["muted"])
    axc.set_xlabel("rollout frame", fontsize=7.0)
    axc.set_ylabel("Cα–Cα bonds in band", fontsize=7.0)
    axc.set_xlim(0, 104); axc.set_ylim(0, 1.05)
    axc.set_xticks([0, 25, 50, 75, 100])

    for xx, yy, letter in ((0.012, 0.945, "a"), (0.012, 0.435, "b"),
                           (0.545, 0.435, "c")):
        fig.text(xx, yy, letter, fontsize=8, fontweight="bold", va="bottom")
    save(fig, "extra4_structural_failure")
    dump("extra4_structural_failure",
         [{"frame": int(f), "rg_over_reference": round(float(r), 3),
           "ca_bond_fraction_in_band": round(float(b), 3)}
          for f, r, b in zip(fr, rg_ratio, band)])


# ═══ E4-3D — same failure, rendered with depth so it reads as expansion ══════
def fig_structural_failure_3d():
    import csv as _csv
    d = np.load(OUT / "data" / "fig4_structural_6kty_A_with_marsfm.npz", allow_pickle=True)
    ca = d["marsfm_ca"]
    ref = d["marsfm_reference_ca"]

    def rg(x):
        return float(np.sqrt(((x - x.mean(0)) ** 2).sum(-1).mean()))

    ref_rg = float(np.median([rg(f) for f in ref]))
    rows = list(_csv.DictReader(
        open(OUT / "data" / "fig4_structural_6kty_A_frame_metrics.csv", encoding="utf-8")))
    mf = [r for r in rows if r["model"] == "marsfm"]
    fr = np.array([int(r["frame"]) for r in mf])
    rg_ratio = np.array([float(r["rg_angstrom"]) for r in mf]) / ref_rg
    band = np.array([float(r["ca_bond_fraction_3p5_to_4p3"]) for r in mf])

    fig = plt.figure(figsize=(W2 * MM, 96 * MM))
    LIM = 200.0
    picks = [(0, C["oracle"]), (99, C["floor"])]

    def sphere(ax, R, col):
        u = np.linspace(0, 2 * np.pi, 40); v = np.linspace(0, np.pi, 20)
        x = R * np.outer(np.cos(u), np.sin(v))
        y = R * np.outer(np.sin(u), np.sin(v))
        z = R * np.outer(np.ones_like(u), np.cos(v))
        ax.plot_surface(x, y, z, color=col, alpha=0.055, linewidth=0, shade=False,
                        zorder=1)

    for k, (fi, col) in enumerate(picks):
        ax = fig.add_axes([0.03 + k * 0.47, 0.50, 0.42, 0.44], projection="3d")
        xyz = ca[fi] - ca[fi].mean(0)
        # depth-faded chain: segments coloured by z so overlapping lines separate
        z = xyz[:, 2]
        zn = (z - z.min()) / (np.ptp(z) + 1e-9)
        for i in range(len(xyz) - 1):
            ax.plot(xyz[i:i + 2, 0], xyz[i:i + 2, 1], xyz[i:i + 2, 2],
                    color=col, lw=0.55, alpha=0.30 + 0.65 * zn[i], zorder=3)
        sphere(ax, rg(ca[fi]), col)                     # its own Rg envelope
        if k == 1:                                      # reference envelope for scale
            sphere(ax, ref_rg, C["muted"])
        ax.set_xlim(-LIM, LIM); ax.set_ylim(-LIM, LIM); ax.set_zlim(-LIM, LIM)
        ax.set_box_aspect((1, 1, 1))
        ax.view_init(elev=18, azim=35)
        ax.set_axis_off()
        r = rg(ca[fi])
        fig.text(0.24 + k * 0.47, 0.955, f"frame {fi}", ha="center", va="bottom",
                 fontsize=6.8, color=C["ink"], fontweight="bold")
        fig.text(0.24 + k * 0.47, 0.487, f"Rg {r:.0f} Å    {r / ref_rg:.1f}× ref",
                 ha="center", va="bottom", fontsize=6.3, color=col, fontweight="bold")
    fig.text(0.5, 0.452, "Shaded ball = radius of gyration; the grey ball on the right is the "
             f"reference ({ref_rg:.0f} Å). Both panels share one scale.",
             ha="center", fontsize=6.0, color=C["muted"])

    axb = fig.add_axes([0.075, 0.09, 0.38, 0.28])
    axb.axhspan(0, 1.0, color=C["oracle"], alpha=0.07, zorder=0)
    axb.axhline(2.0, color=C["floor"], lw=0.8, ls=(0, (4, 3)), zorder=2)
    axb.plot(fr, rg_ratio, "-", lw=1.3, color=C["floor"], zorder=3)
    axb.text(99, rg_ratio[-1], f"  {rg_ratio[-1]:.1f}×", fontsize=6.2, color=C["floor"],
             va="center", fontweight="bold")
    axb.text(50, 2.25, "QC blow-up diagnostic (2×)", fontsize=5.9, color=C["floor"])
    axb.set_xlabel("rollout frame", fontsize=7.0)
    axb.set_ylabel("Rg / reference", fontsize=7.0)
    axb.set_xlim(0, 104); axb.set_ylim(0, 9); axb.set_xticks([0, 25, 50, 75, 100])

    axc = fig.add_axes([0.60, 0.09, 0.38, 0.28])
    axc.plot(fr, band, "-", lw=1.3, color=C["oracle"], zorder=3)
    axc.text(99, band[-1], f"  {band[-1]:.2f}", fontsize=6.2, color=C["oracle"],
             va="center", fontweight="bold")
    axc.axhspan(0.95, 1.0, color=C["oracle"], alpha=0.10, zorder=0)
    axc.text(50, 0.90, "reference-like band", fontsize=5.9, color=C["muted"])
    axc.set_xlabel("rollout frame", fontsize=7.0)
    axc.set_ylabel("Cα–Cα bonds in band", fontsize=7.0)
    axc.set_xlim(0, 104); axc.set_ylim(0, 1.05); axc.set_xticks([0, 25, 50, 75, 100])

    for xx, yy, letter in ((0.012, 0.955, "a"), (0.012, 0.405, "b"), (0.545, 0.405, "c")):
        fig.text(xx, yy, letter, fontsize=8, fontweight="bold", va="bottom")
    save(fig, "extra4b_structural_failure_3d")


# ═══ E4-onset — the frames where it comes apart, drawn at one legible scale ══
# The endpoint is a 8x-expanded scribble: honest, but unreadable at any scale or
# projection. The onset is not. Frames 0-10 span only 2.3x, so one shared scale
# keeps the chain legible while showing the blow-up threshold being crossed.
def fig_structural_failure_onset():
    import csv as _csv
    from mpl_toolkits.mplot3d.art3d import Line3DCollection
    d = np.load(OUT / "data" / "fig4_structural_6kty_A_with_marsfm.npz", allow_pickle=True)
    ca, ref = d["marsfm_ca"], d["marsfm_reference_ca"]
    rg = lambda x: float(np.sqrt(((x - x.mean(0)) ** 2).sum(-1).mean()))
    ref_rg = float(np.median([rg(f) for f in ref]))

    rows = [r for r in _csv.DictReader(
        open(OUT / "data" / "fig4_structural_6kty_A_frame_metrics.csv", encoding="utf-8"))
        if r["model"] == "marsfm"]
    fr = np.array([int(r["frame"]) for r in rows])
    rg_ratio = np.array([float(r["rg_angstrom"]) for r in rows]) / ref_rg
    band = np.array([float(r["ca_bond_fraction_3p5_to_4p3"]) for r in rows])

    PICK = [0, 3, 7, 10]
    BAR = 20.0                                    # scale bar, Å
    SHARED_LIM = 150.0                            # fits frame 10 (max |coord| 142 Å)
    fig = plt.figure(figsize=(W2 * MM, 104 * MM))

    def chain(ax, fi, lim, lw=0.75):
        xyz = ca[fi] - ca[fi].mean(0)
        seg, col = [], []
        for i in range(len(xyz) - 1):                # colour each virtual bond by whether
            seg.append([xyz[i], xyz[i + 1]])         # it still sits in the reference band
            dist = float(np.linalg.norm(xyz[i + 1] - xyz[i]))
            col.append(C["floor"] if dist > 5.0 else C["oracle"])
        ax.add_collection3d(Line3DCollection(seg, colors=col, linewidths=lw, alpha=0.9))
        ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.set_zlim(-lim, lim)
        ax.set_box_aspect((1, 1, 1), zoom=1.5); ax.view_init(elev=16, azim=38)
        ax.set_axis_off()

    for k, fi in enumerate(PICK):
        ax = fig.add_axes([0.015 + k * 0.247, 0.545, 0.235, 0.44], projection="3d")
        # one shared scale across all four: per-panel scaling made the chain look like
        # it was shrinking, which is the opposite of what happens
        chain(ax, fi, SHARED_LIM)
        ax.plot([-SHARED_LIM * 0.95, -SHARED_LIM * 0.95 + BAR],
                [-SHARED_LIM * 0.9, -SHARED_LIM * 0.9],
                [-SHARED_LIM * 0.95, -SHARED_LIM * 0.95], color=C["ink"], lw=1.1, zorder=6)
        r = rg_ratio[fi]
        c_lab = C["floor"] if r >= 2.0 else C["ink"]
        fig.text(0.133 + k * 0.247, 0.975, f"frame {fi}", ha="center", fontsize=6.8,
                 color=C["ink"], fontweight="bold")
        fig.text(0.133 + k * 0.247, 0.525, f"{r:.2f}× reference Rg", ha="center",
                 fontsize=6.3, color=c_lab, fontweight="bold")

    # the shared scale is what makes the growth read correctly, but it also shrinks
    # frame 0 to a blob -- the inset shows the rollout does start from a folded chain
    axi = fig.add_axes([0.012, 0.545, 0.115, 0.20], projection="3d")
    chain(axi, 0, 32.0, lw=0.5)
    fig.text(0.070, 0.552, "frame 0, magnified", ha="center", fontsize=5.8, color=C["muted"])
    fig.text(0.133 + 3 * 0.247, 0.500, "blow-up threshold crossed", ha="center",
             fontsize=5.8, color=C["floor"])
    fig.text(0.5, 0.480,
             "Blue, virtual Cα–Cα bond within the reference band; red, stretched beyond 5 Å.\n"
             f"All four frames share one scale; the bar is {BAR:.0f} Å.",
             ha="center", va="top", fontsize=6.0, color=C["muted"], linespacing=1.5)

    axb = fig.add_axes([0.075, 0.085, 0.38, 0.28])
    axb.axvspan(0, 10, color=C["ink"], alpha=0.055, zorder=0)
    axb.axhline(2.0, color=C["floor"], lw=0.8, ls=(0, (4, 3)), zorder=2)
    axb.plot(fr, rg_ratio, "-", lw=1.3, color=C["floor"], zorder=3)
    axb.plot(PICK, rg_ratio[PICK], "o", ms=2.6, color=C["ink"], zorder=4)
    axb.text(99, rg_ratio[-1], f"  {rg_ratio[-1]:.1f}×", fontsize=6.2, color=C["floor"],
             va="center", fontweight="bold")
    axb.text(55, 2.3, "QC blow-up diagnostic (2×)", fontsize=5.9, color=C["floor"])
    axb.text(12, 7.6, "frames shown above", fontsize=5.9, color=C["muted"])
    axb.set_xlabel("rollout frame", fontsize=7.0)
    axb.set_ylabel("Rg / reference", fontsize=7.0)
    axb.set_xlim(0, 104); axb.set_ylim(0, 9); axb.set_xticks([0, 25, 50, 75, 100])

    axc = fig.add_axes([0.60, 0.085, 0.38, 0.28])
    axc.axvspan(0, 10, color=C["ink"], alpha=0.055, zorder=0)
    axc.axhspan(0.95, 1.0, color=C["oracle"], alpha=0.10, zorder=0)
    axc.plot(fr, band, "-", lw=1.3, color=C["oracle"], zorder=3)
    axc.plot(PICK, band[PICK], "o", ms=2.6, color=C["ink"], zorder=4)
    axc.text(99, band[-1], f"  {band[-1]:.2f}", fontsize=6.2, color=C["oracle"],
             va="center", fontweight="bold")
    axc.text(45, 0.90, "reference-like band", fontsize=5.9, color=C["muted"])
    axc.set_xlabel("rollout frame", fontsize=7.0)
    axc.set_ylabel("Cα–Cα bonds in band", fontsize=7.0)
    axc.set_xlim(0, 104); axc.set_ylim(0, 1.05)
    axc.set_xticks([0, 25, 50, 75, 100]); axc.set_yticks([0, 0.25, 0.5, 0.75, 1.0])

    for xx, yy, letter in ((0.008, 0.975, "a"), (0.008, 0.385, "b"), (0.545, 0.385, "c")):
        fig.text(xx, yy, letter, fontsize=8, fontweight="bold", va="bottom")
    save(fig, "extra4c_structural_failure_onset")
    dump("extra4c_structural_failure_onset",
         [{"protein": "6kty_A", "model": "marsfm", "frame": int(f),
           "rg_over_reference": round(float(rr), 4),
           "ca_bond_fraction_in_band": round(float(bb), 4),
           "shown_in_panel_a": int(f in PICK)}
          for f, rr, bb in zip(fr, rg_ratio, band)])


# ═══ E0 — molecular hero: ensemble vs dynamics on a real protein ═════════════
def _kabsch(P, Q):
    """Rotate/translate P onto Q (both (N,3)); returns aligned P."""
    Pc, Qc = P - P.mean(0), Q - Q.mean(0)
    V, _, Wt = np.linalg.svd(Pc.T @ Qc)
    d = np.sign(np.linalg.det(V @ Wt))
    R = V @ np.diag([1, 1, d]) @ Wt
    return Pc @ R + Q.mean(0)


def _smooth(xyz, k=3, n=6):
    """Catmull-Rom-ish spline through CA points for a tube look (no scipy edge cases)."""
    from scipy.interpolate import splprep, splev
    x, y, z = xyz.T
    try:
        tck, _ = splprep([x, y, z], s=0, k=min(k, len(x) - 1))
        u = np.linspace(0, 1, len(x) * n)
        return np.array(splev(u, tck)).T
    except Exception:
        return xyz


def fig_molecular_hero():
    """One real protein (ATLAS 6kty_A, 196 residues, 100-frame reference MD), aligned by
    Kabsch, carrying the paper's thesis in structure: the ENSEMBLE is the cloud of shapes
    (rigid core + a mobile region that fans out, coloured by per-residue flexibility); the
    DYNAMICS is the time-ordered path that same region traces, which the ensemble discards.
    This is the paper's one molecular anchor and its image-plate archetype."""
    from mpl_toolkits.mplot3d.art3d import Line3DCollection
    from matplotlib.colors import LinearSegmentedColormap, Normalize
    d = np.load(OUT / "data" / "fig4_structural_6kty_A_with_marsfm.npz", allow_pickle=True)
    traj = d["marsfm_reference_ca"].astype(float)          # (101, 196, 3) real MD
    ref = traj[0]
    al = np.array([_kabsch(f, ref) for f in traj])         # superpose to frame 0
    al = al - al.mean(axis=(0, 1))                          # centre
    rmsf = np.sqrt(((al - al.mean(0)) ** 2).sum(-1).mean(0))  # per-residue flexibility
    flex = int(np.argmax(rmsf))                            # most-mobile residue
    LIM = float(np.abs(al).max()) * 0.72

    # rigid→mobile colormap (deep teal-blue to crimson), NMI-restrained
    cmap = LinearSegmentedColormap.from_list(
        "flex", ["#22456F", "#3C8D5B", "#E0A33C", "#C2384A"])
    norm = Normalize(vmin=1.0, vmax=8.0)                  # ticks 2/4/6/8 align, no white tail

    def tube(ax, xyz, lw, alpha, colors=None, single=None, zo=3):
        s = _smooth(xyz)
        rc = np.repeat(rmsf, len(s) // len(xyz) + 1)[:len(s)] if colors is None else None
        seg = np.stack([s[:-1], s[1:]], axis=1)
        if single is not None:
            lc = Line3DCollection(seg, colors=single, linewidths=lw, alpha=alpha, zorder=zo)
        else:
            lc = Line3DCollection(seg, cmap=cmap, norm=norm, linewidths=lw, alpha=alpha, zorder=zo)
            lc.set_array(rc)
        ax.add_collection3d(lc)

    def setup(ax):
        ax.set_xlim(-LIM, LIM); ax.set_ylim(-LIM, LIM); ax.set_zlim(-LIM, LIM)
        ax.set_box_aspect((1, 1, 1), zoom=1.35); ax.view_init(elev=14, azim=-64)
        ax.set_axis_off()

    fig = plt.figure(figsize=(W2 * MM, 88 * MM))

    # ── a  ENSEMBLE: the cloud of shapes ──
    axa = fig.add_axes([0.01, 0.08, 0.485, 0.80], projection="3d")
    for f in al[::3]:                                      # ~34 frames overlaid, faint
        tube(axa, f, lw=0.5, alpha=0.16, zo=2)
    tube(axa, al[0], lw=1.9, alpha=1.0, zo=4)             # one crisp representative
    setup(axa)

    # ── b  DYNAMICS: the ordered path the mobile region traces ──
    axb = fig.add_axes([0.505, 0.08, 0.485, 0.80], projection="3d")
    tube(axb, al[0], lw=1.6, alpha=0.32, single=C["muted"], zo=2)   # faded backbone
    path = al[:, flex, :]                                  # tip position over time
    ps = _smooth(path, n=8)
    tcm = plt.get_cmap("viridis")
    seg = np.stack([ps[:-1], ps[1:]], axis=1)
    lc = Line3DCollection(seg, cmap=tcm, linewidths=2.6, zorder=5)
    lc.set_array(np.linspace(0, 1, len(seg)))
    axb.add_collection3d(lc)
    axb.scatter(*path[0], s=14, color=tcm(0.0), zorder=6)
    axb.scatter(*path[-1], s=14, color=tcm(1.0), zorder=6)
    setup(axb)

    # titles + labels (all clear of the 3D boxes; ≤7 pt per NMI, letters 8 pt)
    fig.text(0.25, 0.955, "Ensemble", ha="center", fontsize=7, fontweight="bold", color=C["ink"])
    fig.text(0.25, 0.915, "the collection of shapes, order discarded", ha="center",
             fontsize=6.4, color=C["muted"])
    fig.text(0.75, 0.955, "Dynamics", ha="center", fontsize=7, fontweight="bold", color=C["ink"])
    fig.text(0.75, 0.915, "the time-ordered path the mobile region traces", ha="center",
             fontsize=6.4, color=C["muted"])
    fig.text(0.012, 0.95, "a", fontsize=8, fontweight="bold")
    fig.text(0.508, 0.95, "b", fontsize=8, fontweight="bold")

    # RMSF colourbar (rigid→mobile)
    cax = fig.add_axes([0.14, 0.11, 0.17, 0.022])
    import matplotlib as mpl
    cb = mpl.colorbar.ColorbarBase(cax, cmap=cmap, norm=norm, orientation="horizontal")
    cb.set_label("per-residue flexibility, RMSF (Å)", fontsize=6.0, labelpad=1.5)
    cb.ax.tick_params(labelsize=5.6, length=2, pad=1)
    cb.set_ticks([2, 4, 6, 8])

    # time colourbar for panel b
    tax = fig.add_axes([0.635, 0.11, 0.17, 0.022])
    cbt = mpl.colorbar.ColorbarBase(tax, cmap=tcm, orientation="horizontal")
    cbt.set_label("rollout time (frame)", fontsize=6.0, labelpad=1.5)
    cbt.set_ticks([0, 0.5, 1.0]); cbt.set_ticklabels(["0", "50", "100"])
    cbt.ax.tick_params(labelsize=5.6, length=2, pad=1)
    save(fig, "extra0_molecular_hero")


# ═══ E0b — TICA free-energy landscape: the same density, path vs no path ═════
def fig_landscape_hero():
    """A real ATLAS reference trajectory (5ftw_A, 3 replicates x 101 frames) on its own
    TICA free-energy landscape. Both panels share one landscape and one set of frames --
    what an ensemble metric sees. Left: the trajectory threads the basins in time order
    (the dynamics). Right: the identical frames, shuffled -- same density, no process.
    The real-data realisation of the ensemble-vs-dynamics schematic (Extended Data Fig. 4)."""
    from scipy.stats import gaussian_kde
    from matplotlib.collections import LineCollection
    import matplotlib as mpl
    z = np.load(OUT / "data" / "landscape_5ftw_A.npz", allow_pickle=True)
    Y = z["tica"].astype(float)                            # (303, 2)
    n = int(z["n_frames_per_rep"])                         # 101

    kde = gaussian_kde(Y.T, bw_method=0.30)
    pad = 0.5
    xs = np.linspace(Y[:, 0].min() - pad, Y[:, 0].max() + pad, 160)
    ys = np.linspace(Y[:, 1].min() - pad, Y[:, 1].max() + pad, 160)
    XX, YY = np.meshgrid(xs, ys)
    Fe = -np.log(kde(np.vstack([XX.ravel(), YY.ravel()])).reshape(XX.shape) + 1e-9)
    Fe -= Fe.min()

    fig = plt.figure(figsize=(W2 * MM, 82 * MM))
    rng = np.random.default_rng(0)
    perm = rng.permutation(len(Y))
    path = Y[:n]                                           # replicate 1 = one trajectory

    for k, (title, sub) in enumerate([
            ("Real dynamics", "the trajectory threads the basins in time order"),
            ("Shuffled frames", "the same frames, temporal order destroyed")]):
        ax = fig.add_axes([0.055 + k * 0.475, 0.235, 0.40, 0.635])
        ax.contourf(XX, YY, Fe, levels=13, cmap="Blues_r", zorder=1)
        ax.contour(XX, YY, Fe, levels=13, colors="white", linewidths=0.25, alpha=0.45, zorder=2)
        if k == 0:
            seg = np.stack([path[:-1], path[1:]], axis=1)
            lc = LineCollection(seg, cmap="viridis", linewidths=1.7, zorder=4)
            lc.set_array(np.linspace(0, 1, len(seg)))
            ax.add_collection(lc)
            ax.scatter(*path[0], s=20, c="#440154", zorder=5, ec="white", lw=0.6)
            ax.scatter(*path[-1], s=20, c="#fde725", zorder=5, ec="white", lw=0.6)
        else:
            ax.scatter(Y[perm, 0], Y[perm, 1], s=8, c=C["floor"], alpha=0.75,
                       zorder=4, ec="white", lw=0.25)
        ax.set_xlim(xs.min(), xs.max()); ax.set_ylim(ys.min(), ys.max())
        ax.set_xticks([]); ax.set_yticks([])
        ax.set_xlabel("TICA 1", fontsize=6.5); ax.set_ylabel("TICA 2", fontsize=6.5)
        cx = 0.055 + k * 0.475 + 0.20
        fig.text(cx, 0.945, title, ha="center", fontsize=7, fontweight="bold", color=C["ink"])
        fig.text(cx, 0.912, sub, ha="center", fontsize=6.3, color=C["muted"])
        fig.text(0.055 + k * 0.475 - 0.035, 0.945, "ab"[k], fontsize=8, fontweight="bold")

    # time colourbar under panel a (clear of the TICA-1 xlabel); free-energy note under panel b
    tax = fig.add_axes([0.155, 0.145, 0.18, 0.02])
    cbt = mpl.colorbar.ColorbarBase(tax, cmap=plt.get_cmap("viridis"), orientation="horizontal")
    cbt.set_label("trajectory time (frame)", fontsize=6.0, labelpad=1.5)
    cbt.set_ticks([0, 0.5, 1.0]); cbt.set_ticklabels(["0", "50", "100"])
    cbt.ax.tick_params(labelsize=5.6, length=2, pad=1)
    fig.text(0.73, 0.155, "dark = populated (low free energy)", fontsize=6.0,
             color=C["muted"], ha="center")

    fig.text(0.5, 0.028, "Both panels share one free-energy landscape and one set of conformations; "
             "an ensemble metric sees the identical density, and only the left carries the ordered "
             "process.", ha="center", fontsize=6.3, color=C["ink"])
    save(fig, "extra0b_landscape_hero")


# ═══ FIG 1 — the hero opener: ensemble is not dynamics, on a real protein ════
def fig1_hero():
    """The paper's opening visual, all on one real protein (ATLAS 5ftw_A). (a) The
    conformational ensemble a generative model reproduces: a Cα tube coloured by
    per-residue flexibility, with the mobile region fanning into a cloud of overlaid
    frames. (b) The same trajectory on its TICA free-energy landscape, threading the
    basins in time order — the dynamics. (c) The identical frames shuffled — same
    density, no process. An ensemble metric cannot separate b from c."""
    from mpl_toolkits.mplot3d.art3d import Line3DCollection
    from matplotlib.colors import LinearSegmentedColormap, Normalize
    from matplotlib.collections import LineCollection
    from scipy.stats import gaussian_kde
    import matplotlib as mpl

    ca = np.load(OUT / "data" / "hero_5ftw_A_ca.npz", allow_pickle=True)["ca"].astype(float)
    traj = ca.reshape(-1, ca.shape[2], 3)                 # (303, 256, 3)
    al = np.array([_kabsch(f, traj[0]) for f in traj])
    al = al - al.mean(axis=(0, 1))
    rmsf = np.sqrt(((al - al.mean(0)) ** 2).sum(-1).mean(0))
    LIM = float(np.abs(al).max()) * 0.70
    cmap = LinearSegmentedColormap.from_list("flex", ["#22456F", "#3C8D5B", "#E0A33C", "#C2384A"])
    norm = Normalize(vmin=1.0, vmax=8.0)

    Y = np.load(OUT / "data" / "landscape_5ftw_A.npz", allow_pickle=True)["tica"].astype(float)
    n = 101
    kde = gaussian_kde(Y.T, bw_method=0.30)
    pad = 0.5
    xs = np.linspace(Y[:, 0].min() - pad, Y[:, 0].max() + pad, 150)
    ys = np.linspace(Y[:, 1].min() - pad, Y[:, 1].max() + pad, 150)
    XX, YY = np.meshgrid(xs, ys)
    Fe = -np.log(kde(np.vstack([XX.ravel(), YY.ravel()])).reshape(XX.shape) + 1e-9)
    Fe -= Fe.min()

    fig = plt.figure(figsize=(W2 * MM, 66 * MM))

    # ── a  molecular ensemble ──
    axa = fig.add_axes([0.0, 0.08, 0.34, 0.80], projection="3d")
    for f in al[::4]:
        seg = np.stack([f[:-1], f[1:]], axis=1)
        lc = Line3DCollection(seg, cmap=cmap, norm=norm, linewidths=0.45, alpha=0.14, zorder=2)
        lc.set_array(rmsf[:-1]); axa.add_collection3d(lc)
    seg = np.stack([al[0][:-1], al[0][1:]], axis=1)
    lc = Line3DCollection(seg, cmap=cmap, norm=norm, linewidths=1.9, alpha=1.0, zorder=4)
    lc.set_array(rmsf[:-1]); axa.add_collection3d(lc)
    axa.set_xlim(-LIM, LIM); axa.set_ylim(-LIM, LIM); axa.set_zlim(-LIM, LIM)
    axa.set_box_aspect((1, 1, 1), zoom=1.4); axa.view_init(elev=14, azim=-64); axa.set_axis_off()

    # ── b / c  landscape: path vs shuffled ──
    rng = np.random.default_rng(0); perm = rng.permutation(len(Y)); path = Y[:n]
    for k, ax in enumerate([fig.add_axes([0.375, 0.17, 0.29, 0.62]),
                            fig.add_axes([0.695, 0.17, 0.29, 0.62])]):
        ax.contourf(XX, YY, Fe, levels=13, cmap="Blues_r", zorder=1)
        ax.contour(XX, YY, Fe, levels=13, colors="white", linewidths=0.22, alpha=0.45, zorder=2)
        if k == 0:
            seg = np.stack([path[:-1], path[1:]], axis=1)
            lc = LineCollection(seg, cmap="viridis", linewidths=1.5, zorder=4)
            lc.set_array(np.linspace(0, 1, len(seg))); ax.add_collection(lc)
            ax.scatter(*path[0], s=15, c="#440154", zorder=5, ec="white", lw=0.5)
            ax.scatter(*path[-1], s=15, c="#fde725", zorder=5, ec="white", lw=0.5)
        else:
            ax.scatter(Y[perm, 0], Y[perm, 1], s=6, c=C["floor"], alpha=0.7, zorder=4, ec="white", lw=0.2)
        ax.set_xlim(xs.min(), xs.max()); ax.set_ylim(ys.min(), ys.max())
        ax.set_xticks([]); ax.set_yticks([])
        ax.set_xlabel("TICA 1", fontsize=6.2); ax.set_ylabel("TICA 2", fontsize=6.2)

    # titles + letters
    heads = [(0.165, "Conformational ensemble", "a real protein; the mobile region fans out"),
             (0.520, "Dynamics", "the trajectory threads the basins in time"),
             (0.840, "Shuffled frames", "same frames, order destroyed")]
    for cx, t, s in heads:
        fig.text(cx, 0.955, t, ha="center", fontsize=7, fontweight="bold", color=C["ink"])
        fig.text(cx, 0.918, s, ha="center", fontsize=6.0, color=C["muted"])
    for x, l in [(0.01, "a"), (0.365, "b"), (0.685, "c")]:
        fig.text(x, 0.95, l, fontsize=8, fontweight="bold")

    # colourbars
    cax = fig.add_axes([0.045, 0.11, 0.14, 0.02])
    cb = mpl.colorbar.ColorbarBase(cax, cmap=cmap, norm=norm, orientation="horizontal")
    cb.set_label("flexibility, RMSF (Å)", fontsize=5.8, labelpad=1.3)
    cb.set_ticks([2, 4, 6, 8]); cb.ax.tick_params(labelsize=5.4, length=2, pad=1)
    tax = fig.add_axes([0.44, 0.075, 0.16, 0.02])
    cbt = mpl.colorbar.ColorbarBase(tax, cmap=plt.get_cmap("viridis"), orientation="horizontal")
    cbt.set_label("trajectory time (frame)", fontsize=5.8, labelpad=1.3)
    cbt.set_ticks([0, 0.5, 1.0]); cbt.set_ticklabels(["0", "50", "100"])
    cbt.ax.tick_params(labelsize=5.4, length=2, pad=1)
    dump("fig1a_molecular_ensemble", [
        {"protein": "5ftw_A", "residue": i + 1, "rmsf_angstrom": float(v)}
        for i, v in enumerate(rmsf)
    ])
    save(fig, "fig1_hero_ensemble_not_dynamics")


# ═══ ED FIG 2 (merged) — physical QC population + one failure's structure ════
def fig_ed2_merged():
    """Physical quality control across the ordered models (population, a–b) plus the
    structure and mechanism of a single Layer-4 failure (MarS-FM on 6kty_A, c–e).
    Panel c views frames independently fitted for legibility, with a common-scale
    inset and the Rg ratios carrying the true expansion, so a reader is not misled by
    apparent size. Merges the former ED Fig. 2 (a,b) with the structural snapshot."""
    import csv as _csv
    from PIL import Image
    from mpl_toolkits.mplot3d.art3d import Line3DCollection
    D = OUT / "data"
    ed = list(_csv.DictReader(open(D.parent / "ed_fig2_source_data.csv", encoding="utf-8")))
    fm = [r for r in _csv.DictReader(open(D / "fig4_structural_6kty_A_frame_metrics.csv", encoding="utf-8"))]
    npz = np.load(D / "fig4_structural_6kty_A_with_marsfm.npz", allow_pickle=True)
    ca = npz["marsfm_ca"].astype(float)                    # (100, 196, 3)
    models = ["confrover", "biokinema", "mdgen", "marsfm", "protdyn_dynamics"]
    n_by_model = {
        "confrover": 73,
        "biokinema": 81,
        "mdgen": 82,
        "marsfm": 82,
        "protdyn_dynamics": 74,
    }
    labs = [
        f"{name} (n = {n_by_model[m]})"
        for m, name in zip(
            models, ["ConfRover", "BioKinema", "MDGen", "MarS-FM", "ProTDyn"]
        )
    ]
    ys = np.arange(len(models))[::-1]

    fig = plt.figure(figsize=(W2 * MM, 168 * MM))

    # ── a  L4 status composition ──
    axa = fig.add_axes([0.15, 0.775, 0.31, 0.155])
    # Blue/coral rather than green/red keeps the status composition readable
    # under common colour-vision deficiencies and in greyscale.
    stat = [("VALID", "#5B8FC9"), ("INVALID_GEOMETRY", "#E79E9B"),
            ("TOO_COLD", "#CBD5DF"), ("TOO_HOT_OR_DIVERGED", "#F0CB8E")]
    disp = {"VALID": "valid", "INVALID_GEOMETRY": "invalid geometry",
            "TOO_COLD": "cold", "TOO_HOT_OR_DIVERGED": "hot/diverged"}
    left = np.zeros(len(models))
    for key, col in stat:
        vals = [float(next(r["value"] for r in ed if r["panel"] == "l4_status"
                and r["model"] == m and r["measure"] == key)) for m in models]
        axa.barh(ys, vals, left=left, height=0.6, color=col, edgecolor="white",
                 linewidth=0.5, label=disp[key], zorder=2)
        for y, v, l in zip(ys, vals, left):
            if v >= 0.06:
                axa.text(l + v / 2, y, f"{v*100:.0f}", ha="center", va="center",
                         fontsize=5.8, color="white" if key == "VALID" else VINK,
                         fontweight="bold", zorder=3)
        left += np.asarray(vals)
    axa.set_yticks(ys); axa.set_yticklabels(labs, fontsize=6.2)
    axa.set_xlim(0, 1); axa.set_xticks([0, 0.5, 1]); axa.set_xticklabels(["0", "0.5", "1"])
    axa.set_xlabel("fraction of scored proteins", fontsize=6.6); axa.tick_params(length=2)
    axa.legend(loc="upper left", bbox_to_anchor=(1.03, 1.0), ncol=1, fontsize=5.3,
               handlelength=0.9, handletextpad=0.3, labelspacing=0.5, borderpad=0.3,
               title="L4 status", title_fontsize=5.8)

    # ── b  cross-protein Rg ratio ──
    axb = fig.add_axes([0.72, 0.775, 0.265, 0.155])
    rng = np.random.default_rng(7)
    axb.axvspan(2.0, 12, color="#FBECEC", zorder=0)
    for y, m in zip(ys, models):
        v = np.array([float(r["value"]) for r in ed if r["panel"] == "rg_ratio" and r["model"] == m])
        if len(v) == 0:
            axb.text(0.13, y, "not recorded", ha="left", va="center",
                     fontsize=5.6, color=C["muted"])
            continue
        axb.scatter(v, y + rng.uniform(-0.22, 0.22, len(v)), s=4, color="#B7BCC2",
                    edgecolors="none", alpha=0.85, zorder=2)
        q1, med, q3 = np.quantile(v, [0.25, 0.5, 0.75])
        axb.plot([q1, q3], [y, y], lw=1.0, color=C["ink"], solid_capstyle="butt", zorder=3)
        axb.plot([med], [y], "o", ms=5.5, mfc="white", mec=C["ink"], mew=0.8, zorder=4)
    axb.axvline(1.0, lw=0.8, ls=(0, (3, 2)), color="#9AA0A6", zorder=1)
    axb.set_xscale("log"); axb.set_xlim(0.1, 12)
    axb.set_xticks([0.1, 1, 2, 10]); axb.xaxis.set_major_formatter(
        __import__("matplotlib").ticker.FixedFormatter(["0.1", "1", "2", "10"]))
    axb.set_yticks(ys); axb.set_yticklabels(labs, fontsize=6.2)
    axb.set_xlabel(r"model / reference R$_g$", fontsize=6.6); axb.tick_params(length=2)
    axb.text(4.5, len(models) - 0.35, ">2× blow-up", ha="center", fontsize=6.0,
             color=C["floor"], fontweight="bold")
    axb.texts[-1].set_text(">2-fold blow-up")
    axb.texts[-1].set_color(C["ink"])

    # ── c  structural hero: frame 0 vs 99, spline-smoothed Cα tube coloured N→C by
    #    residue (the standard spectrum) so a sprawling chain still reads as one protein
    from matplotlib.colors import LinearSegmentedColormap
    spec = LinearSegmentedColormap.from_list(  # macaron N→C spectrum, blue→teal→apricot→coral
        "spec", ["#5B8FC9", "#63C1B0", "#F0CB8E", "#E79E9B"])

    def tube(ax, xyz, lw, lim, mono=None, alpha=0.95, zo=3):
        s = _smooth(xyz, n=6)
        seg = np.stack([s[:-1], s[1:]], axis=1)
        if mono is not None:
            lc = Line3DCollection(seg, colors=mono, linewidths=lw, alpha=alpha, zorder=zo)
        else:
            lc = Line3DCollection(seg, cmap=spec, linewidths=lw, alpha=alpha, zorder=zo)
            lc.set_array(np.linspace(0, 1, len(seg)))
        ax.add_collection3d(lc)
        ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.set_zlim(-lim, lim)
        ax.set_box_aspect((1, 1, 1), zoom=1.55); ax.view_init(elev=16, azim=40); ax.set_axis_off()

    f0 = ca[0] - ca[0].mean(0)
    f99 = ca[99] - ca[99].mean(0)
    ax0 = fig.add_axes([0.055, 0.40, 0.30, 0.30], projection="3d")
    tube(ax0, f0, 1.7, float(np.abs(f0).max()) * 1.05)
    ax99 = fig.add_axes([0.375, 0.40, 0.30, 0.30], projection="3d")
    tube(ax99, f99, 1.0, float(np.abs(f99).max()) * 1.05)
    # common-scale inset (both on frame-99 extent): proves the true expansion. Here the
    # two frames are MONO (frame 0 dark blue, frame 99 red) not rainbow, so the small
    # folded frame 0 stays identifiable inside the sprawl instead of blending into it.
    axins = fig.add_axes([0.70, 0.44, 0.205, 0.22], projection="3d")
    common = float(np.abs(f99).max()) * 1.05
    tube(axins, f99, 0.65, common, mono="#D96A66", alpha=0.60, zo=2)   # faded red sprawl
    tube(axins, f0, 2.6, common, mono="#12305A", alpha=1.0, zo=6)      # bold navy, on top

    # Replace the line-only matplotlib views with ray-traced PyMOL C-alpha tubes.
    # The source has C-alpha coordinates only, so no secondary structure is inferred.
    ax0.set_visible(False)
    ax99.set_visible(False)
    axins.set_visible(False)
    render_dir = OUT / "pymol_ed2"
    render_paths = {
        "frame0": render_dir / "frame0_folded.png",
        "frame99": render_dir / "frame99_diverged.png",
        "overlay": render_dir / "frame0_frame99_common_scale.png",
    }
    missing = [str(path) for path in render_paths.values() if not path.exists()]
    if missing:
        raise FileNotFoundError(
            "Missing PyMOL structural render(s). Run "
            "render_ed2_structures_pymol.py first: " + ", ".join(missing)
        )

    def image_panel(rect, path, border=False):
        ax = fig.add_axes(rect, zorder=20)
        ax.set_facecolor("white")
        # PyMOL already ray-traces and antialiases the tube. A second Lanczos
        # pass softened fine chain segments and introduced visible ringing.
        im = Image.open(path).convert("RGBA")
        # Flattened Extended Data artwork is capped at 300 dpi. Downsample once
        # from the high-resolution PyMOL ray trace before vector embedding so
        # PDF/EPS do not carry needlessly oversized raster payloads.
        target = (
            max(1, round(rect[2] * fig.get_figwidth() * 300)),
            max(1, round(rect[3] * fig.get_figheight() * 300)),
        )
        im.thumbnail(target, Image.Resampling.LANCZOS)
        ax.imshow(im, interpolation="none")
        ax.set_xticks([]); ax.set_yticks([])
        for spine in ax.spines.values():
            spine.set_visible(border)
            spine.set_edgecolor("#D7DADF")
            spine.set_linewidth(0.55)
        return ax

    image_panel([0.055, 0.425, 0.285, 0.245], render_paths["frame0"])
    image_panel([0.365, 0.425, 0.285, 0.245], render_paths["frame99"])
    image_panel([0.685, 0.445, 0.275, 0.205], render_paths["overlay"], border=True)

    fig.text(0.205, 0.685, "frame 0: folded", ha="center", fontsize=6.6,
             fontweight="bold", color=C["oracle"])
    fig.text(0.205, 0.408, "Rg 0.9× reference", ha="center", fontsize=6.2, color=C["ink"])
    fig.text(0.525, 0.685, "frame 99: diverged", ha="center", fontsize=6.6,
             fontweight="bold", color=C["floor"])
    fig.text(0.525, 0.408, "Rg 8.1× reference", ha="center", fontsize=6.2, color=C["floor"])
    fig.text(0.823, 0.675, "common spatial scale", ha="center", fontsize=6.2,
             fontweight="bold", color=C["ink"])
    fig.text(0.823, 0.655, "frame 0 (blue) inside frame 99 (red)", ha="center",
             fontsize=5.6, color=C["muted"])
    fig.text(0.50, 0.375, "Views independently fitted for structural readability; apparent sizes are "
             r"not comparable. R$_g$ values report the true scale difference.",
             ha="center", fontsize=5.8, color=C["muted"])
    # Keep text neutral; colour is reserved for the molecular traces and data.
    fig.texts[-7].set_text("frame 0 - folded")
    fig.texts[-6].set_text(r"R$_g$ 0.9$\times$ reference")
    fig.texts[-5].set_text("frame 99 - diverged")
    fig.texts[-4].set_text(r"R$_g$ 8.1$\times$ reference")
    for txt in fig.texts[-7:-3]:
        txt.set_color(C["ink"])

    # ── d / e  rollout curves (same failure) ──
    mf = [r for r in fm if r["model"] == "marsfm"]
    fr = np.array([int(r["frame"]) for r in mf])
    ref_rg = np.median([float(r["rg_angstrom"]) for r in fm if r["model"] == "reference"])
    rgr = np.array([float(r["rg_angstrom"]) for r in mf]) / ref_rg
    band = np.array([float(r["ca_bond_fraction_3p5_to_4p3"]) for r in mf])

    axd = fig.add_axes([0.10, 0.075, 0.36, 0.20])
    axd.axhline(2.0, color=C["floor"], lw=0.8, ls=(0, (4, 3)), zorder=2)
    axd.plot(fr, rgr, "-", lw=0.95, color=C["floor"], zorder=3)
    axd.text(99, rgr[-1], f"  {rgr[-1]:.1f}×", fontsize=6.2, color=C["floor"], va="center", fontweight="bold")
    axd.text(52, 2.35, "QC blow-up diagnostic (2×)", fontsize=5.8, color=C["floor"])
    axd.set_xlim(0, 104); axd.set_ylim(0, 9); axd.set_xticks([0, 50, 100]); axd.set_yticks([0, 2, 4, 6, 8])
    axd.texts[-2].set_text(rf"  {rgr[-1]:.1f}$\times$")
    axd.texts[-2].set_color(C["ink"])
    axd.texts[-1].set_text("QC blow-up diagnostic (2-fold)")
    axd.texts[-1].set_color(C["ink"])
    axd.set_xlabel("rollout frame", fontsize=6.6); axd.set_ylabel(r"R$_g$ / reference", fontsize=6.6)
    axd.tick_params(length=2)

    axe = fig.add_axes([0.60, 0.075, 0.36, 0.20])
    axe.axhspan(0.95, 1.0, color=C["oracle"], alpha=0.10, zorder=0)
    axe.plot(fr, band, "-", lw=0.95, color=C["oracle"], zorder=3)
    axe.text(99, band[-1], f"  {band[-1]:.2f}", fontsize=6.2, color=C["ink"], va="center", fontweight="bold")
    axe.text(50, 0.90, "reference-like band", fontsize=5.8, color=C["muted"])
    axe.set_xlim(0, 104); axe.set_ylim(0, 1.05); axe.set_xticks([0, 50, 100]); axe.set_yticks([0, 0.5, 1.0])
    axe.set_xlabel("rollout frame", fontsize=6.6); axe.set_ylabel("Cα–Cα bonds in band", fontsize=6.6)
    axe.set_ylabel(r"C$_\alpha$-C$_\alpha$ bonds in band", fontsize=6.6)
    axe.tick_params(length=2)

    # panel letters + headings
    for x, y, l, t in [(0.035, 0.945, "a", "Layer-4 status (all scored proteins)"),
                       (0.67, 0.945, "b", "Global size stability"),
                       # 0.715 put this heading's top edge through the bottom of panel a's
                       # "fraction of scored proteins" x label. Dropping it 0.007 clears
                       # that and still leaves ~0.013 above panel c's frame sub-labels.
                       (0.035, 0.708, "c", "Representative rollout with Layer-4 geometry failure (MarS-FM, 6kty_A)"),
                       (0.035, 0.290, "d", "Global expansion over rollout"),
                       (0.545, 0.290, "e", "Local chain geometry over rollout")]:
        fig.text(x, y, l, fontsize=8, fontweight="bold")
        fig.text(x + 0.022, y, t, fontsize=6.6, fontweight="bold", color=C["ink"], va="bottom")
    # NOT "ed_fig2_ordered_qc": that stem belongs to make_v4_figures.ed2(), the four-panel
    # a-d plate the Extended Data Fig. 1 caption actually describes. Both scripts were
    # writing the same stem, so whichever ran last silently became the delivered figure --
    # running them in alphabetical order replaced ED Fig. 1 with this five-panel merge.
    save(fig, "ed_ordered_qc_merged", ed=True)


if __name__ == "__main__":
    fig_ed2_merged()
    fig1_hero()
    # fig1_hero() produces the accepted a-c mechanism plate. Preserve that
    # intermediate under a distinct name, then append the frozen 82-protein
    # temporal-corruption panel. This prevents a routine figure rebuild from
    # silently replacing the complete a-d Figure 1 with its a-c input.
    abc = OUT / "data" / "fig1_hero_ensemble_not_dynamics_abc.svg"
    abc.parent.mkdir(parents=True, exist_ok=True)
    abc.write_bytes((OUT / "fig1_hero_ensemble_not_dynamics.svg").read_bytes())
    from make_fig1_hero_with_population import main as compose_fig1
    compose_fig1()
    fig_molecular_hero()
    fig_landscape_hero()
    fig_verdict_census()
    fig_per_protein_spread()
    fig_concept_schematic()
    fig_structural_failure()
    fig_structural_failure_3d()
    fig_structural_failure_onset()
    print("PROBLEMS:", {k: v for k, v in __import__("make_v4_figures").PROBLEMS.items() if v})
