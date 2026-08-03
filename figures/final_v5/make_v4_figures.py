#!/usr/bin/env python
"""dynbench figure set — v4: a faithful implementation of the accepted v6 design.

Matched to the reference artwork construct-by-construct:
  Fig 1  three-stage schematic. FOUR differently-coloured layer chips (grey/blue/teal/
         purple), a segmented floor->oracle ruler (red | black | blue) carrying a solid
         black diamond, anchor labels UNDER their dots, coloured elbow connectors that
         run from the anchors up into the layer strip.
  Fig 2  (a) L2-realdyn plane: large role-coloured markers, model names coloured with the
         (L2, realdyn) pair on a second line, a red double-headed arrow spanning the i.i.d.
         gap, and a DETACHED ensemble-only rail drawn as its own axis with its own ticks.
         (b) gate decomposition: legend on top, points joined by a grey curve, the MarS-FM
         panel boxed in red.
  Fig 3  ONE row of three groups (a | b | c), not stacked rows.
  Fig 4  2x2; grey jackknife range lines carrying the individual leave-one-out dots;
         curly-brace row grouping in panel d.
  ED 1   ONE row of groups (a | b | c) + the 3x3 correlation matrix as (d).
  ED 2   ONE row of four groups (a | b | c | d).

Deviations from the reference, and why:
  * No in-figure figure title. Nature forbids it and the design spec says so explicitly;
    the title lives in the caption.
  * Every point sits at its TRUE value from the frozen board (the reference artwork drew
    several models on the diagonal rather than at their real coordinates).

Run: python figures/final_v4/make_v4_figures.py
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib as mpl
import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Ellipse, FancyArrowPatch, FancyBboxPatch, Rectangle

sys.path.insert(0, str(Path(__file__).resolve().parent))

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "submission_NMI" / "figures" / "final_v5"
OUT.mkdir(parents=True, exist_ok=True)
MM = 1.0 / 25.4
# Nature Machine Intelligence caps figure width at 180 mm (not the 183 mm Nature
# double-column measure). W1 is the single-column width.
W2, W1 = 180.0, 87.0

# ── palette read off the reference artwork ───────────────────────────────────
C = {
    "ink": "#111111",
    "muted": "#6E7378",
    "guide": "#C9CDD1",
    # hues calibrated against 10 published NMI figure sets: navy / crimson / teal kept for
    # their semantic roles but pulled off full saturation; MDGen's grey darkened because at
    # 6 pt the original #959CA4 was too light to read as a label colour.
    "oracle": "#22456F",
    "floor": "#C2384A",
    "ou": "#1B7F70",
    "msm": "#4FA3A0",
    "confrover": "#7A4A9E",
    "mdgen": "#7E858D",
    "marsfm": "#111111",
    "protdyn_dynamics": "#B06A4A",
    "biokinema": "#D99A00",
    "ens": "#8A9098",
    # Fig-1 layer chips: four distinct hues, light tint + saturated border
    "l1e": "#8A9096", "l1f": "#F3F4F5",
    "l2e": "#2E5FA3", "l2f": "#E9F0F9",
    "l3e": "#2E8B7A", "l3f": "#E8F4F1",
    "l4e": "#8B5FA8", "l4f": "#F4ECF8",
    # ED2 status colours
    "valid": "#1F4E79", "invalid": "#C0392B",
    "cold": "#8FA8C0", "hot": "#E08A3C",
}
ENS_N = {"alphaflow": 82, "bioemu": 82, "p2dflow": 65, "str2str": 82}
ROLE = {
    "classical_md":    ("replicate oracle", C["oracle"], "o", 7.0),
    "iid_equilibrium": ("i.i.d. floor",     C["floor"],  "v", 7.5),
    "tica_ou":         ("OU surrogate",     C["ou"],     "^", 7.0),
    "msm_generative":  ("MSM surrogate",    C["msm"],    "s", 6.5),
    "confrover":       ("ConfRover",        C["confrover"], "D", 6.5),
    "mdgen":           ("MDGen",            C["mdgen"],  "p", 8.0),
    "marsfm":          ("MarS-FM",          C["marsfm"], "X", 8.0),
    "protdyn_dynamics": ("ProTDyn",         C["protdyn_dynamics"], "P", 7.5),
    "biokinema":       ("BioKinema",        C["biokinema"], "h", 7.5),
    "alphaflow":       ("AlphaFlow",        C["ens"],    "s", 5.5),
    "p2dflow":         ("P2DFlow",          C["ens"],    "s", 5.5),
    "bioemu":          ("BioEmu",           C["ens"],    "s", 5.5),
    "str2str":         ("Str2Str",          C["ens"],    "s", 5.5),
}

mpl.rcParams["hatch.linewidth"] = 0.45
mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 6.5,
    "axes.linewidth": 0.8,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.edgecolor": C["ink"],
    "axes.labelcolor": C["ink"],
    "axes.labelsize": 7.0,
    "xtick.labelsize": 6.4,
    "ytick.labelsize": 6.4,
    "xtick.major.width": 0.8,
    "ytick.major.width": 0.8,
    "xtick.major.size": 2.6,
    "ytick.major.size": 2.6,
    "xtick.color": C["ink"],
    "ytick.color": C["ink"],
    "text.color": C["ink"],
    "legend.fontsize": 6.4,
    "legend.frameon": False,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "figure.facecolor": "white",
    "savefig.facecolor": "white",
})


def jload(p):
    with Path(p).open("r", encoding="utf-8") as f:
        return json.load(f)


def sg(x, nd=2):
    """Signed number with a typographic minus (U+2212), not a hyphen."""
    return f"{x:+.{nd}f}".replace("-", "−")


def pfmt(p):
    """Nature-family P formatting: two significant figures, plain decimal throughout.

    An earlier version rendered p < 0.001 in scientific notation using real Unicode
    superscript glyphs (U+207B U+2074 ...) rather than mathtext, because mathtext draws a
    superscript at ~0.7x the base size and silently pushed a 6.2 pt annotation to 4.3 pt --
    under the journal's 5 pt floor. But the figure font stack leads with Arial, and Arial has
    no U+207B: the exponent's minus sign rasterised as a missing-glyph box in the delivered
    PNG and PDF while the SVG source looked correct, so nothing that inspected the source
    could catch it. Decimals need no glyph Arial lacks. The smallest P we report is 6.7e-4,
    which is perfectly legible as 0.0007.
    """
    if p < 1e-3:
        return f"{p:.4f}"
    return f"{p:.3f}".rstrip("0").rstrip(".") if p < 0.1 else f"{p:.2f}"


CI = jload(ROOT / "audits" / "leaderboard_ci_v8_native_final.json")
CI_V7 = jload(ROOT / "figure1_frozen_v7_candidate" / "leaderboard_ci.json")
FIG5_TEMP_PATH = (
    ROOT / "submission_NMI" / "audits" / "figure5_temporal_only_summary.json"
)


def figure5_temporal_sources():
    """Load Figure 5-only inputs without coupling every figure to that audit."""
    if not FIG5_TEMP_PATH.is_file():
        raise FileNotFoundError(
            "Figure 5 temporal audit is missing: " + str(FIG5_TEMP_PATH)
        )
    document = jload(FIG5_TEMP_PATH)
    peptide = {
        (row["dataset"], row["model"]): row
        for row in document["peptide_rows"]
    }
    protein = {
        (row["dataset"], row["model"]): row
        for row in document["protein_rows"]
    }
    return peptide, protein


def ci(m, k):
    aliases = {"protdyn_dynamics": "protdyn"}
    key = aliases.get(m, m)
    source = CI if key in CI and k in CI[key] else CI_V7
    v = source[key if source is CI else m][k]
    return v["point"], v["lo"], v["hi"]


SUB_GAP = 0.028   # heading-to-subtitle spacing, in figure fraction


def plabel(fig, ax, letter, title, dx=-0.085, dy=0.052, sub=None):
    """Panel letter + heading anchored to the axes box (never clipped, never on ticks).

    `dy` is the clearance above the axes of the LOWEST element of the stack, so a panel
    with a subtitle keeps that subtitle outside the axes instead of dropping it in on top
    of the data. The subtitle used to be drawn at `dy - SUB_GAP`, which for the two Fig. 5
    panels that pass dy=0.020 put it 0.008 BELOW the axes top, straight through the bold
    group labels; the collision was only 9% of the long subtitle box and so sat under the
    overlap audit's 10% filter.
    """
    p = ax.get_position()
    head = p.y1 + dy + (SUB_GAP if sub else 0.0)
    fig.text(p.x0 + dx, head, letter, fontsize=8, fontweight="bold", va="bottom")
    fig.text(p.x0 + dx + 0.022, head, title, fontsize=7.0, fontweight="bold", va="bottom")
    if sub:
        fig.text(p.x0 + dx + 0.022, p.y1 + dy, sub, fontsize=6.4,
                 color=C["muted"], va="bottom")


from qa_layout import audit as _audit
from qa_layout import collisions as _coll
from qa_layout import nmi_compliance as _nmi
from qa_layout import boxfit as _boxfit
from qa_layout import boxbounds as _bnds
PROBLEMS = {}


def save(fig, stem, ed=False):
    PROBLEMS[stem] = (_audit(fig, stem) + _coll(fig, stem) + _nmi(fig, stem)
                      + _boxfit(fig, stem) + _bnds(fig, stem))   # real font metrics
    b = OUT / stem
    for e in (".pdf", ".svg", ".eps", ".png"):
        # PDF/SVG/EPS remain vector for text and line art, but any embedded
        # molecular render must also be sampled at publication resolution.
        # Without an explicit dpi, matplotlib used the 100-dpi figure default.
        dpi = 300 if e == ".png" or (ed and e == ".eps") else 600
        fig.savefig(b.with_suffix(e), dpi=dpi)
    # TIFF export is deliberately separated from plotting. Pillow's TIFF-LZW
    # backend crashes the Windows process for this canvas; the publication
    # masters are the vector PDF/SVG files and the 300-dpi PNG is the raster
    # conversion source.
    plt.close(fig)
    print(f"  wrote {stem}")


def dump(name, rows):
    if not rows:
        return
    with (OUT / f"{name}_source_data.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)


TEMPORAL = {"dir_predict_r2_absdiff", "mfpt_logw1", "tacf_w1", "timescale_logcorr",
            "timescale_logw1", "transition_matrix_l1", "vamp2_reldiff"}
PASS, NONINF = {"MODEL-OK"}, {"NA", "SATURATED", None}


def per_protein(m):
    v8_reports = {
        "classical_md": ROOT / "audits/baselines_v8_native_final/classical_md_report.json",
        "tica_ou": ROOT / "audits/baselines_v8_native_final/tica_ou_report.json",
        "msm_generative": ROOT / "audits/baselines_v8_native_final/msm_generative_report.json",
        "iid_equilibrium": ROOT / "audits/baselines_v8_native_final/iid_equilibrium_report.json",
        "bioemu": ROOT / "audits/bioemu_v8_pair_report.json",
        "p2dflow": ROOT / "audits/p2dflow_v8_pair_report.json",
        "str2str": ROOT / "audits/str2str_v8_pair_report.json",
        "confrover": ROOT / "audits/confrover_v8_physical_pair_report.json",
        "mdgen": ROOT / "audits/mdgen_v8_physical_pair_report.json",
        "marsfm": ROOT / "audits/marsfm_v8_physical_pair_report.json",
        "protdyn_dynamics": ROOT / "audits/protdyn_v8_physical_pair_report.json",
        "biokinema": ROOT / "audits/biokinema_v8_physical_pair_report.json",
    }
    if m in v8_reports:
        return jload(v8_reports[m])["per_protein"]
    # AlphaFlow is the only retained v7 report. Its full coordinate batch is
    # unavailable, so v8 carries Layer 2 only and does not report corrected L4.
    if m == "alphaflow":
        return jload(ROOT / "figure1_frozen_v7_candidate/alphaflow_report.json")[
            "per_protein"
        ]
    raise KeyError(f"no v8 report registered for {m}")


def realdyn(rows, thresh=0.5, keep=None):
    p = n = 0
    for r in rows:
        if keep is not None and r.get("name") not in keep:
            continue
        mt = r.get("metrics", {})
        inf = [mt[k]["verdict"] for k in TEMPORAL
               if k in mt and mt[k].get("verdict") not in NONINF]
        if not inf:
            continue
        n += 1
        ok = sum(v in PASS for v in inf) / len(inf) >= thresh
        p += int(ok and r.get("l4_validity", {}).get("status") == "VALID")
    return p / n if n else math.nan


def thirds(seq):
    n = len(seq); k = n // 3
    return [seq[:k], seq[k:2 * k], seq[2 * k:]]


def wilson(k, n, z=1.959963984540054):
    if n == 0:
        return math.nan, math.nan
    p = k / n
    den = 1 + z * z / n
    c = (p + z * z / (2 * n)) / den
    h = z * math.sqrt((p * (1 - p) + z * z / (4 * n)) / n) / den
    return max(0.0, c - h), min(1.0, c + h)


# ═══════════════════════════════ FIG 1 ═══════════════════════════════════════
def fig1():
    """The protocol schematic.

    Three things this figure has to get right, because the earlier versions got them wrong and
    the code is the arbiter (dynbench/protocol.py, dynbench/validity.py):

      1. The task contract is two-sided. An unordered ensemble is NOT simply "not scored on
         kinetics" -- it is still scored on Layers 1, 2 and 4; only Layer 3 and realdyn are
         not-applicable-by-task.
      2. There is NO universal floor-to-oracle ruler. protocol.py assigns anchors per metric
         CLASS: equilibrium metrics are bracketed by a static structure and an i.i.d.
         equilibrium resample; most kinetic metrics by a time-shuffled surrogate and a per-mode
         OU oracle; transition/MFPT metrics by a time-shuffled surrogate and a HELD-OUT REAL
         REPLICATE, because a single-basin OU cannot represent multi-state transitions.
      3. Radius of gyration is a QC diagnostic and a submission-writer guard. It is not a
         Layer-4 metric.

    It also has to show the verdict classes themselves -- MODEL-OK / MODEL-LIMITED /
    MODEL-FAILS plus the two exclusions, SATURATED and DATA-LIMITED -- because turning a bare
    number into a classified verdict is the paper's first claimed contribution.
    """
    fig = plt.figure(figsize=(W2 * MM, 158 * MM))
    gs = fig.add_gridspec(3, 2, height_ratios=[1.00, 1.32, 0.62],
                          width_ratios=[1.02, 1.0], hspace=0.10, wspace=0.06,
                          left=0.010, right=0.992, top=0.965, bottom=0.012)
    axa = fig.add_subplot(gs[0, 0]); axb = fig.add_subplot(gs[0, 1])
    axc = fig.add_subplot(gs[1, :]); axd = fig.add_subplot(gs[2, :])
    for ax in (axa, axb, axc, axd):
        ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")

    def chip(ax, x, y, w, h, fc, ec, lw=1.0, r=0.02, ls="-", z=2):
        ax.add_patch(FancyBboxPatch((x, y), w, h,
                                    boxstyle=f"round,pad=0,rounding_size={r}",
                                    fc=fc, ec=ec, lw=lw, ls=ls, zorder=z, mutation_aspect=0.42))

    def arrow(ax, p0, p1, color, lw=1.1, ms=7, z=3, ls="-"):
        ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle="-|>", mutation_scale=ms, lw=lw, ls=ls,
                                     color=color, shrinkA=0, shrinkB=0, zorder=z))

    def head(ax, letter, title, x=0.004):
        ax.text(x, 1.035, letter, fontsize=8, fontweight="bold", va="bottom", clip_on=False)
        ax.text(x + 0.030, 1.035, title, fontsize=7.0, fontweight="bold", va="bottom",
                clip_on=False)

    # ── small vector glyphs ───────────────────────────────────────────────────
    # The schematic has to *look* like protein dynamics, not like a flow chart of nouns. These
    # are native vectors (no raster, no generative art) and are decorative only: every number in
    # this paper lives in Figs 2-4.
    #
    # The panels are wide and short, so one unit of x is NOT one unit of y. Every glyph gets the
    # axes' aspect ratio and squeezes its x extent by it; without that a circle prints as a flat
    # ellipse and a Ca trace prints as a row of specks.
    def _ar(ax):
        bb = ax.get_window_extent(fig.canvas.get_renderer())
        return bb.height / bb.width

    def g_chain(ax, cx, cy, s, col, seed=0, n=6, lw=0.9):
        """A short Ca trace: the 'one conformation' glyph."""
        a = _ar(ax)
        r = np.random.default_rng(seed)
        x = np.cumsum(r.normal(0, 1.0, n)); y = np.cumsum(r.normal(0, 1.0, n))
        x = (x - x.mean()) / (np.abs(x).max() + 1e-9) * s * a * 1.15 + cx
        y = (y - y.mean()) / (np.abs(y).max() + 1e-9) * s * 1.05 + cy
        ax.plot(x, y, "-", lw=lw, color=col, zorder=4, solid_capstyle="round")
        ax.plot(x, y, "o", ms=2.6, color=col, mec="white", mew=0.4, zorder=5)

    def g_traj(ax, x0, cy, w, s, col, n_frames=4, label="time"):
        """Chains along a time arrow: the 'ordered trajectory' glyph."""
        xs = np.linspace(x0, x0 + w, n_frames)
        for k, cx in enumerate(xs):
            g_chain(ax, cx, cy, s, col, seed=20 + k, n=5)
        ax.annotate("", (x0 + w + 0.035, cy - s * 1.5), (x0 - 0.030, cy - s * 1.5),
                    arrowprops=dict(arrowstyle="-|>", lw=0.8, color=C["muted"],
                                    shrinkA=0, shrinkB=0), zorder=3)
        ax.text(x0 + w / 2, cy - s * 1.95, label, ha="center", va="top", fontsize=5.6,
                color=C["muted"], style="italic")

    def g_cloud(ax, x0, cy, w, s, col, n_frames=4, label="no time axis"):
        """The same chains with no time axis: the 'unordered ensemble' glyph.

        The caption sits under the glyph's own left half; centred, it ran straight into the
        'realdyn = NA' text to its right and the two read as one sentence.
        """
        xs = np.linspace(x0, x0 + w, n_frames)
        for k, cx in enumerate(xs):
            g_chain(ax, cx, cy + (0.020 if k % 2 else -0.020), s, col, seed=40 + k, n=5)
        ax.text(x0 + w * 0.42, cy - s * 1.95, label, ha="center", va="top", fontsize=5.6,
                color=C["muted"], style="italic")

    def g_fes(ax, cx, cy, s, col):
        """Nested contours: the free-energy-surface / ensemble glyph."""
        a = _ar(ax)
        th = np.linspace(0, 2 * np.pi, 120)
        for k, f in enumerate((1.0, 0.66, 0.34)):
            wob = 1 + 0.18 * np.sin(3 * th + 0.7 * k)
            ax.plot(cx + s * a * 1.5 * f * np.cos(th) * wob,
                    cy + s * 1.15 * f * np.sin(th) * wob,
                    "-", lw=0.8, color=col, alpha=0.40 + 0.28 * k, zorder=4)

    def g_states(ax, cx, cy, s, col):
        """A three-state graph with rate arrows: the kinetics glyph."""
        a = _ar(ax)
        pts = [(cx - s * a * 1.5, cy + s * 0.62), (cx + s * a * 1.5, cy + s * 0.62),
               (cx, cy - s * 1.00)]
        for (px, py) in pts:
            ax.add_patch(Ellipse((px, py), width=s * a * 0.95, height=s * 0.72,
                                 fc="white", ec=col, lw=0.9, zorder=5))
        for i, j in ((0, 1), (1, 2), (2, 0)):
            ax.add_patch(FancyArrowPatch(pts[i], pts[j], arrowstyle="-|>", mutation_scale=5,
                                         lw=0.8, color=col, shrinkA=5.0, shrinkB=5.0,
                                         connectionstyle="arc3,rad=0.28", zorder=4))

    def g_valid(ax, cx, cy, s, col):
        """A clash and a broken bond: the physical-validity glyph."""
        a = _ar(ax)
        yb = cy + s * 0.45
        xs = np.array([-1.6, -1.0, -0.4]) * s * a + cx
        ax.plot(xs, [yb, yb + s * 0.30, yb], "-", lw=0.9, color=col, zorder=4)
        ax.plot(xs, [yb, yb + s * 0.30, yb], "o", ms=2.8, color=col, mec="white", mew=0.4,
                zorder=5)
        ax.plot([cx - s * a * 0.95], [yb + s * 0.62], "o", ms=2.8, color=C["floor"],
                mec="white", mew=0.4, zorder=6)
        ax.text(cx - s * a * 0.55, yb + s * 0.72, "clash", fontsize=5.6, color=C["floor"],
                va="center")
        xs2 = np.array([0.55, 1.15]) * s * a + cx
        ax.plot(xs2, [yb, yb], ":", lw=1.0, color=C["floor"], zorder=4)
        ax.plot([xs2[0], xs2[1]], [yb, yb], "o", ms=2.8, color=col, mec="white", mew=0.4,
                zorder=5)
        ax.text(cx + s * a * 0.85, yb - s * 0.55, "broken\nbond", fontsize=5.6,
                color=C["floor"], ha="center", va="top", linespacing=1.15)

    # ── a  Input and task contract ───────────────────────────────────────────
    head(axa, "a", "Input and task contract")

    chip(axa, 0.010, 0.640, 0.300, 0.310, "#F7F9FC", C["l2e"], lw=1.0)
    axa.text(0.160, 0.885, "Submission", ha="center", fontsize=6.6, fontweight="bold")
    axa.text(0.160, 0.800, "Cα coordinates\n(T, L, 3)", ha="center", va="center", fontsize=5.9,
             linespacing=1.25)
    axa.text(0.160, 0.690, "ordered = true / false", ha="center", fontsize=5.9,
             color=C["l2e"], fontweight="bold")

    chip(axa, 0.010, 0.230, 0.300, 0.300, "#F5FAF8", C["l3e"], lw=1.0)
    axa.text(0.160, 0.484, "Reference MD", ha="center", fontsize=6.6, fontweight="bold")
    # three independent replicates, drawn rather than asserted: two are fitted, one is held out
    # and becomes the oracle row on the leaderboard
    for k in range(3):
        yy = 0.398 - k * 0.053
        g_chain(axa, 0.055, yy, 0.019, C["l3e"], seed=61 + k, n=4, lw=0.7)
        axa.text(0.095, yy, f"rep {k + 1}", va="center", fontsize=5.6, color=C["ink"])
        if k == 2:
            axa.text(0.155, yy, "→ held out", va="center", fontsize=5.6, color=C["oracle"],
                     fontweight="bold")

    # the two task branches — an ensemble is still scored on L1, L2 and L4
    chip(axa, 0.375, 0.635, 0.615, 0.315, "white", C["guide"], lw=0.9)
    axa.text(0.398, 0.895, "ordered = true", fontsize=6.2, fontweight="bold", color=C["l3e"])
    g_traj(axa, 0.405, 0.775, 0.245, 0.030, C["l3e"])
    axa.text(0.735, 0.815, "Layers 1 + 2 + 3 + 4", fontsize=6.2, ha="center")
    axa.text(0.735, 0.720, "→ kinetic pass", fontsize=6.2, ha="center", fontweight="bold",
             color=C["oracle"])

    chip(axa, 0.375, 0.245, 0.615, 0.315, "white", C["guide"], lw=0.9)
    axa.text(0.398, 0.505, "ordered = false", fontsize=6.2, fontweight="bold", color=C["l2e"])
    g_cloud(axa, 0.405, 0.385, 0.245, 0.030, C["l2e"])
    axa.text(0.735, 0.425, "Layers 1 + 2 + 4", fontsize=6.2, ha="center")
    axa.text(0.735, 0.352, "(Layer 4 still runs)", fontsize=5.6, ha="center", color=C["muted"])
    axa.text(0.735, 0.278, "→ Layer 3, kinetic pass = NA", fontsize=6.2, ha="center",
             fontweight="bold", color=C["floor"])

    arrow(axa, (0.316, 0.790), (0.368, 0.790), C["ink"], lw=1.2, ms=8)
    arrow(axa, (0.316, 0.400), (0.368, 0.400), C["ink"], lw=1.2, ms=8)

    axa.text(0.010, 0.130, "optional modalities", fontsize=5.9, fontweight="bold",
             color=C["muted"])
    axa.text(0.010, 0.055, "backbone atoms → Ramachandran guardrail        "
                           "a time axis → drift guardrail", fontsize=5.9)

    # ── b  Four layers ───────────────────────────────────────────────────────
    head(axb, "b", "Four evaluation layers")

    # x0 + 4*w + 3*gap must stay inside the axes: the previous layout came to 1.002 and the
    # Layer-4 chip's right border was clipped clean off.
    LY = [("L1", "Frame", "single-frame\nrealism\n(a saturated foil)", C["l1f"], C["l1e"], "",
           "chain"),
          ("L2", "Ensemble", "free-energy\nsurface, contacts,\ndisplacement", C["l2f"], C["l2e"],
           "", "fes"),
          ("L3", "Kinetics", "autocorrelation,\nVAMP, timescales,\ntransitions", C["l3f"],
           C["l3e"], "ordered\nsubmissions only", "states"),
          ("L4", "Validity", "clash, bond,\nRamachandran, drift,\nRMSF spread", C["l4f"],
           C["l4e"], "runs on all\nsubmissions", "valid")]
    x0, w_, gap = 0.004, 0.2335, 0.0186
    assert x0 + 4 * w_ + 3 * gap <= 1.0
    for i, (tag, nm, body, fc, ec, note, glyph) in enumerate(LY):
        x = x0 + i * (w_ + gap)
        chip(axb, x, 0.290, w_, 0.650, fc, ec, lw=1.1)
        cx = x + w_ / 2
        axb.text(cx, 0.872, tag, ha="center", fontsize=7.0, fontweight="bold", color=ec)
        axb.text(cx, 0.795, nm, ha="center", fontsize=6.2, fontweight="bold")
        {"chain": lambda: g_chain(axb, cx, 0.665, 0.030, ec, seed=11, n=6),
         "fes": lambda: g_fes(axb, cx, 0.665, 0.036, ec),
         "states": lambda: g_states(axb, cx, 0.672, 0.052, ec),
         "valid": lambda: g_valid(axb, cx, 0.670, 0.048, ec)}[glyph]()
        axb.text(cx, 0.480, body, ha="center", va="center", fontsize=5.6, linespacing=1.30)
        if note:
            axb.text(cx, 0.355, note, ha="center", va="center", fontsize=5.6, color=ec,
                     fontweight="bold", linespacing=1.2)
        if i < 3:
            arrow(axb, (x + w_ + 0.0015, 0.600), (x + w_ + gap - 0.0015, 0.600), C["ink"],
                  lw=0.9, ms=6)

    chip(axb, 0.060, 0.020, 0.880, 0.222, "#FBF7F7", C["floor"], lw=0.9, ls=(0, (2.6, 1.8)))
    axb.text(0.500, 0.178, "Radius of gyration is a QC diagnostic, not a Layer-4 metric",
             ha="center", fontsize=6.0, fontweight="bold", color=C["floor"])
    axb.text(0.500, 0.085, "it flags collapse and blow-up symmetrically for QC,\n"
                           "but it never enters the verdict",
             ha="center", va="center", fontsize=5.6, color=C["muted"], linespacing=1.25)

    # ── c  Metric-specific calibration (the hero) ────────────────────────────
    head(axc, "c", "Calibration is metric-specific: there is no universal floor-to-oracle ruler")

    RX0, RX1 = 0.205, 0.585                      # the rulers
    RULERS = [
        (0.800, "Equilibrium metrics", "L1, L2",
         "static\nstructure", "i.i.d. equilibrium\nresample", C["l2e"], "^"),
        (0.520, "Kinetic metrics", "most of L3",
         "time-shuffled\nsurrogate", "per-mode\nOU reference", C["ou"], "^"),
        (0.240, "Transition / MFPT", "L3",
         "time-shuffled\nsurrogate", "held-out real\nreplicate", C["oracle"], "o"),
    ]
    for y, name, layer, tlab, olab, ocol, omk in RULERS:
        axc.plot([RX0, RX1], [y, y], lw=1.3, color=C["ink"], zorder=2, solid_capstyle="butt")
        axc.plot([RX0], [y], "o", ms=6.0, color=C["floor"], zorder=4)          # T
        axc.plot([RX1], [y], "s", ms=5.6, color="#8A9096", zorder=4)           # S
        ox = RX0 + 0.72 * (RX1 - RX0)
        axc.plot([ox], [y], omk, ms=6.2, color=ocol, mec="white", mew=0.6, zorder=5)   # O
        axc.text(0.012, y + 0.006, name, ha="left", va="center", fontsize=6.2,
                 fontweight="bold")
        axc.text(0.012, y - 0.058, layer, ha="left", va="center", fontsize=5.6,
                 color=C["muted"])
        axc.text(RX0, y - 0.075, tlab, ha="center", va="top", fontsize=5.6, color=C["floor"],
                 linespacing=1.2)
        axc.text(ox, y + 0.062, olab, ha="center", va="bottom", fontsize=5.6, color=ocol,
                 fontweight="bold", linespacing=1.2)
    axc.text(RX1 + 0.012, RULERS[0][0] + 0.075, "replicate\nnoise floor", ha="center",
             va="bottom", fontsize=5.6, color="#6E7378", linespacing=1.2)
    axc.text((RX0 + RX1) / 2, 0.085, "trivial surrogate  →  class-specific reference  →  replicate "
                                     "noise floor", ha="center", fontsize=5.8,
             color=C["muted"], style="italic")

    # verdict bands + the two exclusions
    VX0, VX1, vy = 0.660, 0.985, 0.640
    ou_pos, ok_pos, fail_pos = 0.72, 0.6 * 0.72, 0.15
    axc.text(VX0, 0.880, "The model's verdict is read against that reference",
             fontsize=6.2, fontweight="bold")
    bands = [(0.00, fail_pos, "#F6DEDD", C["floor"], "MODEL-\nFAILS"),
             (fail_pos, ok_pos, "#ECEDEE", "#6E7378", "MODEL-\nLIMITED"),
             (ok_pos, 1.00, "#DDE7F2", C["oracle"], "MODEL-OK")]
    sp = VX1 - VX0
    for f0, f1, fc, tc, lab in bands:
        a, b = VX0 + f0 * sp, VX0 + f1 * sp
        axc.add_patch(Rectangle((a, vy - 0.090), b - a, 0.180, fc=fc, ec="none", zorder=1))
        axc.text((a + b) / 2, vy, lab, ha="center", va="center", fontsize=5.6, color=tc,
                 fontweight="bold", zorder=3, linespacing=1.2)
    axc.plot([VX0, VX1], [vy + 0.105, vy + 0.105], lw=1.1, color=C["ink"], zorder=2)
    axc.plot([VX0 + ou_pos * sp], [vy + 0.105], "^", ms=5.6, color=C["ou"], mec="white",
             mew=0.5, zorder=4)
    axc.text(VX0 + ou_pos * sp, vy + 0.145, "reference", ha="center", va="bottom", fontsize=5.6,
             color=C["ou"], fontweight="bold")
    axc.text(VX0, vy - 0.130, "MODEL-OK: model closure ≥ 60% of reference closure",
             fontsize=5.6, color=C["muted"])

    for i, (ttl, sub) in enumerate([
            ("SATURATED: excluded", "the trivial surrogate already reaches the noise floor:\n"
                                     "there is nothing on this metric to detect"),
            ("DATA-LIMITED: non-pass", "the class-specific reference does not close the gap:\n"
                                        "signal unresolved under this sampling")]):
        yy = 0.330 - i * 0.185
        axc.plot([VX0, VX0 + 0.030], [yy + 0.030, yy + 0.030], lw=1.1, color="#8A9096", zorder=1)
        axc.plot([VX0 + 0.006], [yy + 0.030], "o", ms=4.6, color=C["floor"], zorder=3)
        axc.plot([VX0 + 0.024], [yy + 0.030], "s", ms=4.2, color="#8A9096", zorder=3)
        axc.text(VX0 + 0.045, yy + 0.030, ttl, va="center", fontsize=5.8, fontweight="bold",
                 color=C["muted"])
        axc.text(VX0 + 0.045, yy - 0.045, sub, va="center", fontsize=5.6, color=C["muted"],
                 linespacing=1.2)

    # ── d  Headline verdict ─────────────────────────────────────────────────
    head(axd, "d", "Headline verdict")

    chip(axd, 0.030, 0.300, 0.260, 0.420, "white", C["l3e"], lw=1.1)
    axd.text(0.160, 0.510, "majority of informative\nLayer-3 metrics pass", ha="center",
             va="center", fontsize=6.0, linespacing=1.3)
    axd.text(0.322, 0.510, "AND", ha="center", va="center", fontsize=6.4, fontweight="bold")
    chip(axd, 0.355, 0.300, 0.230, 0.420, "white", C["l4e"], lw=1.1)
    axd.text(0.470, 0.510, "Layer-4 status\n= VALID", ha="center", va="center", fontsize=6.0,
             linespacing=1.3)
    arrow(axd, (0.592, 0.510), (0.655, 0.510), C["oracle"], lw=1.4, ms=9)
    chip(axd, 0.665, 0.310, 0.215, 0.400, "white", C["oracle"], lw=1.4)
    axd.text(0.772, 0.510, "kinetic pass", ha="center", va="center", fontsize=7.0,
             fontweight="bold", color=C["oracle"])
    axd.text(0.772, 0.215, "a gated kinetic pass rate,\nnot an ensemble score", ha="center",
             va="center", fontsize=5.6, color=C["muted"], linespacing=1.25, style="italic")
    axd.text(0.160, 0.190, "ordered = true", ha="center", fontsize=5.9, fontweight="bold",
             color=C["l3e"])
    axd.text(0.925, 0.510, "ensemble:\nNA by task", ha="center", va="center", fontsize=5.9,
             fontweight="bold", color=C["floor"], linespacing=1.25)

    save(fig, "fig1_protocol")


# ═══════════════════════════════ FIG 2 ═══════════════════════════════════════
def fig2():
    fig = plt.figure(figsize=(W2 * MM, 138 * MM))
    outer = fig.add_gridspec(1, 2, width_ratios=[56, 44], wspace=0.26,
                             left=0.075, right=0.975, top=0.855, bottom=0.075)
    left = outer[0, 0].subgridspec(2, 1, height_ratios=[80, 20], hspace=0.42)
    axa = fig.add_subplot(left[0, 0])
    axr = fig.add_subplot(left[1, 0])           # ensemble-only rail: its OWN axis

    axa.plot([0, 1.02], [0, 1.02], ls=(0, (5, 3)), lw=0.7, color="#C9CDD1", zorder=0)

    # Only contracts with an adequate empirical oracle-floor range enter the
    # realdyn plane. Coarse-contract rows remain visible in panel b as L3/L4
    # diagnostics, but are not plotted as comparable realdyn estimates.
    kin = ["classical_md", "tica_ou", "msm_generative", "confrover",
           "mdgen", "iid_equilibrium"]
    # The reference drew OU/MSM on the diagonal, leaving the right half empty. At their TRUE
    # coordinates they occupy it, so labels are pinned in DATA coordinates to the corridors
    # that are actually free, with a hairline leader back to the marker.
    LBL = {"classical_md":   (0.58, 1.045, "left"),
           "tica_ou":        (0.52, 0.505, "left"),
           "msm_generative": (0.62, 0.125, "left"),
           "confrover":      (0.16, 0.315, "left"),
           "mdgen":          (0.28, 0.095, "left"),
           "iid_equilibrium": (1.030, 0.045, "left")}
    rows = []
    for m in kin:
        lab, col, mk, ms = ROLE[m]
        l2, l2lo, l2hi = ci(m, "L2")
        rd, rdlo, rdhi = ci(m, "realdyn")
        axa.errorbar([l2], [rd], xerr=[[l2 - l2lo], [l2hi - l2]],
                     yerr=[[rd - rdlo], [rdhi - rd]], fmt="none",
                     ecolor=col, elinewidth=0.9, capsize=0, zorder=2)
        axa.plot([l2], [rd], mk, ms=ms, color=col, mec="white", mew=0.6, zorder=4)
        tx, ty, ha = LBL[m]
        axa.plot([l2, tx + (0.012 if ha == "left" else -0.012)], [rd, ty], lw=0.5,
                 color=col, zorder=3)
        # All model names are black. Role is carried by the marker (shape + colour), which is
        # also what survives greyscale; colouring the text as well made the light roles (MDGen
        # grey, MSM teal) hard to read at 6.6 pt and bought no information.
        tcol = C["ink"]
        # a white halo, so the realdyn = L2 guide line cannot strike through the text
        axa.text(tx, ty, f"{lab}\n({l2:.2f}, {rd:.2f})", ha=ha, va="center", fontsize=6.6,
                 color=tcol, fontweight="bold", linespacing=1.35, zorder=5,
                 bbox=dict(fc="white", ec="none", alpha=0.88, pad=1.0))
        rows.append({"model": m, "contract_status": "resolved",
                     "L2": l2, "L2_lo": l2lo, "L2_hi": l2hi,
                     "realdyn": rd, "realdyn_lo": rdlo, "realdyn_hi": rdhi})

    # The gap arrow belongs at the i.i.d. floor's own L2 (0.99). Its top is a visual
    # ensemble-score reference, not an observed dynamical-fidelity point.
    xb = 0.993
    axa.add_patch(FancyArrowPatch((xb, 0.0), (xb, xb), arrowstyle="<|-|>",
                                  mutation_scale=9, lw=1.3, color=C["floor"], zorder=5,
                                  shrinkA=0, shrinkB=0))
    # Labels stay to the right because the corridor left of the arrow is occupied by OU/MSM.
    for yy, tx in ((0.80, "ensemble score 0.99"), (0.52, "gap 0.99"),
             (0.24, "kinetic pass 0.00")):
        axa.text(xb + 0.030, yy, tx, ha="left", va="center", fontsize=6.8,
                 fontweight="bold", color=C["floor"], zorder=6, linespacing=1.25)

    axa.set_xlim(-0.05, 1.30); axa.set_ylim(-0.10, 1.12)
    axa.set_xticks(np.arange(0, 1.01, 0.2)); axa.set_yticks(np.arange(0, 1.01, 0.2))
    axa.set_xlabel("Ensemble fidelity (L2)", fontweight="bold")
    axa.set_ylabel("Post-gate kinetic pass rate", fontweight="bold")

    # ── the ensemble-only rail: a real axis, with its own ticks and header
    ens = ["str2str", "bioemu", "alphaflow", "p2dflow"]
    axr.set_xlim(-0.05, 1.30); axr.set_ylim(0, 1)
    # No scale ticks on the rail. Every OTHER mark on this rail is a model, so an unlabelled
    # tick at 0.2/0.4/... reads as a model whose name was dropped. The four models print their
    # own L2 value, and the rail shares the panel-a x-axis it sits under.
    axr.set_xticks([])
    axr.set_yticks([])
    for s in ("left", "right", "top"):
        axr.spines[s].set_visible(False)
    axr.spines["bottom"].set_position(("axes", 0.30))
    axr.spines["bottom"].set_color("#8A9098")
    axr.tick_params(axis="x", colors=C["ink"], length=2.4, width=0.8)
    axr.text(0.5, 1.16, "ensemble-only models (L2 only; kinetic pass = NA)", ha="center",
             va="bottom", fontsize=6.4, color=C["ink"], transform=axr.transAxes)
    # two staggered rows + leaders: AlphaFlow (0.64) and P2DFlow (0.68) are only 0.04 apart,
    # so no horizontal offset can separate labels that are ~0.18 wide.
    rail = {"str2str": (0.22, 0.30), "bioemu": (0.48, 0.30),
            "alphaflow": (0.58, 0.72), "p2dflow": (0.86, 0.72)}
    for m in ens:
        lab, col, mk, ms = ROLE[m]
        l2, lo, hi = ci(m, "L2")
        tx, ty = rail[m]
        axr.plot([l2], [0.30], "|", ms=7, color=C["ink"], zorder=3,
                 transform=axr.get_xaxis_transform())
        if ty > 0.5:                       # upper row: leader from the tick to the label
            axr.plot([l2, tx], [0.36, ty - 0.13], lw=0.5, color="#9AA0A6", zorder=1)
            va = "bottom"
        else:                              # lower row: label sits under its own tick
            tx, va = l2, "top"
            ty = 0.24
        # coverage differs: P2DFlow only runs on the 65 proteins <= 450 residues. Without n
        # on the rail, 0.68 next to 0.64 reads as an ordinal win that we explicitly disclaim.
        axr.text(tx, ty, f"{lab}\n({l2:.2f}, n = {ENS_N[m]})", ha="center", va=va, fontsize=6.2,
                 color=C["ink"], linespacing=1.25)
        rows.append({"model": m, "contract_status": "NA by task",
                     "L2": l2, "L2_lo": lo, "L2_hi": hi,
                     "realdyn": "", "realdyn_lo": "", "realdyn_hi": ""})
    dump("fig2a", rows)

    plabel(fig, axa, "a", "Resolved contracts: L2 vs kinetic pass", dx=-0.062, dy=0.032)

    # ── b  gate decomposition ──
    right = outer[0, 1].subgridspec(5, 1, hspace=0.72)
    # pre-gate marker uses L3_temporal, the exact statistic realdyn gates on (class B
    # minus the order-invariant anm_disp_w1), so panel b never plots one L3 while the
    # gate consumes another
    stages = [("L3_temporal", "native-task L3\npre-gate", C["ou"], "s", "white"),
              ("L4_valid", "L4\nvalid", C["confrover"], "D", "white"),
            ("realdyn", "kinetic pass\n(if resolved)", C["ink"], "o", C["ink"])]
    rows_b, axes_b = [], []
    gate_models = ["confrover", "mdgen", "biokinema", "protdyn_dynamics", "marsfm"]
    contract_status = {
        "confrover": ("1 ns", "resolved"),
        "mdgen": ("1 ns", "resolved"),
        "biokinema": ("10 ns", "range-limited"),
        "protdyn_dynamics": ("10 ns", "range-limited"),
        "marsfm": ("~50 ns", "support-limited"),
    }
    for i, m in enumerate(gate_models):
        ax = fig.add_subplot(right[i, 0])
        axes_b.append(ax)
        for j, (key, _, col, mk, fc) in enumerate(stages):
            p, lo, hi = ci(m, key)
            interval, status = contract_status[m]
            rows_b.append({"model": m, "contract_interval": interval,
                           "contract_status": status, "stage": key,
                           "point_raw": p, "lo_raw": lo, "hi_raw": hi,
                           "formally_reported": status == "resolved" or key != "realdyn"})
            if key == "realdyn" and status != "resolved":
                ax.text(j, 0.055, "NR", ha="center", va="bottom", fontsize=7.2,
                        fontweight="bold", color=C["muted"], zorder=5)
                continue
            ax.errorbar([j], [p], yerr=[[p - lo], [hi - p]], fmt="none",
                        ecolor=col, elinewidth=1.0, capsize=1.6,
                        capthick=0.9, zorder=3)
            ax.plot([j], [p], mk, ms=6.5, mfc=fc, mec=col, mew=1.4,
                    zorder=4)
            if p >= 0.75:
                xytext, ha, va = (0, -13), "center", "top"
            elif p >= 0.55:
                xytext, ha, va = (10, 0), "left", "center"
            else:
                xytext, ha, va = (0, 10), "center", "bottom"
            ax.annotate(f"{p:.2f}", (j, p), xytext=xytext,
                        textcoords="offset points", ha=ha, va=va,
                        fontsize=6.6, fontweight="bold", color=C["ink"])
        ax.axhline(0, lw=0.7, ls=(0, (2, 2)), color="#C9CDD1", zorder=0)
        nlab = (
            "(n = 73)" if m == "confrover"
            else "(n = 74)" if m == "protdyn_dynamics"
            else "(n = 81)" if m == "biokinema"
            else ""
        )
        ax.text(0.02, 1.055, ROLE[m][0], transform=ax.transAxes,
                fontsize=7.0, fontweight="bold", va="bottom", clip_on=False)
        interval, status = contract_status[m]
        right_label = f"{interval}; {status}" + (f"; {nlab}" if nlab else "")
        ax.text(0.99, 1.055, right_label, transform=ax.transAxes, fontsize=6.1,
                ha="right", va="bottom", color=C["muted"], clip_on=False)
        ax.set_xlim(-0.42, 2.42)
        # BioKinema's L4 marker is exactly 1.00. Give this row its own extra
        # headroom so the diamond and error-bar cap remain intact after the
        # plate is reduced to manuscript size; preserve the other rows' scale.
        ax.set_ylim(-0.32, 1.28 if m == "biokinema" else 1.16)
        ax.set_yticks([0.0, 0.3, 0.6])
        ax.set_xticks([0, 1, 2])
        ax.set_xticklabels(
            [s[1] for s in stages] if i == len(gate_models) - 1 else [],
            fontsize=6.4, linespacing=1.25,
        )
        if m == "marsfm":
            for spine in ("left", "bottom"):
                ax.spines[spine].set_visible(False)
            ax.add_patch(Rectangle((0.006, 0.025), 0.988, 0.950,
                                   transform=ax.transAxes, fill=False,
                                   ec=C["floor"], lw=1.2, zorder=6,
                                   clip_on=False))
    dump("fig2b", rows_b)

    plabel(fig, axes_b[0], "b", "Temporal and geometric diagnosis by contract",
           dx=-0.045, dy=0.032)
    fig.legend(handles=[Line2D([0], [0], marker=mk, ms=6.0, mfc=fc, mec=col, mew=1.3,
                               ls="none", label=lab.replace("\n", " "))
                        for _, lab, col, mk, fc in stages],
               loc="upper right", bbox_to_anchor=(0.975, 0.995), ncol=3,
               handletextpad=0.35, columnspacing=1.2)
    save(fig, "fig2_dissociation_and_gate")


# ═══════════════════════════════ FIG 3 ═══════════════════════════════════════
def board(p):
    d = jload(p)
    return d["board"] if "board" in d else d


def fig3():
    fig5_peptide, fig5_protein = figure5_temporal_sources()
    pep = [("Timewarp AD", "Timewarp alanine dipeptide"),
           ("MDshare AD", "MDshare alanine dipeptide"),
           ("WLALL pentapeptide", "MDshare WLALL pentapeptide")]
    pro = [("ATLAS-82", "ATLAS-82"),
           ("mdCATH-82", "mdCATH-82"),
           ("PTM-85", "PTM-85")]
    order = ["classical_md", "tica_ou", "msm_generative", "iid_equilibrium"]

    # Grouped-ROW dot plot (skill Pattern 11, rotated): one full-width panel per group of
    # datasets instead of three ~40 mm panels squeezed side by side. The x axis now spans
    # the full 183 mm, and each dataset is a labelled block of four method rows.
    # 158 mm, not 178: at 178 the figure plus its caption overran the page box and Chrome
    # pushed the caption's tail onto a blank page.
    fig = plt.figure(figsize=(W2 * MM, 158 * MM))
    # hspace 0.32 -> 0.46: the panel headings each carry a subtitle line, and at 0.32 the
    # b heading sat on panel a's bottom row of value labels. The height stays at 158 mm.
    gs = fig.add_gridspec(3, 1, height_ratios=[1.0, 1.0, 0.62], hspace=0.46,
                          left=0.190, right=0.955, top=0.935, bottom=0.062)
    rows = []

    def grouped(ax, sets, source, xlabel, l4col=False):
        ypos, ticks, tlab = 0.0, [], []
        for gname, dataset in sets:
            ax.text(0.004, -(ypos), gname, transform=blend(ax), ha="left", va="center",
                    fontsize=7.0, fontweight="bold", color=C["ink"])
            ypos += 1.0
            for m in order:
                lab, col, mk, ms = ROLE[m]
                record = source.get((dataset, m))
                v = None if record is None else record["temporal_only_pass"]
                y = -ypos
                ticks.append(y); tlab.append(lab)
                if v is None:
                    ax.text(0.012, y, "NA", va="center", fontsize=6.6, color=col,
                            fontweight="bold")
                    rows.append({"panel": gname, "model": m, "L3_temporal": "", "L4_valid": ""})
                else:
                    ax.plot([0, v], [y, y], lw=1.1, color=col, zorder=1)
                    ax.plot([v], [y], mk, ms=ms, color=col, mec="white", mew=0.5, zorder=3)
                    ax.annotate(f"{v:.2f}", (v, y), xytext=(6, 0), textcoords="offset points",
                                va="center", fontsize=6.6, color=col, fontweight="bold")
                    rows.append({"panel": gname, "model": m, "L3_temporal": v,
                                 "L4_valid": record.get("l4_valid", "")})
                # Layer 3 read alone is misleading: the OU surrogate matches or beats the
                # oracle's Layer-3 on ATLAS and PTM, and it is Layer 4 that separates them.
                # Print the gate next to the score instead of hiding it in the caption.
                if l4col:
                    v4 = None if record is None else record.get("l4_valid")
                    if v4 is not None:
                        gated = v4 < 0.5
                        ax.text(1.205, y, f"{v4:.2f}", ha="center", va="center", fontsize=6.6,
                                color=C["floor"] if gated else C["muted"],
                                fontweight="bold" if gated else "normal")
                ypos += 1.0
            ypos += 0.7
        ax.set_yticks(ticks); ax.set_yticklabels(tlab, fontsize=6.6)
        ax.set_xlim(-0.02, 1.30 if l4col else 1.12); ax.set_ylim(-(ypos - 0.3), 0.9)
        ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
        ax.set_xlabel(xlabel, fontweight="bold")
        ax.axvline(0.5, lw=0.7, ls=(0, (3, 2)), color="#9AA0A6", zorder=0)
        ax.xaxis.grid(True, lw=0.4, color="#EDEFF1"); ax.set_axisbelow(True)
        if l4col:
            # Above the axes, not inside it: centred at y=0.55 the two-line header reached
            # y=0.91 against a ylim top of 0.9, so its descender line sat on the first
            # row's gate value. There is no headroom left inside the panel.
            ax.text(1.205, 1.012, "L4 valid\n(gate)",
                    transform=blended_transform_factory(ax.transData, ax.transAxes),
                    ha="center", va="bottom", fontsize=6.2,
                    fontweight="bold", color=C["ink"], linespacing=1.2)

    from matplotlib.transforms import blended_transform_factory

    def blend(ax):
        return blended_transform_factory(ax.transAxes, ax.transData)

    axa = fig.add_subplot(gs[0, 0])
    grouped(axa, pep, fig5_peptide, "Temporal Layer-3 pass fraction")
    axb = fig.add_subplot(gs[1, 0])
    grouped(axb, pro, fig5_protein, "Temporal Layer-3 pass fraction", l4col=True)

    plabel(fig, axa, "a", "Peptide positive controls", dx=-0.175, dy=0.020,
           sub="(heavy-atom distances; one peptide system, fraction across its informative metrics)")
    plabel(fig, axb, "b", "Independent protein datasets", dx=-0.175, dy=0.020,
           sub="(Cα observables; pooled informative protein-metric cells)")

    # ── c  specificity control ──
    axc = fig.add_subplot(gs[2, 0])
    names = [p_[0] for p_ in pro]
    ys = np.arange(len(names))[::-1]
    rows_c = []
    for y, (nm, dataset) in zip(ys, pro):
        iid = fig5_protein[(dataset, "iid_equilibrium")]
        oracle = fig5_protein[(dataset, "classical_md")]
        il2, il3, ol3 = (
            iid["l2_ensemble"], iid["temporal_only_pass"], oracle["temporal_only_pass"]
        )
        axc.plot([il3, il2], [y, y], lw=1.2, color=C["floor"], zorder=2)
        axc.plot([il2], [y], "o", ms=7, mfc="white", mec=C["floor"], mew=1.5, zorder=4)
        axc.plot([il3], [y], "v", ms=8, color=C["floor"], zorder=4)
        axc.plot([ol3], [y], "o", ms=7, color=C["oracle"], zorder=4)
        axc.annotate(f"{il2:.2f}", (il2, y), xytext=(7, 0), textcoords="offset points",
                     va="center", fontsize=6.4, color=C["floor"])
        axc.annotate(f"{ol3:.2f}", (ol3, y), xytext=(0, 9), textcoords="offset points",
                     ha="center", fontsize=6.6, color=C["oracle"], fontweight="bold")
        axc.add_patch(FancyArrowPatch((il3 + 0.20, y - 0.30), (il3 + 0.02, y - 0.30),
                                      arrowstyle="-|>", mutation_scale=7, lw=1.0,
                                      color=C["floor"], shrinkA=0, shrinkB=0, zorder=3))
        axc.text(il3 + 0.24, y - 0.34, "fails diagnostic", fontsize=6.4,
                 color=C["floor"], va="center")
        rows_c += [{"dataset": nm, "series": "iid_L2", "value": il2},
                   {"dataset": nm, "series": "iid_L3_temporal", "value": il3},
                   {"dataset": nm, "series": "oracle_L3_temporal", "value": ol3}]
    axc.set_yticks(ys); axc.set_yticklabels(names, fontsize=6.8)
    axc.set_xlim(-0.02, 1.12); axc.set_ylim(-0.70, len(names) - 0.30)
    axc.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
    axc.set_xlabel("Pass rate", fontweight="bold")
    axc.xaxis.grid(True, lw=0.4, color="#EDEFF1"); axc.set_axisbelow(True)
    axc.legend(handles=[
        Line2D([0], [0], marker="o", ms=6, mfc="white", mec=C["floor"], mew=1.4,
               ls="none", label="i.i.d. ensemble"),
        Line2D([0], [0], marker="v", ms=6.5, color=C["floor"], ls="none",
               label="i.i.d. temporal"),
        Line2D([0], [0], marker="o", ms=6, color=C["oracle"], ls="none",
               label="oracle temporal")],
        loc="lower right", bbox_to_anchor=(1.0, 1.02), ncol=3, handletextpad=0.3,
        columnspacing=1.1, fontsize=6.2, title="Score shown", title_fontsize=6.2)
    plabel(fig, axc, "c", "Specificity control: the same i.i.d. samples", dx=-0.175, dy=0.020)

    dump("fig3ab_pass_rates", rows)
    dump("fig3c_specificity", rows_c)
    save(fig, "fig3_signal_detection")


# ═══════════════════════════════ FIG 4 ═══════════════════════════════════════
def fig4():
    models = ["classical_md", "tica_ou", "msm_generative", "confrover", "iid_equilibrium"]
    SHORT = {"classical_md": "oracle", "tica_ou": "OU", "msm_generative": "MSM",
             "confrover": "ConfRover", "iid_equilibrium": "i.i.d. floor",
             "mdgen": "MDGen", "marsfm": "MarS-FM", "protdyn_dynamics": "ProTDyn",
             "biokinema": "BioKinema"}
    fig = plt.figure(figsize=(W2 * MM, 108 * MM))
    # wspace was 1.00 to make room for a gutter that held c's "full -> clean" numbers AND
    # d's group braces — two panels' annotations sharing one column, so neither read as owned.
    # Both now live inside their own panel and the gutter is gone.
    g = fig.add_gridspec(2, 2, left=0.085, right=0.895, top=0.90, bottom=0.095,
                         hspace=0.72, wspace=0.62)
    axa = fig.add_subplot(g[0, 0])
    # panel b is two axes: absolute scale + a zoomed deviation strip (a 0.012 span is invisible
    # at full scale, which is what tempted the old code into drawing fake spread)
    gb = g[0, 1].subgridspec(1, 2, width_ratios=[1.0, 0.95], wspace=0.10)
    axb = fig.add_subplot(gb[0, 0]); axb2 = fig.add_subplot(gb[0, 1])
    axc = fig.add_subplot(g[1, 0]); axd = fig.add_subplot(g[1, 1])
    pp = {m: per_protein(m) for m in models}

    # a — threshold sweep, direct BOLD labels at the line ends
    TH = [0.3, 0.4, 0.5, 0.6, 0.7]
    sweep = {m: [realdyn(pp[m], t) for t in TH] for m in models}
    # Three of the five curves end within 0.05 of each other at the 0.7 cut, so the direct
    # labels have to be pulled apart. Hand-tuned offsets were doing this and could not hold:
    # widening ConfRover away from the i.i.d. floor drove it straight into MSM. The spacing
    # is solved instead, from the real font size and axes height, so it stays correct if
    # either changes. The leader lines keep each label tied to its own curve.
    YLO, YHI, LBL_PT = -0.22, 1.08, 6.8
    ends = [sweep[m][-1] for m in models]
    notes = []
    for m, y0 in zip(models, ends):
        lab, col, mk, ms = ROLE[m]
        axa.plot(TH, sweep[m], "-", lw=1.4, color=col, zorder=2)
        axa.plot(TH, sweep[m], mk, ms=ms * 0.75, color=col, mec="white", mew=0.5, zorder=3)
        notes.append(axa.annotate(
            SHORT[m], xy=(0.705, y0), xytext=(0.722, y0), textcoords="data",
            va="center", ha="left", fontsize=LBL_PT, fontweight="bold", color=C["ink"],
            annotation_clip=False,
            arrowprops=dict(arrowstyle="-", lw=0.5, color=col, shrinkA=0, shrinkB=1)))
    axa.axvline(0.5, lw=0.7, ls=(0, (3, 2)), color="#9AA0A6", zorder=0)
    axa.set_xlim(0.275, 0.725); axa.set_ylim(YLO, YHI)

    # Three of the five curves end within 0.05 of each other at the 0.7 cut, so the labels
    # must be pulled apart. Hand-tuned offsets were doing it and could not hold: widening
    # ConfRover away from the i.i.d. floor drove it into MSM. The gap is now MEASURED from
    # the drawn glyphs rather than predicted from the point size -- a predicted gap was too
    # small and reintroduced all three collisions -- so it stays right if anything moves.
    fig.canvas.draw()
    inv = axa.transData.inverted()
    h_px = max(n.get_window_extent(fig.canvas.get_renderer()).height for n in notes)
    y_at = lambda py: inv.transform((0.0, py))[1]
    min_gap = (y_at(h_px) - y_at(0.0)) * 1.12          # measured height + 12% leading
    lab_y = list(ends)
    for k in sorted(range(len(models)), key=lambda i: ends[i])[1:]:
        below = [lab_y[i] for i in range(len(models)) if ends[i] < ends[k]]
        if below and lab_y[k] - max(below) < min_gap:
            lab_y[k] = max(below) + min_gap
    drop = max(0.0, max(lab_y) - (YHI - min_gap / 2))
    for n, y in zip(notes, lab_y):
        n.set_position((0.722, y - drop))
    axa.set_xticks(TH); axa.set_yticks([0, 0.5, 1.0])
    axa.set_xlabel("majority threshold", fontweight="bold")
    axa.set_ylabel("raw post-gate pass rate", fontweight="bold")
    plabel(fig, axa, "a", "Robustness to analyst choices", dx=-0.070, dy=0.035)
    dump("fig4a_threshold", [{"model": m, "threshold": t, "realdyn": v}
                             for m in models for t, v in zip(TH, sweep[m])])

    # b — LEFT: the full-data realdyn on the absolute scale. RIGHT: every real leave-one-out
    # estimate as a deviation from it, on a zoomed axis.
    #
    # The previous version drew seven grey dots at np.linspace(full-0.42, full+0.42, 7) — evenly
    # spaced decoration on a 0-1 axis, not data — while the caption called them the leave-one-out
    # estimates. The jackknife values were already computed one line above and simply not used.
    # They are the only thing plotted now: one dot per held-out protein, at its true deviation.
    # realdyn is per-protein, so the two heavily L4-gated ordered rows are jackknifed too and
    # shown here (Methods cite MarS-FM 0.000, MDGen 0.011); this is their source-data record.
    models_b = models + ["biokinema", "mdgen", "marsfm", "protdyn_dynamics"]
    for m in ("biokinema", "mdgen", "marsfm", "protdyn_dynamics"):
        if m not in pp:
            pp[m] = per_protein(m)
    ys = np.arange(len(models_b))[::-1]
    rows_b = []
    jkd = {}
    for m in models_b:
        rws = pp[m]
        full = realdyn(rws)
        jk = np.array([realdyn([r for r in rws if r.get("name") != d.get("name")]) for d in rws])
        jkd[m] = (full, jk, [r.get("name") for r in rws])

    for y, m in zip(ys, models_b):
        lab, col, mk, ms = ROLE[m]
        full, jk, names = jkd[m]
        axb.plot([0, full], [y, y], lw=0.9, color="#C9CDD1", zorder=1)
        axb.plot([full], [y], mk, ms=ms + 1.5, color=col, mec="white", mew=0.7, zorder=4)
        axb.annotate(f"{full:.3f}", (full, y), xytext=(7, 0), textcoords="offset points",
                     va="center", fontsize=6.4, color=C["ink"])

        dev = jk - full
        lo, hi = float(jk.min()), float(jk.max())
        axb2.plot([dev.min(), dev.max()], [y, y], lw=0.9, color="#C9CDD1", zorder=1)
        axb2.plot(dev, np.full(len(dev), y), "o", ms=2.4, color=col, alpha=0.55,
                  mec="none", zorder=3)                       # one dot per held-out protein
        axb2.annotate(f"{hi - lo:.3f}", (0.0235, y), va="center", fontsize=6.6,
                      color=C["ink"], annotation_clip=False)
        for nm_, d_, v_ in zip(names, dev, jk):
            rows_b.append({"model": m, "held_out_protein": nm_, "realdyn_full": full,
                           "realdyn_loo": float(v_), "deviation": float(d_),
                           "n": len(jk), "max_swing": hi - lo})

    axb2.axvline(0, lw=0.7, ls=(0, (3, 2)), color="#9AA0A6", zorder=0)
    axb2.text(0.0235, len(models_b) - 0.30, "max swing", fontsize=6.4, color=C["ink"],
              fontweight="bold", clip_on=False)
    axb.set_yticks(ys); axb.set_yticklabels([SHORT[m] for m in models_b], fontsize=6.0)
    axb.set_xlim(-0.03, 1.16); axb.set_xticks([0, 0.5, 1]); axb.set_xticklabels(["0", "0.5", "1"])
    # The oracle sits at 0.951, and at xlim 1.16 its value label ran past the axes into the
    # neighbouring jackknife panel, where that panel's spine and first tick struck out the
    # final digit: the row printed as "0.95". Widen just enough that the longest label fits.
    # A text-vs-text audit cannot see this -- the collision is with axis furniture.
    fig.canvas.draw()
    _r = fig.canvas.get_renderer()
    _inv = axb.transData.inverted()
    _right = max(_inv.transform((t.get_window_extent(_r).x1, 0.0))[0] for t in axb.texts)
    if _right > 1.16:
        axb.set_xlim(-0.03, _right + 0.03)
    axb.set_ylim(-0.55, len(models_b) - 0.35)
    axb.set_xlabel("raw post-gate pass rate\n(all proteins)", fontweight="bold", fontsize=6.6)
    axb2.set_yticks(ys); axb2.set_yticklabels([])
    axb2.set_xlim(-0.021, 0.021); axb2.set_xticks([-0.02, 0, 0.02])
    axb2.set_xticklabels(["−0.02", "0", "+0.02"], fontsize=6.2)
    axb2.set_xlabel("deviation when one protein\nis held out", fontweight="bold", fontsize=6.6,
                    linespacing=1.2)
    plabel(fig, axb, "b", "Leave-one-protein-out (jackknife)", dx=-0.075, dy=0.035)
    dump("fig4b_jackknife", rows_b)

    # c — post hoc alignment-screen paired differences with 95% CIs, axis centred on zero.
    # Plotted on ONE common-coverage protein set so rows are comparable: aggregating
    # full/screened rates measured on different denominators would not be a paired contrast.
    st = jload(ROOT / "audits" / "screened_subset_stats_v8_native.json")
    per = st["paired_bootstrap"]["per_row"]
    lk = [m for m in ["classical_md", "tica_ou", "msm_generative", "confrover", "mdgen",
                      "biokinema", "marsfm", "protdyn_dynamics", "iid_equilibrium"]
          if per.get(m)]
    y2 = np.arange(len(lk))[::-1]
    rows_c = []
    for y, m in zip(y2, lk):
        lab, col, mk, ms = ROLE[m]
        b = per[m]
        d, lo, hi = b["mean_diff"], b["ci95_lo"], b["ci95_hi"]
        axc.plot([lo, hi], [y, y], lw=1.5, color=col, solid_capstyle="butt", zorder=2)
        axc.plot([d], [y], mk, ms=ms + 0.6, color=col, mec="white", mew=0.7, zorder=4)
        rows_c.append({"model": m, "paired_diff": d, "ci95_lo": lo, "ci95_hi": hi,
                       "crosses_zero": b["crosses_zero"]})
    axc.axvline(0, lw=0.8, ls=(0, (3, 2)), color="#9AA0A6", zorder=0)
    axc.set_yticks(y2); axc.set_yticklabels([SHORT[m] for m in lk], fontsize=6.0)
    axc.set_xlim(-0.10, 0.10); axc.set_xticks([-0.08, -0.04, 0, 0.04, 0.08])
    axc.set_xticklabels(["−0.08", "−0.04", "0", "+0.04", "+0.08"], fontsize=6.2)
    axc.spines["bottom"].set_bounds(-0.08, 0.08)
    axc.set_ylim(-0.60, len(lk) - 0.30)
    axc.set_xlabel("change in raw pass rate (screened - full)",
                   fontweight="bold", fontsize=6.4)
    plabel(fig, axc, "c", "Alignment-screen paired difference (95% CI)", dx=-0.070, dy=0.035)
    dump("fig4c_leakage", rows_c)

    # d — replicate choice + selection coupling, grouped with curly braces
    rep = jload(ROOT / "audits" / "oracle_replicate_jackknife.json")
    dec = jload(ROOT / "audits" / "oracle_decoupled_control.json")
    ov = [rep["per_holdout"]["classical_md"][str(i)]["realdyn"] for i in range(3)]
    coup = float(dec["coupled_classical_md"]["realdyn"])
    deco = float(dec["decoupled_classical_md"]["realdyn"])
    labs = ["R1", "R2", "R3", "coupled", "decoupled"]
    yy = [4.0, 3.0, 2.0, 0.7, 0.0]
    vals = ov + [coup, deco]
    for y, v, m in zip(yy, vals, labs):
        openm = (m == "coupled")
        axd.plot([0.9435, v], [y, y], lw=0.9, color="#9AA0A6", zorder=1)
        axd.plot([v], [y], "o", ms=7,
                 mfc="white" if openm else C["oracle"], mec=C["oracle"], mew=1.4, zorder=4)
        axd.annotate(f"{v:.3f}", (v, y), xytext=(7, 0), textcoords="offset points",
                     va="center", fontsize=6.6, color=C["ink"])
    # Braces + group names are positioned in AXES-FRACTION x (data-x is unreliable here:
    # the tick labels hang an unknown distance to the left of the spine).
    from matplotlib.transforms import blended_transform_factory
    bt = blended_transform_factory(axd.transAxes, axd.transData)
    for (y0, y1, wb, ty, txt) in ((1.75, 4.25, 2.6, 3.0, "replicate\nchoice"),
                                  (-0.25, 0.95, 1.3, 0.35, "selection\ncoupling")):
        axd.annotate("", xy=(-0.235, y1), xytext=(-0.235, y0), xycoords=bt, textcoords=bt,
                     annotation_clip=False,
                     arrowprops=dict(arrowstyle=f"-[,widthB={wb},lengthB=0.35", lw=0.9,
                                     color=C["ink"]))
        axd.text(-0.275, ty, txt, transform=bt, ha="right", va="center", fontsize=6.4,
                 linespacing=1.25, clip_on=False)
    axd.annotate("", xy=(1.035, 0.70), xytext=(1.035, 0.0), xycoords=bt, textcoords=bt,
                 annotation_clip=False,
                 arrowprops=dict(arrowstyle="-[,widthB=0.8,lengthB=0.3", lw=0.9, color=C["ink"]))
    axd.text(1.055, 0.35, f"Δ {sg(deco - coup, 3)}", transform=bt, ha="left", va="center",
             fontsize=6.8, fontweight="bold", clip_on=False)
    axd.set_yticks(yy); axd.set_yticklabels(labs, fontsize=6.8)
    axd.set_xlim(0.940, 1.002); axd.set_xticks([0.94, 0.96, 0.98, 1.00])
    axd.set_ylim(-0.60, 4.70)
    axd.set_xlabel("zoomed kinetic pass", fontweight="bold")
    plabel(fig, axd, "d", "Oracle choice & selection coupling", dx=-0.075, dy=0.035)
    dump("fig4d_oracle", [{"control": "replicate", "condition": f"R{i+1}", "realdyn": v}
                          for i, v in enumerate(ov)] +
         [{"control": "selection", "condition": "coupled", "realdyn": coup},
          {"control": "selection", "condition": "decoupled", "realdyn": deco}])
    save(fig, "fig4_robustness")


# ═══════════════════════════════ ED 1 ════════════════════════════════════════
def ed1():
    sys.path.insert(0, str(ROOT))
    from audits.failure_stratification import _lengths, load_rows  # noqa: E402

    lengths = _lengths()
    rws = load_rows(str(ROOT / "confrover_report_73.json"), lengths)
    ev = jload(ROOT / "audits" / "failure_stratification_evidence.json")["confrover_stratified"]
    edj = jload(ROOT / "figures" / "ed_fig1_source_data.json")
    rng = np.random.default_rng(20260712)
    DESC = [("L", "length"), ("rmsf", "RMSF"), ("anm_r2", "ANM r²")]
    rows = []

    # Descriptor runs DOWN the page; L3 and L4 sit side by side on each row, so the reader
    # compares "flat" against "stratified" for the SAME stratification without eye travel.
    # 150 mm: the caption grew with the oracle-control column, and figure + caption must fit
    # one page box or Chrome pushes the caption's tail onto a blank page.
    fig = plt.figure(figsize=(W2 * MM, 150 * MM))
    # row 3 is an empty spacer: panel d is a different question from a-c and needs a visible
    # break, otherwise its heading sits on top of row-2's "tertile" axis label.
    gs = fig.add_gridspec(5, 3, height_ratios=[1, 1, 1, 0.30, 1.05], hspace=0.85, wspace=0.30,
                          left=0.115, right=0.985, top=0.925, bottom=0.095)
    orc = jload(ROOT / "audits" / "failure_stratification_evidence.json")["oracle_control"]

    def tert(ax, field, key, binary, col, mk, ylab, show_y):
        e = ev[field][key]
        pts, los, his = [], [], []
        for t in range(3):
            rate = float(e["strata"][t]["rate"]); n = int(e["strata"][t]["n"])
            if binary:
                lo, hi = wilson(int(round(rate * n)), n)
            else:
                ok = [r for r in rws if r.get(key) is not None and np.isfinite(r[key])]
                idx = np.argsort([r[key] for r in ok])
                v = np.array([float(r[field]) for r in ok])[thirds(idx)[t]]
                bs = v[rng.integers(0, len(v), size=(2000, len(v)))].mean(axis=1)
                lo, hi = float(np.quantile(bs, .025)), float(np.quantile(bs, .975))
            pts.append(rate); los.append(lo); his.append(hi)
            rows.append({"panel": field, "descriptor": key, "tertile": ["low", "mid", "high"][t],
                         "n": n, "rate": rate, "lo": lo, "hi": hi})
        pts = np.asarray(pts)
        ax.errorbar([0, 1, 2], pts, yerr=[pts - np.asarray(los), np.asarray(his) - pts],
                    color=col, marker=mk, ms=6.0, lw=1.2, capsize=0, mec="white", mew=0.5,
                    elinewidth=1.2, zorder=3)
        ax.set_xticks([0, 1, 2])
        ax.set_xticklabels([f"{s}\n(n = {int(e['strata'][i]['n'])})"
                            for i, s in enumerate(["low", "mid", "high"])], fontsize=6.2)
        ax.set_xlim(-0.45, 2.45); ax.set_ylim(-0.05, 1.08); ax.set_yticks([0, 0.5, 1.0])
        if show_y:
            ax.set_ylabel(ylab, fontsize=7.0, fontweight="bold")
        else:
            ax.set_yticklabels([])
        # NMI habit: the statistic is stated inside the panel, with an italic P.
        # Park it on the side the trend leaves empty.
        rising = pts[2] >= pts[0]
        ax.text(0.03 if rising else 0.97, 0.965,
                f"Spearman ρ = {sg(e['spearman_rho'])}, $\\it{{P}}$ = {pfmt(e['p'])}",
                transform=ax.transAxes, ha="left" if rising else "right", va="top",
                fontsize=6.2)

    a0 = b0 = o0 = None
    for i, (key, nm) in enumerate(DESC):
        axl = fig.add_subplot(gs[i, 0])
        tert(axl, "l3_frac_ok", key, False, C["ou"], "o", "L3 pass fraction", True)
        axr_ = fig.add_subplot(gs[i, 1])
        tert(axr_, "l4_valid", key, True, C["oracle"], "D", "L4 valid fraction", True)
        # Column 3: the CONTROL that rules out "the data are simply unlearnable" — the
        # replicate oracle's realdyn in the same tertiles. Its bins are the oracle's own
        # (82 proteins, 27/27/28), NOT ConfRover's 73-protein bins; the caption says so.
        axo = fig.add_subplot(gs[i, 2])
        ob = orc[key]
        op = np.array([float(b["rate"]) for b in ob])
        on = [int(b["n"]) for b in ob]
        olo, ohi = zip(*[wilson(int(round(r * n)), n) for r, n in zip(op, on)])
        olo = np.minimum(np.asarray(olo), op)      # a Wilson bound can round just past the
        ohi = np.maximum(np.asarray(ohi), op)      # point estimate at rate = 1.0
        axo.errorbar([0, 1, 2], op, yerr=[op - olo, ohi - op],
                     color=C["oracle"], marker="o", ms=6.0, lw=1.2, capsize=0, mec="white",
                     mew=0.5, elinewidth=1.2, zorder=3, ls=(0, (3, 2)))
        axo.set_xticks([0, 1, 2])
        axo.set_xticklabels([f"{t}\n(n = {on[j]})" for j, t in enumerate(["low", "mid", "high"])],
                            fontsize=6.2)
        axo.set_xlim(-0.45, 2.45); axo.set_ylim(-0.05, 1.08); axo.set_yticks([0, 0.5, 1.0])
        axo.set_ylabel("Oracle kinetic pass", fontsize=7.0, fontweight="bold")
        for j, r in enumerate(op):
            rows.append({"panel": "oracle_realdyn", "descriptor": key,
                         "tertile": ["low", "mid", "high"][j], "n": on[j], "rate": float(r),
                         "lo": float(olo[j]), "hi": float(ohi[j])})
        if i == 0:
            o0 = axo
        if i == 2:
            axo.set_xlabel("tertile", fontsize=6.8)
        # the descriptor names the ROW, once, on the far left
        fig.text(0.030, (axl.get_position().y0 + axl.get_position().y1) / 2, nm,
                 rotation=90, ha="center", va="center", fontsize=7.0, fontweight="bold")
        if i == 0:
            a0, b0 = axl, axr_
        if i == 2:
            axl.set_xlabel("tertile", fontsize=6.8)
            axr_.set_xlabel("tertile", fontsize=6.8)

    def grp(key):
        v = [r for r in rws if r.get(key) is not None and np.isfinite(r[key])]
        return [len(t) for t in thirds(list(range(len(v))))]

    c0 = None
    for j, (key, nm) in enumerate([("L", "by length"), ("rmsf", "by RMSF")]):
        ax = fig.add_subplot(gs[4, j])
        frac = edj["invalid_geometry"]["by_length" if key == "L" else "by_rmsf"]
        ns = grp(key)
        pts, los, his = [], [], []
        for t in range(3):
            p_ = float(frac[t]); n = ns[t]
            lo, hi = wilson(int(round(p_ * n)), n)
            pts.append(p_); los.append(lo); his.append(hi)
            rows.append({"panel": "invalid_geometry", "descriptor": key,
                         "tertile": ["low", "mid", "high"][t], "n": n, "rate": p_,
                         "lo": lo, "hi": hi})
        pts = np.asarray(pts)
        ax.errorbar([0, 1, 2], pts, yerr=[pts - np.asarray(los), np.asarray(his) - pts],
                    color="#2E75B6", marker="s", ms=6.0, lw=1.2, capsize=0,
                    mfc="white", mec="#2E75B6", mew=1.3, elinewidth=1.2, zorder=3)
        if key == "L":
            ax.annotate(f"{int(round(pts[0]*ns[0]))}/{ns[0]}", (0, pts[0]), xytext=(0, 12),
                        textcoords="offset points", ha="center", fontsize=6.6, fontweight="bold")
            ax.annotate(f"{int(round(pts[2]*ns[2]))}/{ns[2]}", (2, pts[2]), xytext=(0, 12),
                        textcoords="offset points", ha="center", fontsize=6.6, fontweight="bold")
        ax.set_xticks([0, 1, 2])
        ax.set_xticklabels([f"{s}\n(n = {ns[i]})" for i, s in enumerate(["low", "mid", "high"])],
                           fontsize=6.2)
        ax.set_xlim(-0.45, 2.45); ax.set_ylim(-0.03, 0.74); ax.set_yticks([0, 0.3, 0.6])
        ax.set_xlabel("tertile", fontsize=6.8)
        ax.set_title(nm, fontsize=7.0, pad=4)
        if j == 0:
            ax.set_ylabel("Invalid-geometry\nfraction", fontsize=7.0, fontweight="bold",
                          linespacing=1.2)
            c0 = ax
        else:
            ax.set_yticklabels([])

    # Panel e: the descriptor cross-correlation matrix, folded in from what used to be a
    # standalone Extended Data figure. A 3x3 matrix on its own page rendered small inside a
    # sea of white and read as unfinished layout; gs[4, 2] -- the cell panel d leaves empty --
    # is exactly its size, and the matrix belongs beside the stratifications it qualifies.
    axm = fig.add_subplot(gs[4, 2])
    M = np.asarray(edj["descriptor_corr"], dtype=float)
    dnames = ["length", "RMSF", "ANM r²"]
    # The +1.00 self-correlations are true by definition. Drawn, they seize both ends of the
    # diverging scale and pull the eye onto the one thing carrying no information, leaving the
    # actual finding (RMSF <-> ANM r2 = -0.66) to read as secondary. Mask them.
    Mm = np.ma.masked_array(M, mask=np.eye(3, dtype=bool))
    cmap = plt.get_cmap("RdBu_r").copy(); cmap.set_bad("#F2F3F4")
    im = axm.imshow(Mm, cmap=cmap, vmin=-1, vmax=1)
    for i in range(3):
        for j in range(3):
            if i == j:
                axm.text(j, i, "—", ha="center", va="center", fontsize=6.4, color="#B9BDC1")
            else:
                axm.text(j, i, sg(M[i, j]), ha="center", va="center", fontsize=6.4,
                         color="white" if abs(M[i, j]) > 0.55 else C["ink"])
    # imshow keeps the cells square, so the axes is narrower than its gridspec cell and the
    # three x labels butt into one another ("lengthRMSFANM r2"). Rotate them.
    axm.set_xticks(range(3))
    axm.set_xticklabels(dnames, fontsize=6.0, rotation=35, ha="right", rotation_mode="anchor")
    axm.set_yticks(range(3)); axm.set_yticklabels(dnames, fontsize=6.0)
    axm.set_xlim(-0.5, 2.5); axm.set_ylim(2.5, -0.5)
    for sp in axm.spines.values():
        sp.set_visible(False)
    axm.tick_params(length=0)
    axm.set_title("Spearman ρ", fontsize=6.8, pad=4)

    # "uniform" asserts the null. The evidence (|rho| <= 0.18, all P >= 0.12, n = 73) only
    # bounds a monotone trend; it cannot demonstrate that the pass rate is flat.
    plabel(fig, a0, "a", "ConfRover L3: no detected trend", dx=-0.115, dy=0.030)
    plabel(fig, b0, "b", "ConfRover L4: stratified", dx=-0.100, dy=0.030)
    plabel(fig, o0, "c", "Oracle control: high everywhere", dx=-0.100, dy=0.030)
    plabel(fig, c0, "d", "Failure mode: rollout geometry", dx=-0.100, dy=0.055)
    plabel(fig, axm, "e", "Descriptor structure", dx=-0.100, dy=0.055)
    dump("ed_fig1", rows)
    save(fig, "ed_fig1_stratification")


# ═══════════════════════ ED 1b — descriptor matrix (kept on request) ═════════
def ed1b():
    edj = jload(ROOT / "figures" / "ed_fig1_source_data.json")
    M = np.asarray(edj["descriptor_corr"], dtype=float)
    names = ["length", "RMSF", "ANM r²"]
    # NMI correlation-matrix idiom: diverging RdBu, a HORIZONTAL colour bar sitting on top
    # of the matrix, cells butted against each other (no white grid), value written in-cell.
    # The self-correlations are +1.00 by definition. Drawn, they take both ends of the
    # diverging scale and pull the eye onto the one thing in the matrix that carries no
    # information, while the actual finding (RMSF <-> ANM r2 = -0.66) reads as secondary.
    # Mask them: the colour range is then spent entirely on measured correlations.
    Mm = np.ma.masked_array(M, mask=np.eye(3, dtype=bool))
    cmap = plt.get_cmap("RdBu_r").copy()
    cmap.set_bad("#F2F3F4")

    fig = plt.figure(figsize=(W1 * MM, 66 * MM))
    ax = fig.add_axes([0.255, 0.155, 0.60, 0.615])
    im = ax.imshow(Mm, cmap=cmap, vmin=-1, vmax=1)
    for i in range(3):
        for j in range(3):
            if i == j:
                ax.text(j, i, "—", ha="center", va="center", fontsize=7.0, color="#B9BDC1")
                continue
            ax.text(j, i, sg(M[i, j]), ha="center", va="center", fontsize=7.0,
                    color="white" if abs(M[i, j]) > 0.55 else C["ink"])
    ax.set_xticks(range(3)); ax.set_xticklabels(names, fontsize=6.6)
    ax.set_yticks(range(3)); ax.set_yticklabels(names, fontsize=6.6)
    ax.set_xlim(-0.5, 2.5); ax.set_ylim(2.5, -0.5)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.tick_params(length=0)
    cax = fig.add_axes([0.255, 0.875, 0.60, 0.038])
    cb = fig.colorbar(im, cax=cax, orientation="horizontal", ticks=[-1, 0, 1])
    cb.ax.xaxis.set_ticks_position("top")
    cb.ax.tick_params(labelsize=6.4, length=2.0, pad=1.5)
    cb.outline.set_linewidth(0.5)
    fig.text(0.555, 0.800, "Spearman ρ", ha="center", va="bottom", fontsize=6.6)
    save(fig, "ed_fig1b_descriptor_matrix")


# ═══════════════════════════════ ED 2 ════════════════════════════════════════
def ed2():
    models = ["confrover", "biokinema", "mdgen", "marsfm", "protdyn_dynamics"]
    display = {
        "confrover": "ConfRover",
        "biokinema": "BioKinema",
        "mdgen": "MDGen",
        "marsfm": "MarS-FM",
        "protdyn_dynamics": "ProTDyn",
    }
    coverage = {
        "confrover": 73,
        "biokinema": 81,
        "mdgen": 82,
        "marsfm": 82,
        "protdyn_dynamics": 74,
    }
    labs = [f"{display[m]}\n(n = {coverage[m]})" for m in models]
    source_path = ROOT / "submission_NMI" / "source_data" / "ed_fig2_source_data.csv"
    source = list(csv.DictReader(source_path.open(encoding="utf-8")))
    rows = []
    # ONE row of four groups, as in the reference
    fig = plt.figure(figsize=(W2 * MM, 138 * MM))
    gs = fig.add_gridspec(2, 2, hspace=1.05, wspace=0.45,
                          left=0.135, right=0.975, top=0.835, bottom=0.110)
    axa, axb, axc, axd = (fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]),
                          fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1]))
    ys = np.arange(len(models))[::-1]

    # The two columns are two different KINDS of evidence, and conflating them is precisely the
    # error the Methods had to correct: the left column is the Layer-4 verdict and the guardrail
    # it is computed from; the right column is radius-of-gyration QC, which diagnoses the
    # mechanism but is NOT an input to the verdict. Say so at the top of each column.
    for x0, x1, txt, colr in (
            (0.055, 0.470, "Formal Layer-4 verdict and guardrail", C["l4e"]),
            (0.560, 0.975, "Independent QC diagnostics: not verdict inputs", "#8A9096")):
        fig.text((x0 + x1) / 2, 0.955, txt, ha="center", va="bottom", fontsize=7.0,
                 fontweight="bold", color=colr)
        fig.add_artist(Line2D([x0, x1], [0.945, 0.945], lw=1.1, color=colr,
                              transform=fig.transFigure))

    # a — 100% stacked, % printed inside
    # Hatching gives the four statuses a REDUNDANT encoding that survives greyscale printing,
    # which four fills alone do not. The in-bar percentages carry a stroke in the bar's own
    # colour so they stay legible on top of the hatch.
    stat = [("VALID", "VALID", C["valid"], ""),
            ("INVALID_GEOMETRY", "INVALID_GEOMETRY", C["invalid"], "///"),
            ("TOO_COLD", "TOO_COLD", C["cold"], ".."),
            ("TOO_HOT_OR_DIVERGED", "TOO_HOT/\nDIVERGED", C["hot"], "xxx")]
    left = np.zeros(len(models))
    for key, disp, col, hat in stat:
        vals = []
        for m in models:
            matched = [
                float(r["value"])
                for r in source
                if r["panel"] == "l4_status"
                and r["model"] == m
                and r["measure"] == key
            ]
            vals.append(matched[0] if matched else 0.0)
            rows.append({"panel": "l4_status", "model": m, "measure": key, "value": vals[-1]})
        axa.barh(ys, vals, left=left, height=0.62, color=col, edgecolor="white",
                 linewidth=0.6, label=disp, hatch=hat, zorder=2)
        for y, v, l in zip(ys, vals, left):
            if v >= 0.045:
                t = axa.text(l + v / 2, y, f"{v*100:.0f}%", ha="center", va="center",
                             fontsize=6.2 if v < 0.12 else 6.8, color="white",
                             fontweight="bold", zorder=3)
                t.set_path_effects([pe.withStroke(linewidth=1.7, foreground=col)])
        left += np.asarray(vals)
    axa.set_yticks(ys)
    axa.set_yticklabels(labs, fontsize=6.2, linespacing=1.10)
    axa.set_xlim(0, 1); axa.set_xticks([0, 1]); axa.set_xticklabels(["0", "1"])
    axa.set_xlabel("Fraction of scored proteins", fontsize=6.8)
    axa.legend(loc="upper left", bbox_to_anchor=(0.0, -0.22), ncol=2, handletextpad=0.35,
               columnspacing=1.0, fontsize=6.2, handlelength=1.1,
               title="Layer-4 status", title_fontsize=6.2, alignment="left")

    # b / c — the same horizontal strip grammar
    def strip(ax, field, xlabel, logx, zones=None):
        rg = np.random.default_rng(20260712)
        for y, m in zip(ys, models):
            v = np.array([
                float(r["value"])
                for r in source
                if r["panel"] == field
                and r["model"] == m
                and r["measure"] == "per_protein"
            ])
            if len(v) == 0:
                ax.text(
                    0.13 if logx else 0.03,
                    y,
                    "not recorded",
                    ha="left",
                    va="center",
                    fontsize=5.5,
                    color=C["muted"],
                )
                continue
            ax.scatter(v, y + rg.uniform(-0.24, 0.24, len(v)), s=5.0, color="#B7BCC2",
                       edgecolors="none", alpha=0.85, zorder=2)
            q1, med, q3 = np.quantile(v, [0.25, 0.5, 0.75])
            ax.plot([q1, q3], [y, y], lw=3.0, color=C["ink"], solid_capstyle="butt", zorder=3)
            ax.plot([med], [y], "o", ms=7, mfc="white", mec=C["ink"], mew=1.3, zorder=4)
            rows.extend({"panel": field, "model": m, "measure": "per_protein", "value": float(x)}
                        for x in v)
        if zones:
            for lo, hi, col, tag, tc in zones:
                ax.axvspan(lo, hi, color=col, zorder=0)
                ax.text(math.sqrt(lo * hi) if logx else (lo + hi) / 2, len(models) - 0.30, tag,
                        ha="center", fontsize=6.4, color=tc, fontweight="bold")
        ax.set_yticks(ys); ax.set_yticklabels(labs, fontsize=6.8)
        ax.set_xlabel(xlabel, fontsize=6.8)
        ax.set_ylim(-0.55, len(models) - 0.20)

    strip(axb, "rg_ratio", "model / reference Rg", True,
          zones=[(0.10, 0.5, "#E9F0F7", "<0.5×", "#2E75B6"),
                 (2.0, 10, "#FBECEC", ">2×", C["invalid"])])
    axb.set_xscale("log"); axb.set_xlim(0.10, 10)
    axb.set_xticks([0.1, 0.5, 1, 2, 5, 10])
    axb.xaxis.set_major_formatter(mpl.ticker.FixedFormatter(["0.1", "0.5", "1", "2", "5", "10"]))
    axb.axvline(1.0, lw=0.8, ls=(0, (3, 2)), color="#9AA0A6", zorder=1)
    axb.text(1.0, len(models) - 0.30, "1×", ha="center", fontsize=6.4, fontweight="bold")

    strip(axc, "caca_frac_ok", "Fraction of Cα–Cα bonds in band", False)
    axc.set_xlim(-0.03, 1.03); axc.set_xticks([0, 0.5, 1]); axc.set_xticklabels(["0", "0.5", "1"])

    # d — grouped horizontal bars
    h = 0.30
    blow, coll = [], []
    for m in models:
        rg_values = np.array([
            float(r["value"])
            for r in source
            if r["panel"] == "rg_ratio"
            and r["model"] == m
            and r["measure"] == "per_protein"
        ])
        if len(rg_values):
            blow.append(float(np.mean(rg_values > 2.0)))
            coll.append(float(np.mean(rg_values < 0.5)))
        else:
            blow.append(np.nan)
            coll.append(np.nan)
        rows += [{"panel": "global_failure", "model": m, "measure": "blowup", "value": blow[-1]},
                 {"panel": "global_failure", "model": m, "measure": "collapse", "value": coll[-1]}]
    axd.barh(ys + h / 1.7, blow, height=h, color=C["invalid"], label="Rg > 2× ref.", zorder=2)
    axd.barh(ys - h / 1.7, coll, height=h, color=C["cold"], label="Rg < 0.5× ref.", zorder=2)
    # a hairline stub at zero is invisible in print — the reader cannot tell a measured zero
    # from a missing bar, which is exactly the misreading it was meant to prevent. Print it.
    for yy_, vv in ((ys + h / 1.7, blow), (ys - h / 1.7, coll)):
        for y, v in zip(yy_, vv):
            if np.isnan(v):
                axd.text(0.030, y, "not recorded", ha="left", va="center",
                         fontsize=5.5, color=C["muted"])
                continue
            if v < 0.005:
                axd.plot([0, 0.018], [y, y], lw=2.6, color="#9AA0A6", zorder=3,
                         solid_capstyle="butt")
                axd.text(0.030, y, "0.00", ha="left", va="center", fontsize=5.8,
                         color=C["muted"])
    axd.set_yticks(ys); axd.set_yticklabels(labs, fontsize=6.8)
    axd.set_xlim(0, 1.02); axd.set_xticks([0, 0.5, 1]); axd.set_xticklabels(["0", "0.5", "1"])
    axd.set_ylim(-0.55, len(models) - 0.20)
    axd.set_xlabel("Fraction of scored proteins", fontsize=6.4)
    axd.legend(loc="lower right", bbox_to_anchor=(1.0, 1.02), ncol=1, handletextpad=0.3,
               columnspacing=0.7, fontsize=6.0, handlelength=1.0,
               title="Failure mode", title_fontsize=6.0)

    plabel(fig, axa, "a", "L4 status composition", dx=-0.105, dy=0.055)
    plabel(fig, axb, "b", "Global size stability (Rg ratio)", dx=-0.085, dy=0.055)
    # the old sub-line "(Ca bonds in accepted band)" said exactly what the x label now says,
    # and it was what pushed c's heading up into a's legend.
    plabel(fig, axc, "c", "Local chain geometry", dx=-0.105, dy=0.055)
    plabel(fig, axd, "d", "Global failure mechanism", dx=-0.085, dy=0.055)
    dump("ed_fig2", rows)
    save(fig, "ed_fig2_ordered_qc")


if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--only",
        choices=("fig1", "fig2", "fig3_signal_detection", "fig4", "ed1", "ed1b", "ed2"),
        help="render one figure stem; omit to rebuild the complete set",
    )
    cli = parser.parse_args()
    print("building dynbench figure set (v4) ->", OUT)
    jobs = {
        "fig1": fig1,
        "fig2": fig2,
        "fig3_signal_detection": fig3,
        "fig4": fig4,
        "ed1": ed1,
        "ed1b": ed1b,
        "ed2": ed2,
    }
    if cli.only:
        jobs[cli.only]()
    else:
        for job in jobs.values():
            job()
    bad = sum(len(v) for v in PROBLEMS.values())
    print("\nLAYOUT AUDIT:", "PASS" if bad == 0 else f"FAIL - {bad} problem(s)")
    raise SystemExit(1 if bad else 0)
