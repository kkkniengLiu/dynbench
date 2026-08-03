#!/usr/bin/env python
"""Add the frozen 82-protein temporal-corruption result to the Fig. 1 hero.

Panels a-c are retained from the accepted vector composition. Panel d is generated
from the frozen partial-order audit and appended as vector artwork. The SVG merge
prefixes definitions and clip-path identifiers so the two matplotlib documents do not
silently reuse one another's IDs.
"""

from __future__ import annotations

import copy
import re
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import cairosvg
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import tifffile
from PIL import Image


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
STYLE = HERE
sys.path.insert(0, str(STYLE))
from qa_layout import audit, boxbounds, boxfit, nmi_compliance  # noqa: E402

OUTDIR = ROOT / "submission_NMI" / "figures" / "final_v5"
TOP = OUTDIR / "data" / "fig1_hero_ensemble_not_dynamics_abc.svg"
SUMMARY = OUTDIR / "ed_fig4_temporal_corruption_source_data.csv"
FIG1_SOURCE = OUTDIR / "fig1_temporal_corruption_source_data.csv"
OUT = OUTDIR / "fig1_hero_ensemble_not_dynamics"
BOTTOM_TMP = OUTDIR / "_fig1_panel_d.svg"

INK = "#20242A"
MUTED = "#68727D"
GRID = "#E3E7EB"
L2 = "#2E5FA3"
L3 = "#2E8B7A"
REALDYN = "#111111"

mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans", "sans-serif"],
    "font.size": 6.5,
    "axes.linewidth": 0.7,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.edgecolor": INK,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "xtick.major.size": 2.5,
    "ytick.major.size": 2.5,
    "svg.fonttype": "none",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

SVG_NS = "http://www.w3.org/2000/svg"
XLINK_NS = "http://www.w3.org/1999/xlink"
ET.register_namespace("", SVG_NS)
ET.register_namespace("xlink", XLINK_NS)


def draw_population_panel() -> None:
    data = pd.read_csv(SUMMARY)
    required = {
        "temporal_order_corruption", "metric", "point", "ci95_lo", "ci95_hi",
        "n_proteins",
    }
    if missing := required.difference(data.columns):
        raise RuntimeError(f"Missing temporal-corruption columns: {sorted(missing)}")
    if set(data["n_proteins"]) != {82}:
        raise RuntimeError("Fig. 1 population panel must use all 82 frozen proteins")

    data.to_csv(FIG1_SOURCE, index=False)
    # Give the population evidence enough vertical weight to read as a full panel,
    # rather than a shallow strip attached below the molecular mechanism panels.
    fig = plt.figure(figsize=(510.23622 / 72, 205 / 72), facecolor="white")
    ax = fig.add_axes([0.095, 0.20, 0.875, 0.62])

    styles = {
        "L2_pass_fraction": ("Layer 2 ensemble", L2, "o"),
        "L3_temporal_pass_fraction": ("Layer 3 temporal", L3, "s"),
        "realdyn": ("kinetic pass", REALDYN, "D"),
    }
    for metric, (label, color, marker) in styles.items():
        sub = data[data.metric == metric].sort_values("temporal_order_corruption")
        x = sub.temporal_order_corruption.to_numpy()
        y = sub.point.to_numpy()
        lo = sub.ci95_lo.to_numpy()
        hi = sub.ci95_hi.to_numpy()
        ax.fill_between(x, lo, hi, color=color, alpha=0.10, linewidth=0)
        ax.plot(
            x, y, color=color, lw=1.35, marker=marker, ms=4.0,
            mfc="white" if metric != "realdyn" else color,
            mec=color, mew=0.9, label=label, zorder=3,
        )

    ax.set_xlim(-0.02, 1.02)
    ax.set_ylim(-0.03, 1.03)
    ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_xlabel(
        "Temporal-order corruption (fraction of native adjacent frame pairs broken)",
        fontsize=6.8,
    )
    ax.set_ylabel("Informative-pass fraction", fontsize=6.8)
    ax.grid(axis="y", color=GRID, lw=0.5)
    ax.legend(
        loc="lower left", bbox_to_anchor=(0.015, 0.08), ncol=1,
        fontsize=5.9, handlelength=1.5, labelspacing=0.32,
    )
    ax.text(
        0.99, 0.93, "n = 82 proteins", transform=ax.transAxes,
        ha="right", va="top", fontsize=5.9, color=MUTED,
    )
    ax.text(
        0.99, 0.84, "Layer 4 valid: 0.992-1.000", transform=ax.transAxes,
        ha="right", va="top", fontsize=5.8, color=MUTED,
    )
    fig.text(0.025, 0.92, "d", fontsize=8, fontweight="bold", ha="left", va="top")
    fig.text(
        0.055, 0.92, "Across proteins, ensemble fidelity is invariant; kinetics is not",
        fontsize=7.0, fontweight="bold", ha="left", va="top",
    )

    problems = audit(fig, "Fig1d") + nmi_compliance(fig, "Fig1d")
    problems += boxfit(fig, "Fig1d") + boxbounds(fig, "Fig1d")
    if problems:
        raise RuntimeError("Fig. 1d QA failed:\n" + "\n".join(problems))
    fig.savefig(BOTTOM_TMP, facecolor="white")
    plt.close(fig)


def _viewbox(root: ET.Element) -> tuple[float, float, float, float]:
    values = [float(x) for x in root.attrib["viewBox"].split()]
    if len(values) != 4:
        raise RuntimeError("Expected a four-value SVG viewBox")
    return tuple(values)  # type: ignore[return-value]


def _prefix_ids(node: ET.Element, prefix: str) -> None:
    mapping: dict[str, str] = {}
    for element in node.iter():
        if old := element.attrib.get("id"):
            new = prefix + old
            mapping[old] = new
            element.set("id", new)
    for element in node.iter():
        for key, value in list(element.attrib.items()):
            for old, new in mapping.items():
                value = value.replace(f"url(#{old})", f"url(#{new})")
                if value == f"#{old}":
                    value = f"#{new}"
            element.set(key, value)


def _append_svg(parent: ET.Element, defs: ET.Element, source: Path,
                prefix: str, y_offset: float) -> float:
    root = ET.parse(source).getroot()
    _, _, width, height = _viewbox(root)
    group = ET.SubElement(parent, f"{{{SVG_NS}}}g", {
        "id": prefix.rstrip("_"), "transform": f"translate(0 {y_offset:.6f})",
    })
    for child in list(root):
        tag = child.tag.rsplit("}", 1)[-1]
        if tag == "metadata":
            continue
        cloned = copy.deepcopy(child)
        _prefix_ids(cloned, prefix)
        if tag == "defs":
            for item in list(cloned):
                defs.append(item)
        else:
            group.append(cloned)
    return height


def merge_svg() -> None:
    top_root = ET.parse(TOP).getroot()
    _, _, width, top_height = _viewbox(top_root)
    bottom_root = ET.parse(BOTTOM_TMP).getroot()
    _, _, bottom_width, bottom_height = _viewbox(bottom_root)
    if abs(width - bottom_width) > 0.05:
        raise RuntimeError(f"Panel widths differ: {width} versus {bottom_width}")

    gap = 4.0
    total_height = top_height + gap + bottom_height
    root = ET.Element(f"{{{SVG_NS}}}svg", {
        "width": f"{width:.6f}pt",
        "height": f"{total_height:.6f}pt",
        "viewBox": f"0 0 {width:.6f} {total_height:.6f}",
        "version": "1.1",
    })
    defs = ET.SubElement(root, f"{{{SVG_NS}}}defs")
    ET.SubElement(root, f"{{{SVG_NS}}}rect", {
        "x": "0", "y": "0", "width": f"{width:.6f}",
        "height": f"{total_height:.6f}", "fill": "white",
    })
    _append_svg(root, defs, TOP, "top_", 0.0)
    _append_svg(root, defs, BOTTOM_TMP, "bottom_", top_height + gap)
    ET.ElementTree(root).write(OUT.with_suffix(".svg"), encoding="utf-8", xml_declaration=True)


def export() -> None:
    svg = OUT.with_suffix(".svg")
    cairosvg.svg2pdf(url=str(svg), write_to=str(OUT.with_suffix(".pdf")))
    cairosvg.svg2ps(url=str(svg), write_to=str(OUT.with_suffix(".eps")))
    width_px = round(180 / 25.4 * 600)
    cairosvg.svg2png(url=str(svg), write_to=str(OUT.with_suffix(".png")), output_width=width_px)
    with Image.open(OUT.with_suffix(".png")) as image:
        array = np.asarray(image.convert("RGB"))
        tifffile.imwrite(
            OUT.with_suffix(".tiff"), array, photometric="rgb", compression="deflate",
            resolution=(600, 600), resolutionunit="INCH",
        )


def main() -> None:
    if not TOP.exists() or not SUMMARY.exists():
        raise SystemExit("Missing existing Fig. 1 vector or frozen temporal-corruption summary")
    draw_population_panel()
    merge_svg()
    export()
    BOTTOM_TMP.unlink(missing_ok=True)


if __name__ == "__main__":
    main()
