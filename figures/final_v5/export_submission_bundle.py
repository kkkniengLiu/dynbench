"""Export the numbered submission bundle from the canonical figure sources.

The delivered files under submission_NMI/figures_submission/ had been produced by hand and
drifted: Extended_Data_Figure_1 no longer matched what either maker script produced, and
two scripts were writing the same `ed_fig2_ordered_qc` stem, so the ED Fig. 1 that shipped
depended on which script ran last. Numbering is declared here instead, once, and the export
is reproducible.

Manuscript numbering is set by first-mention order in submission_NMI/manuscript.md; MAP
below must agree with it. Figure 2 is a Figma drawing rather than a matplotlib plate, so it
is copied from its own source and never regenerated.

Run after the maker scripts:
    python figures/final_v5/make_v4_figures.py
    python figures/final_v5/make_extra_figures.py
    python figures/final_v5/make_ed_s1c.py
    python figures/final_v5/export_submission_bundle.py
"""
from __future__ import annotations

import shutil
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
SRC = ROOT / "submission_NMI" / "figures" / "final_v5"
FIGMA = ROOT / "submission_NMI" / "figures" / "figma_nmi"
DST = ROOT / "submission_NMI" / "figures_submission"
SDATA = ROOT / "submission_NMI" / "source_data"

# delivered name -> (source directory, source stem)
MAP = {
    "Figure_1": (SRC, "fig1_hero_ensemble_not_dynamics"),
    "Figure_2": (FIGMA, "Fig1_dynbench_protocol"),
    "Figure_3": (SRC, "fig2_dissociation_and_gate"),
    "Figure_4": (SRC, "extra1_verdict_census"),
    "Figure_5": (SRC, "fig3_signal_detection"),
    "Extended_Data_Figure_1": (SRC, "ed_fig2_ordered_qc"),
    "Extended_Data_Figure_2": (SRC, "extra2_per_protein_spread"),
    "Extended_Data_Figure_3": (SRC, "ed_s1c_diagnostic"),
    "Extended_Data_Figure_4": (SRC, "fig4_robustness"),
    "Extended_Data_Figure_5": (SRC, "ed5_learned_order_and_temporal_support"),
}
VECTOR = (".pdf", ".svg", ".eps", ".png")
TIFF_DPI = 600

# Figure 2 is drawn in Figma, not by a maker script: its PNG carries a resolution suffix,
# and no EPS source exists in the repo. The delivered Figure_2.eps was produced outside
# this pipeline, so it is preserved rather than silently reported as missing.
STEM_OVERRIDE = {("Figure_2", ".png"): "Fig1_dynbench_protocol_600dpi"}
PRESERVE = {("Figure_2", ".eps")}


def tiff_from_pdf(pdf, out):
    """600-dpi flattened TIFF/Deflate.

    Rendered from the vector PDF rather than re-run through matplotlib, whose TIFF-LZW
    path crashes the Windows process on these canvases. Writing through tifffile avoids
    Pillow/libtiff hard crashes that can leave a zero-byte output without a Python error.
    """
    import fitz
    import numpy as np
    import tifffile

    with fitz.open(pdf) as doc:
        pix = doc[0].get_pixmap(dpi=TIFF_DPI, alpha=False)
    image = np.frombuffer(pix.samples, dtype=np.uint8).reshape(pix.height, pix.width, pix.n)
    if image.shape[2] > 3:
        image = image[:, :, :3]
    tifffile.imwrite(
        out,
        image,
        photometric="rgb",
        compression="deflate",
        resolution=(TIFF_DPI, TIFF_DPI),
        resolutionunit="INCH",
    )
    if not out.exists() or out.stat().st_size == 0:
        raise RuntimeError(f"TIFF export failed: {out}")
    return pix.width, pix.height


def main():
    DST.mkdir(parents=True, exist_ok=True)
    missing, wrote = [], 0
    for name, (src_dir, stem) in MAP.items():
        for ext in VECTOR:
            if (name, ext) in PRESERVE:
                kept = DST / f"{name}{ext}"
                print(f"  {name:26s} {ext:5s} preserved"
                      f"{'' if kept.exists() else '  -- ABSENT, no source to rebuild it'}")
                continue
            s = src_dir / f"{STEM_OVERRIDE.get((name, ext), stem)}{ext}"
            if not s.exists():
                missing.append(str(s.relative_to(ROOT)))
                continue
            shutil.copy2(s, DST / f"{name}{ext}")
            wrote += 1
        pdf = DST / f"{name}.pdf"
        if pdf.exists():
            size = tiff_from_pdf(pdf, DST / f"{name}.tiff")
            wrote += 1
            print(f"  {name:26s} <- {stem:34s} tiff {size[0]}x{size[1]}")
        else:
            print(f"  {name:26s} <- {stem:34s} NO PDF, tiff skipped")

    for csv in SRC.glob("*_source_data.csv"):
        shutil.copy2(csv, SDATA / csv.name)

    if missing:
        print("\nMISSING SOURCES (run the maker scripts first):")
        for m in missing:
            print("  -", m)
        return 1
    print(f"\nwrote {wrote} files to {DST.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
