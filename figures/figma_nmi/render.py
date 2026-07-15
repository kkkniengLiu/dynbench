# -*- coding: utf-8 -*-
"""Render the retypeset SVG to PDF + PNG with headless Chrome.

Chrome is the right tool here and cairosvg/Inkscape are not: Chrome keeps <text> as live
text in the PDF (searchable, editable, and what NMI wants for production), while cairosvg
would convert every glyph to a filled path -- which passes a visual check and fails a
production check.

The SVG is inlined into the HTML rather than referenced with <img>, because an <img>-hosted
SVG is composited as an image and can lose its text layer.
"""
import pathlib
import subprocess
import sys

CHROME = r"C:\Program Files\Google\Chrome\Application\chrome.exe"
HERE = pathlib.Path(__file__).parent
SVG = HERE / "Fig1_dynbench_protocol.svg"

svg = SVG.read_text(encoding="utf-8")
svg = svg[svg.index("<svg"):]                       # drop the XML declaration

# Read the page size off the SVG. Hard-coding it silently crops the figure the moment the
# canvas changes -- which is exactly what happened when panel e was added.
import re
W_MM = float(re.search(r'width="([\d.]+)mm"', svg).group(1))
H_MM = float(re.search(r'height="([\d.]+)mm"', svg).group(1))
print(f"  page {W_MM} x {H_MM:.2f} mm")
html = HERE / "_print.html"
html.write_text(
    "<!doctype html><meta charset='utf-8'><style>"
    f"@page{{size:{W_MM}mm {H_MM:.4f}mm;margin:0}}"
    "html,body{margin:0;padding:0}svg{display:block}"
    f"</style>{svg}", encoding="utf-8")

url = html.resolve().as_uri()
common = [CHROME, "--headless", "--disable-gpu", "--no-sandbox"]

# The SVG's CSS box is its physical size: 180 mm = 680 CSS px at 96 dpi. So the raster DPI is
# set by the device scale factor, NOT by the window size -- a big window just adds white.
CSS_W, CSS_H = round(W_MM / 25.4 * 96), round(H_MM / 25.4 * 96)


def shot(name, dpi):
    s = dpi / 96
    subprocess.run(common + [f"--force-device-scale-factor={s:.4f}",
                             f"--window-size={CSS_W},{CSS_H}", "--hide-scrollbars",
                             "--screenshot=" + str(HERE / name), url], check=True, timeout=180)


subprocess.run(common + ["--force-device-scale-factor=1",
                         "--print-to-pdf=" + str(HERE / "Fig1_dynbench_protocol.pdf"),
                         "--no-pdf-header-footer", url], check=True, timeout=120)
shot("Fig1_dynbench_protocol_600dpi.png", 600)
shot("_preview.png", 200)
html.unlink()
for f in ("Fig1_dynbench_protocol.pdf", "Fig1_dynbench_protocol_600dpi.png", "_preview.png"):
    p = HERE / f
    print(f"  {f:38s} {p.stat().st_size/1024:8.1f} KB" if p.exists() else f"  {f} MISSING")
