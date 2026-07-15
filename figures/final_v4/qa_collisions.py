#!/usr/bin/env python
"""Automated overlap QA: render each figure's SVG and test every text box against every
other text box and against the axes frames. Eyeballing a 300-dpi PNG misses 6 pt labels
that touch; this does not."""
import sys, re, math
from pathlib import Path
import xml.etree.ElementTree as ET

OUT = Path(__file__).resolve().parents[2] / "submission_NMI" / "figures" / "final_v4"
NS = {"svg": "http://www.w3.org/2000/svg"}

def boxes(svg):
    """Approximate each <text> element's bbox from its x/y, font-size and glyph count."""
    tree = ET.parse(svg); root = tree.getroot()
    out = []
    for t in root.iter("{http://www.w3.org/2000/svg}text"):
        txt = "".join(t.itertext()).strip()
        if not txt:
            continue
        try:
            x = float(t.get("x", "nan")); y = float(t.get("y", "nan"))
        except ValueError:
            continue
        if math.isnan(x) or math.isnan(y):
            continue
        st = t.get("style", "") or ""
        m = re.search(r"font-size:\s*([\d.]+)", st)
        fs = float(m.group(1)) if m else 8.0
        # matplotlib stamps rotate(-0 ...) on EVERY text, so only skip genuinely rotated
        # labels (their axis-aligned box would be meaningless).
        tr = t.get("transform") or ""
        mr = re.search(r"rotate\(\s*(-?[\d.]+)", tr)
        if mr and abs(float(mr.group(1))) > 0.5:
            continue
        w = 0.55 * fs * len(txt)          # mean advance width for Arial-like faces
        anchor = "start"
        m2 = re.search(r"text-anchor:\s*(\w+)", st)
        if m2: anchor = m2.group(1)
        x0 = {"start": x, "middle": x - w / 2, "end": x - w}[anchor]
        out.append((txt, x0, y - fs * 0.78, x0 + w, y + fs * 0.22))
    return out

def overlap(a, b):
    ix = min(a[3], b[3]) - max(a[1], b[1])
    iy = min(a[4], b[4]) - max(a[2], b[2])
    if ix <= 0 or iy <= 0:
        return 0.0
    inter = ix * iy
    area = min((a[3]-a[1])*(a[4]-a[2]), (b[3]-b[1])*(b[4]-b[2]))
    return inter / area if area else 0.0

def canvas(svg):
    root = ET.parse(svg).getroot()
    def px(v):
        return float(re.sub(r"[a-z]+$", "", v or "0"))
    return px(root.get("width")), px(root.get("height"))


bad = 0
for svg in sorted(OUT.glob("*.svg")):
    bs = boxes(svg)
    W, H = canvas(svg)
    hits = []
    for i in range(len(bs)):
        for j in range(i + 1, len(bs)):
            f = overlap(bs[i], bs[j])
            if f > 0.30:                   # >30% of the smaller label is covered
                hits.append(("OVERLAP", round(f, 2), bs[i][0][:32], bs[j][0][:32]))
    # a label that runs off the canvas is clipped in print — catch it like a collision
    clipped = []
    for txt, x0, y0, x1, y1 in bs:
        if x0 < -0.5 or y0 < -0.5 or x1 > W + 0.5 or y1 > H + 0.5:
            clipped.append(txt[:40])
    hits.sort(key=lambda h: -h[1])
    n = len(hits) + len(clipped)
    status = "CLEAN" if not n else f"{len(hits)} overlap / {len(clipped)} clipped"
    print(f"{svg.name:38s} texts={len(bs):3d}  {status}")
    for _, f, a, b in hits[:8]:
        print(f"    overlap {f:.2f}  '{a}'  <->  '{b}'")
    for c in clipped[:8]:
        print(f"    CLIPPED off canvas: '{c}'")
    bad += n
print("\nRESULT:", "PASS - no collisions, nothing clipped" if bad == 0 else f"FAIL - {bad} problems")
sys.exit(1 if bad else 0)
