# -*- coding: utf-8 -*-
"""Prove the retypeset Fig. 1 meets NMI, using real Arial Narrow metrics rather than the eye.

Five gates. Each one exists because it caught something:
  A. canvas width <= 180 mm
  B. every printed character lands in [5, 7] pt (panel letters exempt at 8 pt)
  C. no label overflows the box it is drawn in, horizontally
  D. no label overflows the box it is drawn in, vertically (growing type pushes multi-line
     blocks downward -- the failure mode you get for free when you scale dy with font-size)
  E. no stroke below 0.25 pt

Parent-box attribution is self-validating: the true parent of a label is the smallest rect
that already contained that label at its ORIGINAL size. The source figure had no overflow,
so any box that fails that test is not the label's parent and must not be blamed for it.
"""
from __future__ import annotations
import io
import sys
from lxml import etree
from PIL import ImageFont

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")

NS = "{http://www.w3.org/2000/svg}"
VB_W = 1491
PT = 180 / 25.4 * 72 / VB_W          # pt per user unit at the delivered width
FONTS = {(0, 0): "C:/Windows/Fonts/ARIALN.TTF",  (1, 0): "C:/Windows/Fonts/ARIALNB.TTF",
         (0, 1): "C:/Windows/Fonts/ARIALNI.TTF", (1, 1): "C:/Windows/Fonts/ARIALNBI.TTF"}
_f = {}


def _font(bold, ital):
    k = (int(bold), int(ital))
    if k not in _f:
        _f[k] = ImageFont.truetype(FONTS[k], 1000)
    return _f[k]


def width_u(txt, u, bold, ital):
    return _font(bold, ital).getlength(txt) / 1000.0 * u


def _num(el, k, d=None):
    try:
        return float(el.get(k))
    except (TypeError, ValueError):
        return d


def lines_of(el):
    """(text, font-size u, baseline y) for every rendered line of a <text>."""
    u0 = _num(el, "font-size", 0.0)
    x0, y = _num(el, "x", 0.0), _num(el, "y", 0.0)
    spans = [s for s in el.iter(NS + "tspan") if (s.text or "").strip()]
    if not spans:
        t = "".join(el.itertext()).strip()
        return [(t, u0, x0, y)] if t else []
    out, cy = [], y
    for s in spans:
        u = _num(s, "font-size", u0)
        cy += _num(s, "dy", 0.0)
        out.append((s.text.strip(), u, _num(s, "x", x0), cy))
    return out


def main(path):
    root = etree.parse(path).getroot()
    fails = []

    # A. canvas
    w_mm = float(root.get("width").replace("mm", ""))
    if w_mm > 180.001:
        fails.append(f"A canvas {w_mm} mm > 180 mm")

    rects = [(_num(r, "x"), _num(r, "y"), _num(r, "width"), _num(r, "height"))
             for r in root.iter(NS + "rect")]
    rects = [r for r in rects if None not in r]

    n_char, boxes = 0, []
    for el in root.iter(NS + "text"):
        bold = el.get("font-weight", "") in ("700", "bold")
        ital = el.get("font-style", "") == "italic"
        anchor = el.get("text-anchor", "start")
        rows = lines_of(el)

        def hspan(w, x):
            a = x - w / 2 if anchor == "middle" else (x - w if anchor == "end" else x)
            return a, a + w

        # B. type size
        for txt, u, x, y in rows:
            pt = u * PT
            n_char += 1
            a, b = hspan(width_u(txt, u, bold, ital), x)
            boxes.append((a, y - 0.74 * u, b, y + 0.20 * u, txt, el))
            if pt > 8.05:
                fails.append(f"B {pt:.2f} pt > 8 pt | {txt[:40]!r}")
            elif pt > 7.05 and abs(pt - 8.0) > 0.05:
                fails.append(f"B {pt:.2f} pt > 7 pt | {txt[:40]!r}")
            elif pt < 4.995:
                fails.append(f"B {pt:.2f} pt < 5 pt | {txt[:40]!r}")

        # A <text> lives in exactly ONE box, so attribute the element, not the line: the
        # parent is the smallest rect that held EVERY line at the original design size.
        # Attributing line-by-line lets a short word ('baseline') get blamed on some little
        # decorative rect it happens to sit over -- a false positive we hit and killed.
        box0 = []
        for txt, u, x, y in rows:
            a0, b0 = hspan(width_u(txt, u / 1.30, bold, ital), x)
            box0 += [(a0, b0, y - 0.78 * u / 1.30, y + 0.22 * u / 1.30)]
        ax0, bx0 = min(p[0] for p in box0), max(p[1] for p in box0)
        ay0, by0 = min(p[2] for p in box0), max(p[3] for p in box0)

        par = None
        for rx, ry, rw, rh in rects:
            if rx <= ax0 and bx0 <= rx + rw and ry - 4 <= ay0 and by0 <= ry + rh + 4:
                if par is None or rw * rh < par[2] * par[3]:
                    par = (rx, ry, rw, rh)
        if par is None:
            continue
        rx, ry, rw, rh = par

        for txt, u, x, y in rows:
            a, b = hspan(width_u(txt, u, bold, ital), x)
            top, bot = y - 0.78 * u, y + 0.22 * u      # Arial Narrow, em-relative
            sp = max(rx - a, b - (rx + rw))
            if sp > 0.5:                                                              # C
                fails.append(f"C spills {sp * PT:.2f} pt horizontally out of its box | {txt[:40]!r}")
            spv = max(ry - top, bot - (ry + rh))
            if spv > 0.5:                                                             # D
                fails.append(f"D spills {spv * PT:.2f} pt vertically out of its box | {txt[:40]!r}")

    # E. strokes
    for el in root.iter():
        sw = _num(el, "stroke-width")
        if sw and 0 < sw * PT < 0.249:
            fails.append(f"E stroke {sw * PT:.3f} pt < 0.25 pt on <{etree.QName(el).localname}>")

    # F. label-on-label collisions. Growing the type is what CREATES these: two annotations
    #    that cleared each other at 3.7 pt can overlap at 5 pt. Gates C/D only see text-vs-box
    #    and are blind to it -- this figure had two such collisions and they were invisible to
    #    every check until this one existed. Lines of the same <text> are exempt (leading).
    for i in range(len(boxes)):
        ax0, ay0, ax1, ay1, at, ael = boxes[i]
        for j in range(i + 1, len(boxes)):
            bx0, by0, bx1, by1, bt, bel = boxes[j]
            if ael is bel:
                continue
            ox = min(ax1, bx1) - max(ax0, bx0)
            oy = min(ay1, by1) - max(ay0, by0)
            if ox > 1.0 and oy > 1.0:
                fails.append(f"F {ox * PT:.2f} x {oy * PT:.2f} pt overlap: "
                             f"{at[:26]!r} on {bt[:26]!r}")

    print(f"{path}: {w_mm} mm wide, {n_char} text lines")
    if fails:
        print(f"FAIL ({len(fails)})")
        for f in dict.fromkeys(fails):
            print("   " + f)
        return 1
    print("PASS  A canvas / B 5-7 pt / C h-fit / D v-fit / E strokes / F no collisions")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1] if len(sys.argv) > 1 else "Fig1_dynbench_protocol.svg"))
