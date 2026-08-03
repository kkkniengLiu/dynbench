# -*- coding: utf-8 -*-
"""Make the Figma Fig. 1 NMI-compliant WITHOUT redrawing it.

The Figma export is a good figure with one disqualifying flaw: it was designed on a pixel
canvas and exported at 183 mm, so 1 user unit = 0.348 pt and its body text lands at
3.3-4.9 pt. NMI requires 5-7 pt. Nothing about the artwork is wrong; only the type is.

So we retypeset in place. The SVG carries live <text> (93 elements, no outlined glyphs), so
every fix below is a targeted attribute edit on the original file -- the drawing itself is
never re-authored, and any element we do not name is passed through byte-for-byte.

  1. canvas 183 -> 180 mm (NMI double-column max)
  2. every font-size remapped into [5, 7] pt; panel letters pinned to 8 pt
  3. tspan dy (line spacing) scaled with its own font so grown lines cannot collide
  4. hairlines 0.62 u (0.21 pt) raised to 0.25 pt, the NMI minimum stroke
  5-10. the six places where bigger type no longer fits the layout it was designed around

Steps 5-10 are the whole cost of the uplift, and every one of them was found by measuring
against real Arial Narrow metrics, not by looking: three labels overflow their box, one
label collides with another, and one note ends up flush against its border. Each fix says
what it measured and why the alternative was ruled out. Verified by qa_fig1.py (6 gates).
"""
from __future__ import annotations
from pathlib import Path
from lxml import etree

HERE = Path(__file__).resolve().parent
SRC = HERE.parent / "figma_native_v3" / "Fig1_dynbench_protocol.svg"
DST = HERE / "Fig1_dynbench_protocol.svg"

NS = "{http://www.w3.org/2000/svg}"
VB_W = 1491                      # viewBox width, unchanged: we rescale type, not geometry
PT_OLD = 183 / 25.4 * 72 / VB_W  # 0.3479 pt per unit, as exported
PT_NEW = 180 / 25.4 * 72 / VB_W  # 0.3422 pt per unit, at the NMI width
MIN_STROKE_U = 0.25 / PT_NEW     # 0.25 pt floor -> 0.73 u

CHIP_X0, CHIP_X1 = 1300.0, 1471.0   # the L4 column box; the chips live inside it


def target_pt(old_pt: float) -> float:
    """Monotone remap of the design's type scale into the NMI band.

    Monotone matters: the figure's visual hierarchy (letter > title > body > annotation)
    has to survive, so we compress the range rather than clamp it -- clamping would
    collapse three distinct annotation sizes onto one and flatten the hierarchy.
    """
    if old_pt >= 13.0:            # panel letters a/b/c/d, 39 u
        return 8.0
    if old_pt >= 7.5:             # panel titles + the kinetic-pass headline, already over 7 pt
        return 7.0
    return 5.0 + (old_pt - 3.31) * (6.9 - 5.0) / (6.96 - 3.31)


def _num(el, k):
    try:
        return float(el.get(k))
    except (TypeError, ValueError):
        return None


def _xs(el):
    return [v for v in (_num(el, k) for k in ("x", "cx", "x1", "x2")) if v is not None]


def _ys(el):
    return [v for v in (_num(el, k) for k in ("y", "cy", "y1", "y2")) if v is not None]


def resize(el, attr="font-size"):
    u_old = float(el.get(attr))
    u_new = target_pt(u_old * PT_OLD) / PT_NEW
    el.set(attr, f"{u_new:.3f}")
    return u_new / u_old          # growth factor, for the dy that belongs to this run


def main():
    tree = etree.parse(SRC)
    root = tree.getroot()

    # Display terminology follows the manuscript. The public JSON field remains
    # ``realdyn`` for backward compatibility, but that implementation key does not
    # belong in the reader-facing protocol schematic.
    replacements = {
        "L3 kinetics = NA by task; realdyn = NA by task":
            "L3 kinetics = NA by task; kinetic pass = NA by task",
        "physical validity": "geometric and fluctuation",
        "realdyn": "kinetic pass",
        "realdyn = NA by task": "kinetic pass = NA by task",
    }
    counts = {old: 0 for old in replacements}
    for el in root.iter():
        if el.text in replacements:
            counts[el.text] += 1
            el.text = replacements[el.text]
    expected = {old: 1 for old in replacements}
    if counts != expected:
        raise RuntimeError(f"terminology anchors moved: {counts}, expected {expected}")

    # The full Layer-4 descriptor needs two lines at the 5-pt production floor.
    # Keeping it on one line overflows the fixed column by about 4 pt.
    l4_span = next(
        (el for el in root.iter(NS + "tspan")
         if el.text == "geometric and fluctuation"), None)
    if l4_span is None:
        raise RuntimeError("Layer-4 descriptor anchor moved")
    l4_text = l4_span.getparent()
    l4_text.set("y", "134")
    l4_tail = etree.Element(NS + "tspan")
    l4_tail.set("x", l4_span.get("x"))
    l4_tail.set("dy", "18")
    l4_tail.text = "admissibility"
    l4_text.append(l4_tail)

    root.set("width", "180.0mm")                                     # 1
    root.set("height", f"{129.4869 * 180 / 183:.4f}mm")

    for txt in root.iter(NS + "text"):                               # 2 + 3
        k_parent = resize(txt) if txt.get("font-size") else 1.0
        for sp in txt.iter(NS + "tspan"):
            k = resize(sp) if sp.get("font-size") else k_parent
            if sp.get("dy") and float(sp.get("dy")) != 0:
                sp.set("dy", f"{float(sp.get('dy')) * k:.3f}")

    for el in root.iter():                                           # 4
        sw = el.get("stroke-width")
        if sw and 0 < float(sw) < MIN_STROKE_U:
            el.set("stroke-width", f"{MIN_STROKE_U:.2f}")

    # 5. L4 chips. INVALID_GEOMETRY at 5.3 pt needs 130 u of label room but the chip offers
    #    only 108 u. The chips (1310..1460) sit inside a 1300..1471 column, so 20 u is going
    #    unused; take it, and buy the remainder by shrinking the icon and closing the gap.
    ICON_R, ICON_CX, ICON_R0, ICON_CX0 = 11.5, 1316.5, 15.0, 1328.0
    s = ICON_R / ICON_R0
    for y0 in (207.0, 254.0, 301.0):
        cy = y0 + 19.5
        icons = []
        for el in list(root.iter()):
            xs, ys = _xs(el), _ys(el)
            if not xs or not ys:
                continue
            if not (CHIP_X0 <= min(xs) < 1350.0 and y0 - 1 <= min(ys) <= y0 + 40.0):
                continue                                  # <- x lower bound keeps the L3
            if el.tag == NS + "rect" and el.get("width") == "150":   #    state graph out
                el.set("x", "1304")
                el.set("width", "163")
            elif el.tag != NS + "text":
                icons.append(el)
        if icons:
            parent = icons[0].getparent()
            g = etree.Element(NS + "g")
            g.set("transform", f"translate({ICON_CX - s * ICON_CX0:.3f},{cy * (1 - s):.3f}) "
                               f"scale({s:.4f})")
            parent.insert(list(parent).index(icons[0]), g)   # keep the original draw order
            for el in icons:
                g.append(el)

    for txt in root.iter(NS + "text"):
        if txt.get("x") == "1352":                    # the three chip labels
            txt.set("x", "1334")

    # 6. The left baseline label is wider than the space between its dot and the panel edge.
    #    Use an equivalent compact form and offset the label 12 u to retain a clear margin.
    baseline_label = _find_text(root, at=(88.0, 661.0))
    for span in baseline_label.iter(NS + "tspan"):
        if span.text == "trivial or reference baseline":
            span.text = "trivial/reference baseline"
    _shift_text(root, at=(88.0, 661.0), dx=12.0)

    # 7. The dashed i.i.d. note is 5 lines centred in a 113 u box and, grown, its longest line
    #    wants 1.4 u more than that. Pin it to the 5.0 pt floor -- it is a secondary
    #    annotation, and the floor is compliant. Vertically it is 1.2 u proud of the box, and
    #    it was already 0.4 u proud in the source, with 11 u of dead space above it. Spend
    #    that space rather than shrinking the type further. (Fix 9 then gives it side margin.)
    _pin_pt(root, at=(667.5, 609.0), pt=5.0)
    _shift_y(root, at=(667.5, 609.0), dy=-3.0)

    # 8. Growing the type made the italic 'interpretation depends on metric direction' note
    #    (x 509..602) collide with the 'replicate-derived / reference / noise floor' label
    #    below it -- its 3rd line lands at y=656 while that label's ascenders reach up to
    #    649. It cannot move right: the corridor to the dashed box is 65 u and the note is
    #    93 u wide. So move it up. Block bottom is y+37.8 and must clear 649.4, so y < 610.6.
    _shift_y(root, at=(556.0, 621.0), dy=-12.0)

    # 9. With the type grown, the i.i.d. note fills its dashed box edge to edge -- 0.4 u of
    #    margin, which reads as text sitting ON the border. The border is ~40 hand-drawn line
    #    segments, not a rect, so widen it by scaling those segments about the box centre;
    #    the <text> is not in the group and keeps its size and centring. Room to grow: the
    #    italic note ends at 602.5 on the left, the row box at 734 on the right.
    _widen_dashed_box(root, cx=667.5, x0=611.0, x1=724.0, y0=589.0, y1=680.0, half=60.0)

    # 10. The 4-line 'order-destroyed baseline' block grows ~34% taller with its type and drops
    #    2 u through the bottom of row 2 (696..831). Rows are only 5-7 u apart, so there is no
    #    room to grow the box or shift the row. Tighten this block's leading from 1.12 em to
    #    1.04 em instead -- normal for a Nature annotation stack, and it clears the box.
    _set_leading(root, at=(88.0, 777.0), dy=16.3)   # a different block from fix 6, same x

    tree.write(DST, xml_declaration=True, encoding="utf-8")
    print(f"wrote {DST}")


H_NEW = 1300                   # extended canvas height, in user units (was 1055)

INK, GREY, BLUE = "#111111", "#6E7378", "#174F8A"
GREEN, PURPLE, RED, RULE = "#2C7A5A", "#76518C", "#B33E3E", "#C7C9CC"

# dynbench/protocol.py :: verdict_for_metric(T, M, O, S, sat_tol=0.1, learn_tol=0.15).
# ORDER IS LOAD-BEARING and this is why the panel is a ladder, not a three-zone axis: the
# code tests `model_closure >= 0.6 * ou_closure` BEFORE `model_closure < 0.15`. When the
# ceiling is weak (ou_closure between 0.15 and 0.25) a model_closure of, say, 0.14 is
# therefore MODEL-OK, not MODEL-FAILS. An axis with a fixed 0.15 boundary would draw that
# case wrong. Rungs are (test, outcome-if-yes, colour, note).
#
# NOTE the asymmetry, which is easy to get wrong and which we did get wrong: only SATURATED
# leaves the denominator (leaderboard.py: informative = total - sat). DATA-LIMITED stays in
# it and is not a pass, so it counts AGAINST the model even though the finding is about the
# data. Labelling both of them "not scored" would be false.
LADDER = [
    ("gap ≤ 0.1 × scale",             "SATURATED",    GREY,  "not informative — excluded"),
    ("closure(O) < 0.15",             "DATA-LIMITED", GREY,  "reference unresolved"),
    ("closure(M) ≥ 0.6 × closure(O)", "MODEL-OK",     GREEN, ""),
    ("closure(M) < 0.15",             "MODEL-FAILS",  RED,   ""),
]
FALLTHROUGH = ("MODEL-LIMITED", PURPLE)


def _el(parent, tag, **kw):
    e = etree.SubElement(parent, NS + tag)
    for k, v in kw.items():
        e.set(k.replace("_", "-"), str(v))
    return e


def _text(parent, x, y, s, pt, *, bold=False, anchor="middle", fill=INK, italic=False):
    t = _el(parent, "text", x=f"{x:.1f}", y=f"{y:.1f}",
            font_family="'Arial Narrow', Arial, Helvetica, sans-serif",
            font_size=f"{pt / PT_NEW:.3f}", font_weight="700" if bold else "400",
            fill=fill, text_anchor=anchor, letter_spacing="0")
    if italic:
        t.set("font-style", "italic")
    t.text = s
    return t


def add_panel_e(root):
    """Panel e: the per-metric verdict ladder, drawn to the same spec as panels a-d.

    The Figma figure stops at calibration and never shows how a model score is turned into a
    verdict, so the thresholds lived only in Methods. Add them, in the code's own order, and
    include MODEL-LIMITED -- there are five outcomes, not four.
    """
    for r in root.iter(NS + "rect"):                       # grow the frame
        if _num(r, "width") == 1491.0:
            r.set("height", str(H_NEW))
        elif _num(r, "width") == 1487.0:
            r.set("height", str(H_NEW - 4))
    root.set("viewBox", f"0 0 {VB_W} {H_NEW}")
    root.set("height", f"{180.0 / VB_W * H_NEW:.4f}mm")

    g = etree.SubElement(root, NS + "g")
    Y = 1055.0                                             # the c/d | e divider
    _el(g, "line", x1=1, y1=Y, x2=1490, y2=Y, stroke=RULE, stroke_width=2.4)
    _text(g, 16, Y + 39, "e", 8.0, bold=True, anchor="start")
    _text(g, 65, Y + 36, "Per-metric verdict", 7.0, bold=True, anchor="start")
    # XML collapses runs of spaces, so separate these with a middot rather than whitespace --
    # padded spaces render as a single space and the definitions run into each other.
    _text(g, 1475, Y + 36, "gap = T − S · closure(x) = (T − x) / gap · "
                           "scale = max(|T|, |S|, |O|)", 5.1, anchor="end", fill=GREY)
    _text(g, 1475, Y + 56, "T trivial baseline · M model · O class-specific reference · "
                           "S replicate noise floor", 5.1, anchor="end", fill=GREY)

    W_, GAP = 250.0, 52.0                                  # 5 columns across 16..1474
    y_test, y_out, h = Y + 78, Y + 153, 40.0
    for i, (test, outcome, col, note) in enumerate(LADDER):
        x = 16 + i * (W_ + GAP)
        cx = x + W_ / 2
        _el(g, "rect", x=x, y=y_test, width=W_, height=h, rx=7,
            fill="white", stroke=BLUE, stroke_width=1.2)
        _text(g, cx, y_test + 25, test, 5.5, fill=BLUE)
        _el(g, "line", x1=x + W_, y1=y_test + h / 2, x2=x + W_ + GAP - 4,
            y2=y_test + h / 2, stroke=INK, stroke_width=1.2, marker_end="url(#arrowBlack)")
        _text(g, x + W_ + GAP / 2, y_test + h / 2 - 6, "no", 5.1, fill=INK)

        _el(g, "line", x1=cx, y1=y_test + h, x2=cx, y2=y_out - 4,
            stroke=col, stroke_width=1.2, marker_end=f"url(#arrow{'Green' if col == GREEN else 'Red' if col == RED else 'Black'})")
        _text(g, cx - 8, y_test + h + 22, "yes", 5.1, anchor="end", fill=col)
        _el(g, "rect", x=x, y=y_out, width=W_, height=h + 8, rx=7,
            fill="white", stroke=col, stroke_width=1.4)
        _text(g, cx, y_out + (22 if note else 29), outcome, 6.0, bold=True, fill=col)
        if note:
            _text(g, cx, y_out + 40, note, 5.1, italic=True, fill=col)

    x = 16 + 4 * (W_ + GAP)                                # the fall-through terminal
    tok, col = FALLTHROUGH
    _el(g, "rect", x=x, y=y_test, width=W_, height=h, rx=7,
        fill="white", stroke=col, stroke_width=1.4)
    _text(g, x + W_ / 2, y_test + 26, tok, 6.0, bold=True, fill=col)

    # How the five outcomes aggregate (dynbench/leaderboard.py: _PASS = {"MODEL-OK"}). This is
    # the first thing a referee will ask of a five-outcome ladder, so it belongs on the figure
    # and not only in Methods: MODEL-LIMITED is 9.1% of all verdicts on the frozen board and
    # it counts against a model, not for it.
    _text(g, 16, y_out + 84,
          "Layer score and kinetic pass count MODEL-OK as the only pass. SATURATED metrics leave "
          "the denominator; DATA-LIMITED and MODEL-LIMITED stay in it and count against the "
          "model.", 5.3, anchor="start", fill=INK)


def _find_text(root, at):
    for txt in root.iter(NS + "text"):
        tx, ty = _num(txt, "x"), _num(txt, "y")
        if tx is not None and ty is not None and abs(tx - at[0]) < 0.6 and abs(ty - at[1]) < 0.6:
            return txt
    raise LookupError(f"no <text> at {at} -- the source moved; fix the anchor, don't skip it")


def _pin_pt(root, at, pt):
    """Force one text run (and its spans) to an exact printed size, leading in step.

    Spans without their own font-size inherit the parent's, so they must still take the
    parent's shrink factor on their dy -- otherwise the type shrinks and the leading does not.
    """
    txt = _find_text(root, at)
    u = pt / PT_NEW
    k_parent = u / float(txt.get("font-size"))
    txt.set("font-size", f"{u:.3f}")
    for sp in txt.iter(NS + "tspan"):
        k = k_parent
        if sp.get("font-size"):
            k = u / float(sp.get("font-size"))
            sp.set("font-size", f"{u:.3f}")
        if sp.get("dy") and float(sp.get("dy")) != 0:
            sp.set("dy", f"{float(sp.get('dy')) * k:.3f}")


def _widen_dashed_box(root, cx, x0, x1, y0, y1, half):
    """Scale a segment-drawn dashed border about its centre, leaving its label alone."""
    s = half / ((x1 - x0) / 2)
    segs = [el for el in root.iter()
            if el.tag in (NS + "line", NS + "rect")
            and all(x0 - 6 <= v <= x1 + 6 for v in _xs(el))
            and all(y0 - 6 <= v <= y1 + 6 for v in _ys(el))
            and _xs(el) and _ys(el)]
    if not segs:
        raise LookupError("dashed box segments not found -- fix the anchor, don't skip it")
    for el in segs:
        if el.tag == NS + "rect":                 # the white backing rect: resize in place,
            el.set("x", f"{cx - half:.1f}")       # it is what the QA treats as the parent box
            el.set("width", f"{2 * half:.1f}")
            continue
        for k in ("x1", "x2"):
            el.set(k, f"{cx + s * (_num(el, k) - cx):.2f}")


def _shift_y(root, at, dy):
    txt = _find_text(root, at)
    txt.set("y", f"{_num(txt, 'y') + dy:.1f}")


def _set_leading(root, at, dy):
    txt = _find_text(root, at)
    for sp in txt.iter(NS + "tspan"):
        if sp.get("dy") and float(sp.get("dy")) != 0:
            sp.set("dy", f"{dy:.2f}")


def _shift_text(root, at, dx):
    x, y = at
    for txt in root.iter(NS + "text"):
        tx, ty = _num(txt, "x"), _num(txt, "y")
        if tx is None or ty is None:
            continue
        if abs(tx - x) < 0.6 and abs(ty - y) < 0.6:
            txt.set("x", f"{x + dx:.1f}")
            for sp in txt.iter(NS + "tspan"):
                if sp.get("x"):
                    sp.set("x", f"{x + dx:.1f}")


if __name__ == "__main__":
    main()
