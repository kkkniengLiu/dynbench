"""Layout audit using matplotlib's REAL font metrics.

The previous SVG-parsing check estimated glyph width as 0.55 * font-size * n_chars and
handled one <text> element at a time. It under-measured, ignored multi-line labels, and
reported a clean bill of health for figures whose labels visibly collided in print.

This module instead asks the renderer for each Text artist's actual window extent, so the
boxes it compares are the boxes that get drawn. Import `audit` and call it on a finished
figure, before saving.
"""
from __future__ import annotations

import math

_SKIP = {"", " "}


def _boxes(fig):
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    out = []

    def add(t, where):
        try:
            s = t.get_text()
        except AttributeError:
            return
        if not s or s in _SKIP or not t.get_visible():
            return
        rot = abs(float(t.get_rotation() or 0.0)) % 180.0
        if min(rot, 180.0 - rot) > 1.0:      # rotated text: an axis-aligned box is meaningless
            return
        try:
            bb = t.get_window_extent(renderer=r)
        except Exception:
            return
        if bb.width <= 0 or bb.height <= 0:
            return
        out.append((s.replace("\n", " / ")[:38], bb, where))

    for t in fig.texts:
        add(t, "figure")
    for i, ax in enumerate(fig.get_axes()):
        for t in ax.texts:
            add(t, f"ax{i}")
        # a schematic axes has axis("off"): its tick artists still exist but draw nothing
        if getattr(ax, "axison", True):
            for t in list(ax.get_xticklabels()) + list(ax.get_yticklabels()):
                add(t, f"ax{i}.tick")
            add(ax.xaxis.label, f"ax{i}.xlabel")
            add(ax.yaxis.label, f"ax{i}.ylabel")
        add(ax.title, f"ax{i}.title")
        lg = ax.get_legend()
        if lg is not None:
            for t in lg.get_texts():
                add(t, f"ax{i}.legend")
    for lg in fig.legends:
        for t in lg.get_texts():
            add(t, "fig.legend")
    return out


def _ov(a, b):
    ix = min(a.x1, b.x1) - max(a.x0, b.x0)
    iy = min(a.y1, b.y1) - max(a.y0, b.y0)
    if ix <= 0 or iy <= 0:
        return 0.0
    small = min(a.width * a.height, b.width * b.height)
    return (ix * iy) / small if small else 0.0


def audit(fig, stem, thresh=0.10, pad=1.0):
    """Return a list of problem strings; empty means the layout is clean."""
    bs = _boxes(fig)
    W, H = fig.canvas.get_width_height()
    probs = []
    for i in range(len(bs)):
        for j in range(i + 1, len(bs)):
            f = _ov(bs[i][1], bs[j][1])
            if f > thresh:
                probs.append(f"OVERLAP {f:.0%}  '{bs[i][0]}' <-> '{bs[j][0]}'")
    for s, bb, where in bs:
        if bb.x0 < -pad or bb.y0 < -pad or bb.x1 > W + pad or bb.y1 > H + pad:
            probs.append(f"CLIPPED  '{s}'  ({where})")
    tag = "CLEAN" if not probs else f"{len(probs)} PROBLEM(S)"
    print(f"    [audit] {stem:32s} texts={len(bs):3d}  {tag}")
    for p in probs[:10]:
        print(f"       - {p}")
    return probs


def nmi_compliance(fig, stem):
    """Nature Machine Intelligence figure rules, enforced rather than remembered.

    - saved at a MAXIMUM width of 180 mm (not Nature's 183 mm double column)
    - 5-7 pt sans-serif for standard text labelling

    Panel letters are exempt from the 7 pt ceiling: they are not 'standard text labelling'
    and the house style sets them in bold at ~8 pt.
    """
    probs = []
    w_mm = fig.get_size_inches()[0] * 25.4
    if w_mm > 180.05:
        probs.append(f"WIDTH  {w_mm:.1f} mm exceeds the 180 mm NMI maximum")

    small, big = [], []
    for t, _bb, _where in _boxes(fig):
        pass
    fig.canvas.draw()
    for tx in _all_texts(fig):
        s_ = (tx.get_text() or "").strip()
        if not s_ or not tx.get_visible():
            continue
        fs = tx.get_fontsize()
        if len(s_) <= 2 and tx.get_fontweight() in ("bold", 700):   # panel letter
            continue
        if fs < 5.0:
            small.append((s_[:22], fs))
        elif fs > 7.0:
            big.append((s_[:22], fs))
    for s_, fs in small[:6]:
        probs.append(f"FONT   {fs:.1f} pt < 5 pt floor: '{s_}'")
    for s_, fs in big[:6]:
        probs.append(f"FONT   {fs:.1f} pt > 7 pt ceiling: '{s_}'")

    tag = "OK" if not probs else f"{len(probs)} ISSUE(S)"
    print(f"    [nmi]   {stem:32s} width={w_mm:5.1f}mm  {tag}")
    for x in probs[:8]:
        print(f"       - {x}")
    return probs


def _all_texts(fig):
    out = list(fig.texts)
    for ax in fig.get_axes():
        out += list(ax.texts)
        if getattr(ax, "axison", True):
            out += list(ax.get_xticklabels()) + list(ax.get_yticklabels())
            out += [ax.xaxis.label, ax.yaxis.label]
        out += [ax.title]
        lg = ax.get_legend()
        if lg is not None:
            out += list(lg.get_texts())
            if lg.get_title() is not None:
                out.append(lg.get_title())
    for lg in fig.legends:
        out += list(lg.get_texts())
    return out


def boxfit(fig, stem, pad_px=1.5):
    """Every label must fit inside the box it is drawn in.

    The overlap audit compares text against text and against the canvas; it never asked whether
    a label stays inside its own rounded rectangle. That is how Fig 1 shipped with the Layer-4
    chip's text running out through the right-hand border.

    For each rounded box we take the texts whose centre lies inside it, and require the whole
    text bbox to lie inside too.
    """
    from matplotlib.patches import FancyBboxPatch
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    probs = []
    for ax in fig.get_axes():
        boxes = [p for p in ax.patches if isinstance(p, FancyBboxPatch)]
        if not boxes:
            continue
        texts = [t for t in ax.texts if (t.get_text() or "").strip() and t.get_visible()]
        for bx in boxes:
            bb = bx.get_window_extent(renderer=r)
            for t in texts:
                tb = t.get_window_extent(renderer=r)
                cx, cy = (tb.x0 + tb.x1) / 2, (tb.y0 + tb.y1) / 2
                if not (bb.x0 <= cx <= bb.x1 and bb.y0 <= cy <= bb.y1):
                    continue                       # not this box's label
                dx = max(bb.x0 + pad_px - tb.x0, tb.x1 - (bb.x1 - pad_px))
                dy = max(bb.y0 + pad_px - tb.y0, tb.y1 - (bb.y1 - pad_px))
                if dx > 0 or dy > 0:
                    side = []
                    if bb.x0 + pad_px - tb.x0 > 0:
                        side.append(f"left {bb.x0 + pad_px - tb.x0:.1f}px")
                    if tb.x1 - (bb.x1 - pad_px) > 0:
                        side.append(f"right {tb.x1 - (bb.x1 - pad_px):.1f}px")
                    if bb.y0 + pad_px - tb.y0 > 0:
                        side.append(f"bottom {bb.y0 + pad_px - tb.y0:.1f}px")
                    if tb.y1 - (bb.y1 - pad_px) > 0:
                        side.append(f"top {tb.y1 - (bb.y1 - pad_px):.1f}px")
                    probs.append(f"OUTSIDE-BOX  '{t.get_text()[:28]}' overflows: "
                                 + ", ".join(side))
    tag = "OK" if not probs else f"{len(probs)} OVERFLOW(S)"
    print(f"    [box]   {stem:32s} {tag}")
    for x in probs[:8]:
        print(f"       - {x}")
    return probs


def boxbounds(fig, stem, pad=0.0):
    """Every rounded box must fit inside its own axes.

    Fig 1's Layer-4 chip was laid out at x0 + 4*w + 3*gap = 1.002 on an axes whose xlim is
    (0, 1): the chip's right border fell outside the axes and was clipped away, so the box
    printed with a missing edge. Nothing in the text checks could see that.
    """
    from matplotlib.patches import FancyBboxPatch
    probs = []
    for i, ax in enumerate(fig.get_axes()):
        (x0, x1), (y0, y1) = ax.get_xlim(), ax.get_ylim()
        lo_y, hi_y = min(y0, y1), max(y0, y1)
        for p in ax.patches:
            if not isinstance(p, FancyBboxPatch):
                continue
            bx, by = p.get_x(), p.get_y()
            bw, bh = p.get_width(), p.get_height()
            if bx < x0 - pad or bx + bw > x1 + pad or by < lo_y - pad or by + bh > hi_y + pad:
                probs.append(f"BOX-OUTSIDE-AXES  ax{i}: box spans "
                             f"x[{bx:.3f},{bx+bw:.3f}] y[{by:.3f},{by+bh:.3f}] "
                             f"but axes are x[{x0:.2f},{x1:.2f}] y[{lo_y:.2f},{hi_y:.2f}]")
    tag = "OK" if not probs else f"{len(probs)} CLIPPED BOX(ES)"
    print(f"    [bnds]  {stem:32s} {tag}")
    for x in probs[:6]:
        print(f"       - {x}")
    return probs
