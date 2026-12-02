"""Figure S2E as an editable PowerPoint figure: GSK3326595 10-day Horizon waterfall, all 129 cell lines.

Same layout, colours and fonts as the submitted panel (bars on a log10 axis from 10^0, MTAP WT blue, MTAP null orange),
drawn as native shapes in one group so that every bar, tick and label can be edited in PowerPoint.
The axis is extended to 10^-2.5 so that FADU (GI50 0.0038 uM) and NCIH520 (0.0043 uM) are drawn.
Input: output/figure_S2E_GSK3326595_table.tsv (figure_S2_code.R).  Output: output/figure_S2E_GSK3326595_editable.pptx
"""
import numpy as np
import pandas as pd
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_CONNECTOR, MSO_SHAPE
from pptx.enum.text import MSO_ANCHOR, PP_ALIGN
from pptx.oxml.ns import qn
from pptx.util import Emu, Pt

PX = 6096                    # EMU per pixel of the submitted 579 x 214 px (150 dpi) panel image
X_AXIS, Y_BASE, DECADE = 36.0, 121.5, 36.5   # y-axis x, y of 10^0, pixels per log10 decade
BAR_X0, BAR_W = 35.5, 4.16
Y_TOP_TICK = 48.5
AXIS_END = 2.5               # axis drawn down to 10^-2.5
BLUE, ORANGE = RGBColor(0x00, 0x00, 0xFF), RGBColor(0xFC, 0x6A, 0x08)
GREY, AXIS = RGBColor(0x59, 0x59, 0x59), RGBColor(0x23, 0x26, 0x26)
OX, OY = 0.9, 0.55           # panel origin on the slide (in)

d = pd.read_csv("output/figure_S2E_GSK3326595_table.tsv", sep="\t")
d = d.sort_values("GI50", ascending=False, kind="stable").reset_index(drop=True)
n = len(d)
y_of = lambda v: Y_BASE - DECADE * np.log10(v)  # noqa: E731

prs = Presentation()
prs.slide_width, prs.slide_height = Emu(int(5.3 * 914400)), Emu(int(2.6 * 914400))
slide = prs.slides.add_slide(prs.slide_layouts[6])
g = slide.shapes.add_group_shape()
g.name = "Figure S2E GSK3326595"
ox, oy = int(OX * 914400), int(OY * 914400)
px = lambda v: int(round(v * PX))  # noqa: E731


def rect(x0, y0, x1, y1, fill, name):
    s = g.shapes.add_shape(MSO_SHAPE.RECTANGLE, ox + px(x0), oy + px(y0), px(x1) - px(x0), px(y1) - px(y0))
    s.fill.solid()
    s.fill.fore_color.rgb = fill
    s.line.fill.background()
    s.shadow.inherit = False
    s.name = name
    return s


def line(x0, y0, x1, y1, name, w=0.5):
    c = g.shapes.add_connector(MSO_CONNECTOR.STRAIGHT, ox + px(x0), oy + px(y0), ox + px(x1), oy + px(y1))
    c.line.color.rgb = AXIS
    c.line.width = Pt(w)
    c.name = name
    c._element.spPr.append(c._element.spPr.makeelement(qn("a:effectLst"), {}))  # no theme shadow
    return c


def text(x, y, w, h, runs, size, bold=False, align=PP_ALIGN.LEFT, color=RGBColor(0, 0, 0), rot=0, name="text"):
    tb = g.shapes.add_textbox(ox + px(x), oy + px(y), px(w), px(h))
    tb.name = name
    tf = tb.text_frame
    tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = 0
    tf.word_wrap = False
    tf.vertical_anchor = MSO_ANCHOR.MIDDLE
    p = tf.paragraphs[0]
    p.alignment = align
    for t, base in runs:
        r = p.add_run()
        r.text = t
        r.font.name, r.font.size, r.font.bold, r.font.color.rgb = "Arial", Pt(size), bold, color
        if base:
            r.font._element.set("baseline", str(base))
    tb.rotation = rot
    return tb


# bars: no gaps between neighbours (edges rounded on a common grid)
edges = [BAR_X0 + i * BAR_W for i in range(n + 1)]
for i, r in d.iterrows():
    y1 = y_of(r.GI50)
    rect(edges[i], min(Y_BASE, y1), edges[i + 1], max(Y_BASE, y1), ORANGE if r.MTAP_status == "MTAP null" else BLUE,
         f"bar {i + 1} {r.Cell_Line_Name} GI50={r.GI50:g} {r.MTAP_status}")

# y axis, ticks and tick labels
line(X_AXIS, Y_TOP_TICK, X_AXIS, Y_BASE + DECADE * AXIS_END, "y axis")
for k in range(2, -3, -1):
    y = Y_BASE - DECADE * k
    line(X_AXIS - 6, y, X_AXIS, y, f"tick 10^{k}")
    text(0, y - 8, X_AXIS - 8, 16, [("10", 0), (str(k) if k >= 0 else "−" + str(-k), 30000)], 7, align=PP_ALIGN.RIGHT,
         color=GREY, name=f"tick label 10^{k}")

# y axis title (rotated), panel title, legend, N
text(-0.55 * 150, 0.82 * 150 - 15, 1.03 * 150, 30, [("GSK3326595 GI", 0), ("50", -25000), ("µM", 0)], 6, align=PP_ALIGN.CENTER,
     rot=270, name="y axis title")
text(1.57 * 150, -0.20 * 150, 0.88 * 150, 36, [("GSK3326595", 0)], 8, bold=True, align=PP_ALIGN.CENTER, name="title")
PAD = 15  # the submitted text boxes carry the default 0.1 in left inset
text(0.83 * 150 + PAD, 0.27 * 150, 0.79 * 150, 33, [("MTAP status:", 0)], 7, name="legend title")
rect(1.57 * 150, 0.31 * 150, 1.82 * 150, 0.45 * 150, BLUE, "legend swatch WT")
text(1.75 * 150 + PAD, 0.26 * 150, 0.65 * 150, 33, [("MTAP WT", 0)], 7, name="legend WT")
rect(2.55 * 150, 0.31 * 150, 2.80 * 150, 0.45 * 150, ORANGE, "legend swatch null")
text(2.73 * 150 + PAD, 0.25 * 150, 0.65 * 150, 33, [("MTAP null", 0)], 7, name="legend null")
text(3.16 * 150 + PAD, 1.21 * 150, 0.45 * 150, 30, [(f"N={n}", 0)], 6, name="N")

prs.save("output/figure_S2E_GSK3326595_editable.pptx")
print(f"saved output/figure_S2E_GSK3326595_editable.pptx: {n} bars, {int((d.MTAP_status == 'MTAP null').sum())} MTAP null")
