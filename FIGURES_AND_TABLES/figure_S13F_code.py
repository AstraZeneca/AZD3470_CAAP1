"""Figure S13F: CDKN2A mRNA vs CDKN2A promoter methylation in HL cell lines (HDMYZ excluded).

Input: output/figure_S13_HL_values.tsv (figure_S13_code.R).  Output: output/figure_S13F_HL_CDKN2A_expression_vs_methylation.png/.pdf
"""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

plt.rcParams["font.family"] = ["Helvetica", "Arial", "DejaVu Sans"]


def place_labels(ax, xs, ys, names, fs=11):
    """Greedy label placement that avoids points, other labels and the axes edge."""
    fig = ax.figure
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    axbox = ax.get_window_extent(rend)
    placed = [(px - 7, py - 7, px + 7, py + 7) for px, py in ax.transData.transform(np.column_stack([xs, ys]))]
    cands = [(0, 9, "center", "bottom"), (0, -9, "center", "top"), (9, 0, "left", "center"), (-9, 0, "right", "center"),
             (7, 7, "left", "bottom"), (-7, 7, "right", "bottom"), (7, -7, "left", "top"), (-7, -7, "right", "top"),
             (0, 20, "center", "bottom"), (0, -20, "center", "top"), (22, 0, "left", "center"),
             (-22, 0, "right", "center")]
    for i, nm in enumerate(names):
        best, best_ov = None, 1e18
        for dx, dy, ha, va in cands:
            t = ax.annotate(nm, (xs[i], ys[i]), xytext=(dx, dy), textcoords="offset points", ha=ha, va=va, fontsize=fs)
            bb = t.get_window_extent(rend)
            box = (bb.x0, bb.y0, bb.x1, bb.y1)
            ov = sum(max(0, min(box[2], pb[2]) - max(box[0], pb[0])) * max(0, min(box[3], pb[3]) - max(box[1], pb[1]))
                     for pb in placed)
            if box[0] < axbox.x0 or box[2] > axbox.x1 or box[1] < axbox.y0 or box[3] > axbox.y1:
                ov += 1e6
            t.remove()
            if ov < best_ov:
                best, best_ov = (dx, dy, ha, va, box), ov
            if ov == 0:
                break
        dx, dy, ha, va, box = best
        ax.annotate(nm, (xs[i], ys[i]), xytext=(dx, dy), textcoords="offset points", ha=ha, va=va, fontsize=fs,
                    color="black")
        placed.append(box)


hl = pd.read_csv("output/figure_S13_HL_values.tsv", sep="\t")
x, y = hl["mRNA expression (RNAseq): CDKN2A"].values, hl["CDKN2A_methyl"].values

fig, ax = plt.subplots(figsize=(6, 4))
ax.scatter(x, y, s=34, color="black", zorder=3)
ax.axhline(0, ls=(0, (2, 2)), color="black", lw=0.4, zorder=1)
ax.axvline(0, ls=(0, (2, 2)), color="black", lw=0.4, zorder=1)
ax.set_xlim(x.min() - 0.35, x.max() + 0.35)
ax.set_ylim(-0.06, 1.08)
ax.set_xlabel("log2 mRNA expression (RNAseq): CDKN2A", fontsize=12)
ax.set_ylabel("DNA methylation: CDKN2A", fontsize=12)
for s in ax.spines.values():
    s.set_visible(False)
ax.tick_params(length=0, labelsize=10, colors="#4d4d4d")
ax.grid(True, which="major", color="#ebebeb", lw=0.9)
ax.set_axisbelow(True)
place_labels(ax, x, y, hl["stripped_cell_line_name"].tolist(), fs=12)
fig.tight_layout()
for ext in ("png", "pdf"):
    fig.savefig(f"output/figure_S13F_HL_CDKN2A_expression_vs_methylation.{ext}", dpi=300)
