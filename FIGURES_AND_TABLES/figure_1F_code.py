"""Figure 1F: AZD3470 10-day Horizon waterfall (n = 239), MTAP status by copy number.

MTAP WT lines with MTAP mRNA < 1 TPM keep the WT colour and are outlined and marked with an asterisk.
Input: output/figure_1_AZD3470_table.tsv (figure_1G_code.R).  Output: output/figure_1F_AZD3470_waterfall.png/.pdf
"""
import textwrap

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

ORANGE, BLUE = "#ff8000", "#0000FF"
NOTE = ("MTAP status was defined by copy number. CN-defined MTAP-WT cell lines with MTAP mRNA expression <1 TPM are "
        "indicated by an asterisk.")
plt.rcParams["font.family"] = ["Helvetica", "Arial", "DejaVu Sans"]
plt.rcParams["pdf.fonttype"] = 42

d = (pd.read_csv("output/figure_1_AZD3470_table.tsv", sep="\t")
     .sort_values("log10_GI50", ascending=False, kind="stable").reset_index(drop=True))
x = np.arange(len(d))
colours = [ORANGE if s == "MTAP DEL" else BLUE for s in d.MTAP_status]

fig, ax = plt.subplots(figsize=(8, 3.6))
ax.bar(x, d.log10_GI50, width=0.9, color=colours, edgecolor=colours, lw=0.2)
ax.bar(x[d.flag], d.log10_GI50[d.flag], width=1.6, color=BLUE, edgecolor="black", lw=1.0, zorder=3)
for i in d.index[d.flag]:
    ax.text(i, max(d.log10_GI50[i], 0) + 0.08, "*", ha="center", va="bottom", fontsize=12, fontweight="bold", zorder=4)
ax.axhline(0, color="black", lw=0.4)
ax.set_ylim(-2.3, 2.3)
ax.set_xlim(-1, len(d))
ax.set_xticks([])
ax.set_ylabel("log10 GI50 (µM)")
ax.spines[["top", "right", "bottom"]].set_visible(False)
ax.text(1, -0.03, f"n = {len(d)}", transform=ax.transAxes, ha="right", va="top", fontsize=8)
handles = [plt.Rectangle((0, 0), 1, 1, color=ORANGE), plt.Rectangle((0, 0), 1, 1, color=BLUE),
           plt.Rectangle((0, 0), 1, 1, facecolor=BLUE, edgecolor="black", lw=1.0)]
ax.legend(handles, ["MTAP null", "MTAP WT", "* MTAP WT by copy number, MTAP mRNA <1 TPM"], frameon=False,
          fontsize=7.5, ncol=3, loc="upper center", bbox_to_anchor=(0.5, 1.12))
ax.set_title("AZD3470 10-day Horizon screen", fontsize=9, loc="left", pad=20)
fig.text(0.01, 0.01, textwrap.fill(NOTE, 150), fontsize=6.8, color="#333", va="bottom")
fig.tight_layout(rect=(0, 0.08, 1, 1))
for ext in ("png", "pdf"):
    fig.savefig(f"output/figure_1F_AZD3470_waterfall.{ext}", dpi=300)
