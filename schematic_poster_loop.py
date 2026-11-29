"""Poster panel P1 -- the daily simulation loop on its own (Fig M1a without the cell flowchart)."""
import os
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
import figstyle as fs

fs.FONT_BOOST = 1.3
fs.set_style("poster", "helvetica")
FS = fs.mpl.rcParams["font.size"]
SMALL = fs.mpl.rcParams["legend.fontsize"]
PROC_FC, PROC_EC, LINE = "#5E9B4C", "#3F6E32", "#2F3B2A"

W, H = 100, 25
fig = plt.figure(figsize=(fs.WIDTHS_MM["double"] * fs.MM * fs._CONTEXT["scale"],
                          fs.WIDTHS_MM["double"] * fs.MM * fs._CONTEXT["scale"] * H / W))
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, W); ax.set_ylim(4.5, 4.5 + H); ax.axis("off")


def proc(x, y, text, w, h):
    ax.add_patch(FancyBboxPatch((x - w / 2, y - h / 2), w, h, boxstyle="round,pad=0,rounding_size=1.0",
                                fc=PROC_FC, ec=PROC_EC, lw=fs.s(0.7), zorder=3))
    ax.text(x, y, text, ha="center", va="center", fontsize=FS, zorder=4, fontweight="semibold", color="white")


def arrow(x0, y0, x1, y1):
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0),
                arrowprops=dict(arrowstyle="-|>", color=LINE, lw=fs.s(0.9), mutation_scale=fs.s(8),
                                shrinkA=0, shrinkB=0), zorder=2)


steps = [("Drug schedule\n& dosing", "every hour: doses given\nor missed; drug decays"),
         ("Vessel response", "drug effect sets integrity:\nrepair or prune; vessels\nnear the tumour occlude"),
         ("Fields spread", "O$_2$, VEGF and irinotecan\ndiffuse from open vessels;\ncells consume O$_2$"),
         ("Every cell acts", "weighs the payoff of Go\nvs Grow, then moves,\ndivides, rests or dies")]
bw, bh, y0 = 21.0, 7.6, 17.0
xs = [12.5 + i * 25.0 for i in range(4)]
for i, (x, (title, sub)) in enumerate(zip(xs, steps)):
    proc(x, y0, title, bw, bh)
    ax.text(x, y0 - bh / 2 - 1.2, sub, ha="center", va="top", fontsize=SMALL, color=fs.INK, linespacing=1.3)
    if i < 3:
        arrow(x + bw / 2, y0, xs[i + 1] - bw / 2, y0)
yl = y0 + bh / 2 + 3.2
ax.plot([xs[3], xs[3], xs[0]], [y0 + bh / 2, yl, yl], color=LINE, lw=fs.s(0.9), zorder=2)
arrow(xs[0], yl, xs[0], y0 + bh / 2)
ax.text((xs[0] + xs[3]) / 2, yl + 0.7, "repeat daily for 180 days  (drug updates hourly)",
        ha="center", va="bottom", fontsize=SMALL, color=fs.INK_MUTED, fontstyle="italic")
os.makedirs("figures_poster", exist_ok=True)
fig.savefig("figures_poster/P1_simulation_loop.png", dpi=300)
fig.savefig("figures_poster/P1_simulation_loop.pdf")
print("ok")
