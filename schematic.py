"""Figure M1 -- what one tumor cell does each day (Tumor_Cell.Step), drawn in the house style."""
import sys
sys.path.insert(0, "/home/claude/work/figures")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Polygon, Ellipse
import figstyle as fs

fs.set_style("poster", "helvetica")
FS = fs.mpl.rcParams["font.size"]
SMALL = fs.mpl.rcParams["legend.fontsize"]

PROC_FC, PROC_EC = "#5E9B4C", "#3F6E32"   # process steps: mid green, white text
PROC_TX = "white"
DEC_FC, DEC_EC = "#3E8E7E", "#2A6458"     # decisions: teal, white text
NOTE_FC, NOTE_EC = "#E3EFD6", "#8DB37A"   # notes: pale green
TERM_FC, TERM_EC = "#C9D45C", "#8E9A2E"   # start / end: lime
LINE = "#2F3B2A"

W, H = 100, 166
fig = plt.figure(figsize=(fs.WIDTHS_MM["double"] * fs.MM * fs._CONTEXT["scale"],
                          fs.WIDTHS_MM["double"] * fs.MM * fs._CONTEXT["scale"] * H / W))
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, W); ax.set_ylim(11, 11 + H)
ax.axis("off")
CX, BW, BH = 50, 30, 6.2          # center column, process box size


def proc(y, text, x=CX, w=BW, h=BH, fc=PROC_FC, ec=PROC_EC, bold=True, size=None):
    ax.add_patch(FancyBboxPatch((x - w / 2, y - h / 2), w, h, boxstyle="round,pad=0,rounding_size=1.0",
                                fc=fc, ec=ec, lw=fs.s(0.7), zorder=3))
    ax.text(x, y, text, ha="center", va="center", fontsize=size or FS, zorder=4,
            fontweight="semibold" if bold else "normal", color=PROC_TX)


def diamond(y, text, x=CX, w=26, h=8.5):
    ax.add_patch(Polygon([(x - w / 2, y), (x, y + h / 2), (x + w / 2, y), (x, y - h / 2)],
                         closed=True, fc=DEC_FC, ec=DEC_EC, lw=fs.s(0.7), zorder=3))
    ax.text(x, y, text, ha="center", va="center", fontsize=FS, fontweight="semibold", zorder=4, color="white")


def term(y, text, x=CX, w=30, h=6.0, dark=True):
    ax.add_patch(Ellipse((x, y), w, h, fc=TERM_FC, ec=TERM_EC, lw=fs.s(0.8), zorder=3))
    ax.text(x, y, text, ha="center", va="center", fontsize=FS, fontweight="semibold", zorder=4, color=fs.INK)


def note(x0, y_top, w, title, lines, anchor=None):
    """Annotation card: bold title + lines; dashed leader to anchor=(x, y)."""
    lh = 2.55
    h = 2.2 + lh * (len(lines) + 1)
    ax.add_patch(FancyBboxPatch((x0, y_top - h), w, h, boxstyle="round,pad=0,rounding_size=1.0",
                                fc=NOTE_FC, ec=NOTE_EC, lw=fs.s(0.6), zorder=2))
    ax.text(x0 + 1.4, y_top - 1.3, title, ha="left", va="top", fontsize=SMALL, fontweight="bold", color=fs.INK)
    for i, ln in enumerate(lines):
        ax.text(x0 + 1.4, y_top - 1.3 - lh * (i + 1), ln, ha="left", va="top", fontsize=SMALL, color=fs.INK)
    if anchor:
        side_x = x0 + w if anchor[0] > x0 + w else x0
        ax.plot([side_x, anchor[0]], [y_top - h / 2, anchor[1]], color="#6E8F5E", lw=fs.s(0.7),
                ls=(0, (2, 2)), zorder=1)
    return h


def arrow(x0, y0, x1, y1, label=None, lpos="mid", ha="left", dx=0.8, dy=0.0):
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0),
                arrowprops=dict(arrowstyle="-|>", color=LINE, lw=fs.s(0.8), mutation_scale=fs.s(7),
                                shrinkA=0, shrinkB=0), zorder=2)
    if label:
        ax.text((x0 + x1) / 2 + dx if lpos == "mid" else x0 + dx, (y0 + y1) / 2 + dy, label,
                ha=ha, va="center", fontsize=SMALL, color=fs.INK_MUTED, fontstyle="italic")


def path(points):
    xs, ys = zip(*points)
    ax.plot(xs[:-1], ys[:-1], color=LINE, lw=fs.s(0.8), zorder=2, solid_capstyle="butt")
    arrow(xs[-2], ys[-2], xs[-1], ys[-1])


# ---- center column ----------------------------------------------------------------
Y = dict(start=144, sense=134, pay=123, prob=112, atp=101, q=89, sw=77, mv=65, dv=53, death=41, dead=29, end=17)
term(Y["start"], "Each cell, once per day")
proc(Y["sense"], "Sense oxygen and neighbors")
proc(Y["pay"], "Compute payoff of Go and of Grow")
proc(Y["prob"], "Turn payoffs into P(Go)")
proc(Y["atp"], "Collect ATP payoff")
diamond(Y["q"], "Quiescent?")
proc(Y["sw"], "Switch strategy?")
diamond(Y["mv"], "Go cell with room?")
diamond(Y["dv"], "ATP ≥ 1,500?")
proc(Y["death"], "Death check")
diamond(Y["dead"], "Dies?")

for a, b in [("start", "sense"), ("sense", "pay"), ("pay", "prob"), ("prob", "atp"), ("atp", "q"),
             ("sw", "mv"), ("death", "dead")]:
    ha_ = {"start": 3.0, "q": 4.25, "mv": 4.25, "dv": 4.25, "dead": 4.25}
    top = Y[a] - ha_.get(a, BH / 2)
    bot = Y[b] + ha_.get(b, BH / 2)
    arrow(CX, top, CX, bot)
arrow(CX, Y["q"] - 4.25, CX, Y["sw"] + BH / 2, "no", dx=0.8)
arrow(CX, Y["mv"] - 4.25, CX, Y["dv"] + 4.25, "no", dx=0.8)
arrow(CX, Y["dv"] - 4.25, CX, Y["death"] + BH / 2, "no", dx=0.8)

# quiescent bypass (left, outside the notes)
BX = 5
path([(CX - 13, Y["q"]), (BX, Y["q"]), (BX, Y["death"]), (CX - BW / 2, Y["death"])])
ax.text(CX - 14, Y["q"] + 0.9, "yes", ha="right", va="bottom", fontsize=SMALL, color=fs.INK_MUTED, fontstyle="italic")

# outcomes on the right (details inside the box)
OX, OW, OH = 83, 26, 9.6
def outcome(y, title, lines):
    ax.add_patch(FancyBboxPatch((OX - OW / 2, y - OH / 2), OW, OH, boxstyle="round,pad=0,rounding_size=1.0",
                                fc=PROC_FC, ec=PROC_EC, lw=fs.s(0.7), zorder=3))
    ax.text(OX - OW / 2 + 1.4, y + OH / 2 - 1.2, title, ha="left", va="top", fontsize=FS, fontweight="semibold", zorder=4, color=PROC_TX)
    for i, ln in enumerate(lines):
        ax.text(OX - OW / 2 + 1.4, y + OH / 2 - 4.0 - 2.4 * i, ln, ha="left", va="top", fontsize=SMALL, zorder=4, color=PROC_TX)
outcome(Y["mv"], "Move", ["Needs ≥ 6 of 8 neighbors empty", "usually towards highest O$_2$; −5 ATP"])
outcome(Y["dv"], "Divide", ["Daughter takes a free site,", "same strategy, half the ATP"])
arrow(CX + 13, Y["mv"], OX - OW / 2, Y["mv"], "yes", dx=-1.2, dy=1.2, ha="center")
arrow(CX + 13, Y["dv"], OX - OW / 2, Y["dv"], "yes", dx=-1.2, dy=1.2, ha="center")
RJ = OX + OW / 2 + 2.2
for y in (Y["mv"], Y["dv"]):                      # both rejoin at the death check
    ax.plot([OX + OW / 2, RJ, RJ], [y, y, Y["death"]], color=LINE, lw=fs.s(0.8), zorder=2)
ax.plot([RJ, CX + BW / 2 + 2.5], [Y["death"], Y["death"]], color=LINE, lw=fs.s(0.8), zorder=2)
arrow(CX + BW / 2 + 2.5, Y["death"], CX + BW / 2, Y["death"])

# ends
term(Y["end"], "Next day", x=CX, w=24, dark=False)
term(Y["dead"], "Removed", x=OX, w=24)
arrow(CX, Y["dead"] - 4.25, CX, Y["end"] + 3, "no", dx=0.8)
arrow(CX + 13, Y["dead"], OX - 12, Y["dead"])
ax.text(CX + 14, Y["dead"] + 0.9, "yes", ha="left", va="bottom", fontsize=SMALL, color=fs.INK_MUTED, fontstyle="italic")

# ---- annotation cards ----------------------------------------------------------------
L0, LW = 7.5, 26          # left column
R0, RW = 67, 31.5         # right column
note(L0, Y["sense"] + 5.5, LW, "Inputs", [
    "Local O$_2$ (glycolytic if < 0.15,",
    "  oxidative otherwise)",
    "8 neighbors: share Go, Grow, empty",
    "Near necrosis? (pseudopalisade rim)"], anchor=(CX - BW / 2, Y["sense"]))
note(R0, Y["pay"] + 7.5, RW, "Neighborhood payoffs (ATP)", [
    "$\\pi_{Go}$ = $f_{Grow}$·GoGrow + $f_{Go}$·GoGo·(1 − crowd)",
    "        + $f_{empty}$·GoAlone",
    "$\\pi_{Grow}$ = $f_{Grow}$·GrowGrow·(1 − crowd)",
    "        + $f_{Go}$·GrowGo + $f_{empty}$·GrowAlone",
    "All terms scale with O$_2$ (Fig 1)"], anchor=(CX + BW / 2, Y["pay"]))
note(R0, Y["prob"] - 4.0, RW, "Fermi rule", [
    "P(Go) = 1 / (1 + e$^{-\\beta(\\pi_{Go} - \\pi_{Grow})}$), β = 0.01",
    "+0.3 near necrosis (escape)"], anchor=(CX + BW / 2, Y["prob"]))
note(L0, Y["atp"] + 4.5, LW, "Energy budget", [
    "ATP += payoff of own strategy",
    "  + VEGF bonus − VEGF cost"], anchor=(CX - BW / 2, Y["atp"]))
note(R0 + 4, Y["q"] + 5.0, 27.5, "Quiescence", [
    "More likely when crowded,",
    "  hypoxic or low on ATP",
    "Less likely near necrosis"], anchor=(CX + 13, Y["q"]))
note(L0, Y["sw"] + 4.0, LW, "Commitment", [
    "Switch only after 5 draws in",
    "  a row favor the other",
    "  strategy; costs 20 ATP"], anchor=(CX - BW / 2, Y["sw"]))
note(L0, Y["death"] - 3.0, LW, "Death probability", [
    "Baseline 0.5% (Grow), 0.6% (Go)",
    "  rising to 30% / 20% near anoxia",
    "+ chemotherapy (Go cells ×0.5)",
    "+ immune killing; ATP < 0 = death",
    "Dead cells may leave necrosis"], anchor=(CX - BW / 2, Y["death"]))

# ---- panel a: the daily loop ---------------------------------------------------------
ax.text(1.5, 175.0, "a", fontsize=FS + fs.s(3), fontweight="bold", va="baseline", color=fs.INK)
ax.text(5.5, 175.0, "The simulation loop", fontsize=fs.mpl.rcParams["axes.titlesize"], fontweight="semibold",
        va="baseline", color=fs.INK)
ax.text(1.5, 151.5, "b", fontsize=FS + fs.s(3), fontweight="bold", va="baseline", color=fs.INK)
ax.text(5.5, 151.5, "What each cell does", fontsize=fs.mpl.rcParams["axes.titlesize"], fontweight="semibold",
        va="baseline", color=fs.INK)
steps = [("Drug schedule\n& dosing", "every hour: doses given or\nmissed; drug decays (t½ 240 h)"),
         ("Vessel response", "drug effect sets integrity:\nrepair or prune; occlusion\nnear the tumor"),
         ("Fields spread", "O$_2$, VEGF and irinotecan\ndiffuse from open vessels;\ncells consume O$_2$"),
         ("Every cell acts", "in turn, following the\nflowchart in b")]
bw_, bh_, y0 = 19.5, 6.6, 167.0
xs = [13.5 + i * 24.3 for i in range(4)]
for i, (x, (title, sub)) in enumerate(zip(xs, steps)):
    proc(y0, title, x=x, w=bw_, h=bh_, size=SMALL + fs.s(0.4))
    ax.text(x, y0 - bh_ / 2 - 1.0, sub, ha="center", va="top", fontsize=SMALL - fs.s(0.4), color=fs.INK, linespacing=1.25)
    if i < 3:
        arrow(x + bw_ / 2, y0, xs[i + 1] - bw_ / 2, y0)
# loop back: from the last box over the top to the first
yl = y0 + bh_ / 2 + 2.6
ax.plot([xs[3], xs[3], xs[0]], [y0 + bh_ / 2, yl, yl], color=LINE, lw=fs.s(0.8), zorder=2)
arrow(xs[0], yl, xs[0], y0 + bh_ / 2)
ax.text((xs[0] + xs[3]) / 2, yl + 0.6, "next day (180 days; cells, vessels and fields update every 24 h)",
        ha="center", va="bottom", fontsize=SMALL, color=fs.INK_MUTED, fontstyle="italic")
ax.plot([3, 97], [155.0, 155.0], color="#C9C9C9", lw=fs.s(0.5))

fig.savefig("figures_v13/figM1_cell_step.png", dpi=200)
fig.savefig("figures_v13/figM1_cell_step.pdf")
print("ok")
