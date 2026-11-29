"""
figstyle.py -- one shared look for every figure in the Go-or-Grow glioma project.

Modeled on the figure conventions of the three reference papers:
  * Gluzman, Scott & Vladimirsky 2020 (Proc R Soc B)  -> drug-on / drug-off shaded
    time axes, phase-plane trajectories with start (*) and end (x) markers.
  * Basanta et al. 2012 (Br J Cancer)                  -> categorical outcome maps
    over a 2-parameter sweep; "proportion of population vs time" line plots.
  * Archetti & Pienta 2019 (Nat Rev Cancer)            -> payoff-vs-frequency curves
    with filled/open equilibria and arrows showing the direction of selection.

Usage
-----
    import figstyle as fs
    fs.set_style("paper")            # or "poster" for a science-fair board
    fig, axes = fs.figure(cols=2, width="double", height_mm=70)
    ...
    fs.panel_labels(axes)
    fs.save(fig, "fig2_composition")  # writes PDF (vector) + 600-dpi PNG
"""
from __future__ import annotations

import glob
import os
import string

import matplotlib as mpl
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

# --------------------------------------------------------------------------
# Color: one meaning per color, used identically in every figure.
# (Oct 2026 palette. Arms: chemo/metronomic/pulsed pass all-pairs CVD dE >= 12 and 3:1 vs
#  white; untreated is deliberately neutral gray. Phenotypes Grow/Go + their glycolytic tints
#  pass all-pairs CVD dE >= 14; tints always travel with a dashed line style.)
# --------------------------------------------------------------------------
GROW = "#C2453A"          # proliferative strategy
GO = "#2B63A6"            # migratory strategy
GROW_LIGHT = "#E8857A"    # glycolytic (hypoxic) Grow -- a tint of the same hue (lines AND maps)
GO_LIGHT = "#6E9FDB"      # glycolytic (hypoxic) Go
GROW_TINT = "#F8E4E0"     # region fills meaning "Grow wins"  (never data marks)
GO_TINT = "#E1EAF5"       # region fills meaning "Go wins"
NEUTRAL_TINT = "#EEEEEE"  # region fills with no identity (coexistence, reference bands)
TISSUE = "#E3DCC8"        # capillaries / host tissue in spatial maps
QUIESCENT = "#9E9E9E"
VESSEL = "#B71C1C"
VESSEL_OCCLUDED = "#212121"
NECROTIC = "#424242"

TREATMENT = {             # color follows the treatment arm, never its rank
    "NO_DRUG": "#4D4D4D",
    "CHEMO_ONLY": "#7A5FC0",     # irinotecan alone (validated vs the other three, incl. CVD)
    "METRONOMIC_DRUG": "#14998A",
    "PULSED_DRUG": "#CF7A22",
}
TREATMENT_LABEL = {
    "NO_DRUG": "Untreated",
    "CHEMO_ONLY": "Chemo only",
    "METRONOMIC_DRUG": "Metronomic",
    "PULSED_DRUG": "Pulsed",
}
TREATMENT_ORDER = ["NO_DRUG", "CHEMO_ONLY", "METRONOMIC_DRUG", "PULSED_DRUG"]

# Background shading for the anti-angiogenic schedule: gray band = drug on, white = off.
# (Neutral on purpose: pink/green shading competed with the Grow and Metronomic colors.)
DRUG_ON_SHADE = "#E8E8E8"
DRUG_OFF_SHADE = None
MISSED_DOSE = "#9E9E9E"     # hatch color for scheduled-but-not-given doses

# ONE sequential system. Ordered levels with no identity (adherence, dose, half-life,
# occupancy, beta) and magnitude maps with no identity (burden, density, payoffs) are
# graphite, light -> dark. Maps of a phenotype's share use that phenotype's own hue.
SEQ_LIGHT, SEQ_DARK = "#BDBDBD", "#1A1A1A"
TRAIT_MID = "#B3B3B3"       # neutral midpoint of the Grow <-> Go diverging scale

PHENOTYPES = [  # (column, label, color, linestyle) -- Ox = solid, Gly = lighter tint + dashed
    ("growOx", "Grow–Ox", GROW, "-"),
    ("growGly", "Grow–Gly", GROW_LIGHT, (0, (4, 1.5))),
    ("goOx", "Go–Ox", GO, "-"),
    ("goGly", "Go–Gly", GO_LIGHT, (0, (4, 1.5))),
]
NECROSIS_O2 = 0.08   # Tumor_Model.NECROSIS_O2_THRESHOLD (default after fix 4)
HYPOXIA_O2 = 0.15    # oxidative / glycolytic cutoff

INK = "#1A1A1A"
from matplotlib.colors import LinearSegmentedColormap as _LSC
SEQ_CMAP = _LSC.from_list("graphite", ["#FAFAFA", "#BDBDBD", "#5C5C5C", "#1A1A1A"])
GO_CMAP = _LSC.from_list("go", ["#F3F6FB", GO_LIGHT, GO, "#173A66"])
GROW_CMAP = _LSC.from_list("grow", ["#FBF1EF", GROW_LIGHT, GROW, "#6E211A"])
TRAIT_CMAP = _LSC.from_list("trait", [GROW, TRAIT_MID, GO])
INK_MUTED = "#6B6B6B"
GRID = "#E6E6E6"

# Journal column widths (Nature / Royal Society / BJC all use ~89 & ~183 mm)
MM = 1 / 25.4
WIDTHS_MM = {"single": 89, "onehalf": 136, "double": 183}
HEIGHT_BOOST = 1.18   # extra vertical room on every figure (poster has space to spare)

_CONTEXT = {"name": "paper", "scale": 1.0}


FONT_CHOICES = {            # name used by --font  ->  family list, first available wins
    # Helvetica itself if installed, else Nimbus Sans (URW's metric-compatible Helvetica, bundled)
    "helvetica": ["Helvetica", "Helvetica Neue", "Nimbus Sans", "TeX Gyre Heros"],
    "arial": ["Arial", "Helvetica", "Liberation Sans"],   # journal standard (Nature, Cell, PLOS)
    "source": ["Source Sans 3"],
    "plex": ["IBM Plex Sans"],
    "inter": ["Inter"],
}


FONT_BOOST = 1.0   # multiplies all text sizes (poster boards use ~1.3)


def set_style(context: str = "paper", font: str = "helvetica") -> None:
    """Apply the house style.

    context="paper"  -> 7 pt text, sized to print at journal column width.
    context="poster" -> same figure proportions, everything scaled ~2.3x so a
                        figure printed ~40 cm wide on a tri-fold stays legible
                        from 1-2 m away.
    """
    scale = {"paper": 1.0, "talk": 1.8, "poster": 2.3}[context]
    dpi = 600 if context == "paper" else 300   # poster figures are already 2.3x larger
    _CONTEXT.update(name=context, scale=scale)
    _register_fonts()
    family = _pick_family(FONT_CHOICES.get(font, [font]))
    base = 7 * scale * FONT_BOOST
    mpl.rcParams.update({
        # Inter (bundled in ./fonts, SIL Open Font Licence) -- falls back to Arial/Helvetica
        "font.family": "sans-serif",
        "font.sans-serif": [family, "Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
        "font.size": base,
        "axes.titlesize": base + 0.5 * scale,
        "axes.titleweight": "semibold",
        "axes.labelsize": base,
        "axes.labelweight": "medium",
        "xtick.labelsize": base - 0.8 * scale,
        "ytick.labelsize": base - 0.8 * scale,
        "legend.fontsize": base - 0.8 * scale,
        "legend.title_fontsize": base - 0.8 * scale,
        "mathtext.fontset": "custom",
        "mathtext.rm": family,
        "mathtext.it": family + ":italic",
        "mathtext.bf": family + ":bold",
        "mathtext.cal": family,
        "mathtext.sf": family,
        "mathtext.default": "regular",
        # axes: open frame, outward ticks, quiet ink for everything that isn't data
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.5 * scale,
        "axes.edgecolor": "#3A3A3A",
        "axes.labelcolor": INK,
        "axes.labelpad": 4 * scale,
        "axes.titlelocation": "left",
        "axes.titlepad": 9 * scale,
        "axes.grid": False,
        "grid.color": GRID,
        "grid.linewidth": 0.4 * scale,
        "xtick.direction": "out",
        "ytick.direction": "out",
        "xtick.major.size": 2.2 * scale,
        "ytick.major.size": 2.2 * scale,
        "xtick.major.width": 0.5 * scale,
        "ytick.major.width": 0.5 * scale,
        "xtick.major.pad": 2.5 * scale,
        "ytick.major.pad": 2.5 * scale,
        "xtick.color": "#3A3A3A",
        "ytick.color": "#3A3A3A",
        "xtick.labelcolor": "#4A4A4A",
        "ytick.labelcolor": "#4A4A4A",
        # marks
        "lines.linewidth": 1.3 * scale,
        "lines.solid_capstyle": "round",
        "lines.markersize": 4 * scale,
        "patch.linewidth": 0.5 * scale,
        # legends: frameless, airy
        "legend.frameon": False,
        "legend.handlelength": 1.8,
        "legend.handletextpad": 0.6,
        "legend.columnspacing": 1.8,
        "legend.labelspacing": 0.55,
        "legend.borderaxespad": 0.6,
        # layout: generous breathing room between panels
        "figure.constrained_layout.use": True,
        "figure.constrained_layout.w_pad": 0.10 * scale / 2.3 + 0.04,
        "figure.constrained_layout.h_pad": 0.10 * scale / 2.3 + 0.04,
        "figure.constrained_layout.wspace": 0.07,
        "figure.constrained_layout.hspace": 0.09,
        # output: editable text in PDF/SVG (journals & Illustrator/Inkscape need this)
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "savefig.dpi": dpi,
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.08 * scale,
        "figure.dpi": 150,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
    })


def _register_fonts() -> None:
    """Register every TTF bundled in ./fonts with matplotlib (all are open-licence)."""
    from matplotlib import font_manager
    here = os.path.join(os.path.dirname(os.path.abspath(__file__)), "fonts")
    for f in glob.glob(os.path.join(here, "*.ttf")):
        font_manager.fontManager.addfont(f)


def _pick_family(candidates) -> str:
    from matplotlib import font_manager
    have = {f.name for f in font_manager.fontManager.ttflist}
    for c in candidates:
        if c in have:
            return c
    return "DejaVu Sans"


def seq_colors(n: int, light: str = SEQ_LIGHT, dark: str = SEQ_DARK):
    """n steps of ONE hue, light -> dark, for ordered variables (adherence, dose,
    half-life). Never a rainbow."""
    from matplotlib.colors import LinearSegmentedColormap
    cmap = LinearSegmentedColormap.from_list("seq", [light, dark])
    return [cmap(i / max(n - 1, 1)) for i in range(n)]


def sig_stars(p: float) -> str:
    return "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else "ns"


def bracket(ax, x0, x1, y, text, h=None, color=INK):
    """Significance bracket from x0 to x1 at height y (data units)."""
    h = h if h is not None else 0.015 * np.ptp(ax.get_ylim())
    ax.plot([x0, x0, x1, x1], [y, y + h, y + h, y], color=color, lw=s(0.6), clip_on=False)
    ax.text((x0 + x1) / 2, y + h, text, ha="center", va="bottom", color=color,
            fontsize=mpl.rcParams["xtick.labelsize"])


def human_log_axis(axis):
    """Log axis with plain tick labels (10, 100, 1k, 10k ...) and no minor-label clutter."""
    from matplotlib.ticker import FuncFormatter, LogLocator, NullFormatter

    def fmt(v, _):
        if v <= 0:
            return ""
        return f"{v / 1000:.3g}k" if v >= 1000 else f"{v:.3g}"
    axis.set_major_locator(LogLocator(base=10, subs=(1.0, 2.0, 5.0)))
    axis.set_major_formatter(FuncFormatter(fmt))
    axis.set_minor_formatter(NullFormatter())


def s(x: float) -> float:
    """Scale a size (line width, marker size, font size) to the current context."""
    return x * _CONTEXT["scale"]


def figure(rows: int = 1, cols: int = 1, width: str = "double",
           height_mm: float | None = None, **kw):
    """Create a figure at a real journal width. Returns (fig, axes-array)."""
    w = WIDTHS_MM[width] * MM * _CONTEXT["scale"]
    h = (height_mm * HEIGHT_BOOST * MM * _CONTEXT["scale"]) if height_mm else w * 0.42 * rows / max(cols, 1) * 1.6
    kw.setdefault("squeeze", False)
    fig, axes = plt.subplots(rows, cols, figsize=(w, h), **kw)
    return fig, axes


_PANEL_LETTERS = []   # (figure, axes, annotation) -- aligned to the title baseline in save()


def panel_labels(axes, start: str = "a", style: str = "nature", dy: float = 9):
    """Bold panel letters up-and-left of each axes' top-left corner. At save time each
    letter is moved onto its own axes' title baseline, so letter and title always line up
    (even when the title was lifted over top tick labels or a header)."""
    letters = string.ascii_lowercase[string.ascii_lowercase.index(start):]
    for ax, L in zip(getattr(axes, "flat", axes), letters):
        text = f"({L})" if style == "rspb" else L
        an = ax.annotate(text, xy=(0, 1), xycoords="axes fraction", xytext=(-s(26), s(dy)),
                         textcoords="offset points", ha="left", va="baseline",
                         fontsize=mpl.rcParams["font.size"] + s(3), fontweight="bold", color=INK,
                         annotation_clip=False)
        _PANEL_LETTERS.append((ax.figure, ax, an))


def _align_panel_letters(fig):
    for _ in range(3):              # layout can shift after a move; settle it
        _align_once(fig)


def _align_once(fig):
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    for f, ax, an in [t for t in _PANEL_LETTERS if t[0] is fig]:
        cands = [ax.title, getattr(ax, "_left_title", None), getattr(ax, "_right_title", None)]
        t = next((c for c in cands if c is not None and c.get_text()), None)
        if t is None:
            continue
        bb = t.get_window_extent(r)
        _, _, d = r.get_text_width_height_descent(t.get_text(), t.get_fontproperties(), ismath=t.get_text().count("$") >= 2)
        base_px = bb.y0 + d
        ax_bb = ax.get_window_extent(r)
        an.xyann = (an.xyann[0], (base_px - ax_bb.y1) * 72.0 / fig.dpi)


def shade_schedule(ax, t, drug_on, on_color=DRUG_ON_SHADE, off_color=DRUG_OFF_SHADE, zorder=0):
    """Shade the background pink where drug_on is truthy and green where it is off,
    as in Gluzman et al. (2020) Figs 1-2. t and drug_on are equal-length sequences."""
    import numpy as np
    t = np.asarray(t, float)
    on = np.asarray(drug_on).astype(bool)
    if len(t) < 2:
        return
    edges = np.r_[t[0], (t[1:] + t[:-1]) / 2, t[-1]]
    start = 0
    for i in range(1, len(on) + 1):
        if i == len(on) or on[i] != on[start]:
            c = on_color if on[start] else off_color
            if c is not None:
                ax.axvspan(edges[start], edges[i], color=c, lw=0, zorder=zorder)
            start = i


def schedule_legend_handles():
    return [Rectangle((0, 0), 1, 1, fc=DRUG_ON_SHADE, ec="none", label="anti-angiogenic drug on")]


def direct_label(ax, x, y, text, color, dx=4, dy=0, ha="left", va="center", **kw):
    """Label a line at its end, in ink color with a small colored dash (identity is
    never color-alone, and text stays readable)."""
    ax.annotate(text, xy=(x, y), xytext=(s(dx), s(dy)), textcoords="offset points",
                ha=ha, va=va, color=INK, fontsize=mpl.rcParams["legend.fontsize"],
                annotation_clip=False, **kw)


def scalebar(ax, length_px: float, label: str, loc=(0.0, -0.035), color=INK, lw=None):
    """Physical scale bar drawn just BELOW the image (axes-fraction loc), so it never sits on
    cells or vessels. length_px is in data units (pixels)."""
    x0, x1 = ax.get_xlim()
    frac = length_px / abs(x1 - x0)
    X, Y = loc
    ax.plot([X, X + frac], [Y, Y], transform=ax.transAxes, color=color, lw=lw or s(2),
            solid_capstyle="butt", clip_on=False)
    ax.text(X + frac + 0.02, Y, label, transform=ax.transAxes, ha="left", va="center",
            color=color, fontsize=mpl.rcParams["xtick.labelsize"], clip_on=False)


OVERLAP_REPORT = []   # (figure name, message) for every overlap found -- printed by make_figures


def find_overlaps(fig, pad_px: float = 1.5):
    """Return a list of human-readable overlap problems:
       * any two visible text labels whose boxes intersect
       * any text label inside a plot area that sits on top of a data line or marker."""
    from matplotlib.text import Text
    from matplotlib.lines import Line2D
    from matplotlib.transforms import Bbox
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    # tick labels: only the ones matplotlib actually draws (inside the view range, axis switched on)
    from matplotlib.axes import Axes
    all_axes = [o for o in fig.findobj(lambda o: isinstance(o, Axes))]   # includes inset axes
    all_ticklabels, drawn_ticklabels = set(), set()
    for ax in all_axes:
        for axis in (ax.xaxis, ax.yaxis):
            for tk in axis.get_major_ticks() + axis.get_minor_ticks():
                all_ticklabels.update([tk.label1, tk.label2])
            if ax.axison and axis.get_visible():
                for tk in axis._update_ticks():
                    for lab in (tk.label1, tk.label2):
                        if lab.get_visible():
                            drawn_ticklabels.add(lab)
    texts = []
    for t in fig.findobj(Text):
        if not t.get_visible() or not t.get_text().strip() or t.get_alpha() == 0:
            continue
        if t in all_ticklabels and t not in drawn_ticklabels:
            continue
        if t.axes is not None and not t.axes.axison and t in all_ticklabels:
            continue
        try:
            bb = Text.get_window_extent(t, r)     # text only: an annotation's leader line is not its text
        except Exception:
            continue
        if bb.width < 1 or bb.height < 1:
            continue
        texts.append((t, Bbox.from_extents(bb.x0 + pad_px, bb.y0 + pad_px, bb.x1 - pad_px, bb.y1 - pad_px)))
    problems = []
    for i in range(len(texts)):
        for j in range(i + 1, len(texts)):
            (ti, bi), (tj, bj) = texts[i], texts[j]
            if bi.overlaps(bj):
                problems.append(f"text '{ti.get_text()[:30]}' overlaps text '{tj.get_text()[:30]}'")
    for ax in fig.axes:
        axbb = ax.get_window_extent(r)
        lines = [l for l in ax.get_lines() if l.get_visible() and l.get_label() != "_nolegend_guide"
                 and len(l.get_xdata()) > 1 and not getattr(l, "_is_guide", False)]
        for t, bb in texts:
            if not bb.overlaps(axbb) or t in ax.xaxis.get_ticklabels() or t in ax.yaxis.get_ticklabels():
                continue
            if t.axes is not ax and t.figure is fig and t.axes is not None:
                continue
            for l in lines:
                xy = l.get_transform().transform(np.column_stack([l.get_xdata(), l.get_ydata()]).astype(float))
                xy = xy[np.isfinite(xy).all(1)]
                if len(xy) < 2:
                    continue
                # densify so long straight segments are tested along their length
                seg = np.linspace(0, 1, 12)[:, None, None]
                pts = (xy[:-1][None] * (1 - seg) + xy[1:][None] * seg).reshape(-1, 2)
                inside = ((pts[:, 0] > bb.x0) & (pts[:, 0] < bb.x1) & (pts[:, 1] > bb.y0) & (pts[:, 1] < bb.y1))
                if inside.any():
                    problems.append(f"text '{t.get_text()[:30]}' sits on a line in panel '{ax.get_title()[:25]}'")
                    break
    return problems


def place_label(ax, x, y, text, dist=8, **kw):
    """Put a label next to data point (x, y), trying 8 directions and keeping the first spot that
    touches no line and no other text in the axes. Falls back to the first direction."""
    from matplotlib.transforms import Bbox
    fig = ax.figure
    dirs = [(1, 0, "left", "center"), (0, 1, "center", "bottom"), (0, -1, "center", "top"), (-1, 0, "right", "center"),
            (1, 1, "left", "bottom"), (-1, 1, "right", "bottom"), (1, -1, "left", "top"), (-1, -1, "right", "top")]
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    others = [t.get_window_extent(r) for t in ax.texts if t.get_visible() and t.get_text().strip()]
    pts = []
    for l in ax.get_lines():
        if not l.get_visible() or len(l.get_xdata()) < 1:
            continue
        xy = l.get_transform().transform(np.column_stack([l.get_xdata(), l.get_ydata()]).astype(float))
        xy = xy[np.isfinite(xy).all(1)]
        if len(xy) > 1:
            seg = np.linspace(0, 1, 12)[:, None, None]
            xy = (xy[:-1][None] * (1 - seg) + xy[1:][None] * seg).reshape(-1, 2)
        pts.append(xy)
    pts = np.vstack(pts) if pts else np.empty((0, 2))
    axbb = ax.get_window_extent(r)
    first = None
    for dx, dy, ha, va in dirs:
        t = ax.annotate(text, (x, y), xytext=(s(dist) * dx, s(dist) * dy), textcoords="offset points",
                        ha=ha, va=va, color=INK, fontsize=mpl.rcParams["legend.fontsize"], annotation_clip=False, **kw)
        bb = t.get_window_extent(r)
        clear = (not any(bb.overlaps(o) for o in others)
                 and not (((pts[:, 0] > bb.x0) & (pts[:, 0] < bb.x1) & (pts[:, 1] > bb.y0) & (pts[:, 1] < bb.y1)).any())
                 and axbb.x0 <= bb.x0 and bb.x1 <= axbb.x1 and axbb.y0 <= bb.y0 and bb.y1 <= axbb.y1)
        if clear:
            if first is not None:
                first.remove()
            return t
        if first is None:
            first = t
        else:
            t.remove()
    return first


def guide(line):
    """Mark a reference line (threshold, zero line) so the overlap check ignores text touching it."""
    for l in (line if isinstance(line, (list, tuple)) else [line]):
        l._is_guide = True
    return line


def save(fig, name: str, outdir: str = "output", formats=("pdf", "png")) -> list[str]:
    _align_panel_letters(fig)
    for p in find_overlaps(fig):
        OVERLAP_REPORT.append((name, p))
    """Save vector PDF (for printing) + PNG (600 dpi paper / 300 dpi poster)."""
    os.makedirs(outdir, exist_ok=True)
    paths = []
    for ext in formats:
        p = os.path.join(outdir, f"{name}.{ext}")
        fig.savefig(p)
        paths.append(p)
    return paths
