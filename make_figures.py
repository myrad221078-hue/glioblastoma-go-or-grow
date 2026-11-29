"""
make_figures.py -- poster/publication figures for the Go-or-Grow glioma ABM.

Every figure is drawn from CSVs printed by the headless modes in Tumor_Model.java
(run_simulations.py generates all of them). Output: vector PDF + 600-dpi PNG per figure.

    python make_figures.py                       # poster sizing (default), every figure
    python make_figures.py --context paper       # journal-column sizing
    python make_figures.py --only regimen adherence

Figure list (name used by --only in brackets)
---------------------------------------------
Game theory
 1 [game]          Payoff curves vs Go frequency; replicator equilibrium map
 2 [gamestructure] 2x2 payoff matrices; which game (snowdrift vs Grow-dominant)
 3 [selection]     Gradient of selection, replicator flow, theory vs ABM
 4 [switching]     Fermi update rule; switching activity in the ABM
 5 [costeq]        Equilibrium Go share vs migration cost: theory + ABM
 6 [outcome]       Go share across migration cost x vessel supply (untreated)
Treatment regimens
 7 [regimen]       Composition + tumor burden                     (old slides 18 + 29)
 8 [vascular]      Vessel integrity/efficiency + oxygenation       (old 19)
 9 [spatial]       Spatial morphology, regimen x day               (old 34)
10 [phase]         Eco-evolutionary phase plane (O2 vs Go share)
11 [integrated]    Dosing, burden, vessel O2, Go share on shared time axes (old 31)
Dosing experiments
12 [delivery]      Drug delivery, missed doses, replicate spread   (old 21)
13 [progression]   Time to progression by adherence (Kaplan-Meier) (old 22)
14 [rdi]           Relative dose intensity by adherence            (old 23 + 24)
15 [robustness]    Tumor burden by dose x adherence               (old 27)
16 [dosecost]      Composition & burden across dose x migration c  (old 26)
17 [halflife]      Composition, drug level & outcome vs half-life  (old 30 + 32 + 33)
Robustness
18 [necrosis]      Results vs necrosis threshold
19 [arms]          Anti-angiogenic vs irinotecan vs both
20 [toxicity]      Delivered dose and outcome vs toxicity-hold length
Phenotypic spectrum (continuous go-grow trait)
21 [traitevo]      Trait distribution over time: does the dichotomy emerge?
22 [branching]     Specialists and rim sorting vs trade-off curvature; plasticity vs inheritance
23 [traitspace]    Spatial map of each cell's trait

Fonts: --font helvetica (default; Nimbus Sans if Helvetica is not installed), source, arial, plex, inter.
Every run ends with an automatic OVERLAP CHECK listing any text that touches other text or a curve.
"""
from __future__ import annotations

import argparse
import glob
import os
import re
import textwrap

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import ListedColormap, LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, FancyArrowPatch
from scipy import stats

import figstyle as fs
import payoff as P

# --- constants mirrored from Tumor_Model.java (keep in sync) -----------------------
CHEMO_CYCLE_HOURS = 336
PIXEL_UM = 20.0
DEFAULT_DOSE = 2.15
DEFAULT_ADHERENCE = 0.85
DEFAULT_HALFLIFE = 240.0     # real half-life after fix 6 (same decay as the old "480")
DRUG_ON_HOURS, DRUG_OFF_BASE = 96, 240
MIN_N_FOR_STATS = 5          # below this, significance tests are not shown

TS_COLS = ["mode", "replicate", "overrides", "tick", "growGly", "growOx", "goGly", "goOx",
           "total", "quiescent", "drugLevel", "chemoLevel", "vesselSource", "vesselIntegrity",
           "vesselEfficiency", "leakiness", "normBoost", "scheduledDrugOn", "actuallyDosed",
           "deaths", "growDeaths", "goDeaths", "cumDeaths", "cumSwitches", "meanO2", "rimO2",
           "chemoDoses", "chemoWindowMissed"]
SP_COLS = ["mode", "replicate", "overrides", "tick", "x", "y", "type", "quiescent", "localO2", "isVessel", "g"]
TR_COLS = ["mode", "replicate", "overrides", "tick", "total", "meanG", "sdG", "gCore", "gRim", "meanO2"] + \
          [f"b{i}" for i in range(20)]
BINS = [f"b{i}" for i in range(20)]
G_MID = (np.arange(20) + 0.5) / 20


def read_spatial(f):
    d = pd.read_csv(f, header=None, keep_default_na=False)
    d.columns = SP_COLS[:d.shape[1]]
    return d
SW_COLS = ["cBaseline", "vesselSource", "grow", "go", "total", "outcome"]


# =============================================================================
# Loading helpers
# =============================================================================
def _read_ts(files):
    frames = []
    for f in files:
        if os.path.getsize(f) == 0:
            continue
        d = pd.read_csv(f, header=None, names=TS_COLS, keep_default_na=False)
        d["run"] = os.path.basename(f)
        frames.append(d)
    if not frames:
        return None
    df = pd.concat(frames, ignore_index=True)
    df["day"] = df["tick"] / 24.0
    df["grow"] = df["growGly"] + df["growOx"]
    df["go"] = df["goGly"] + df["goOx"]
    tot = df["total"].replace(0, np.nan)
    for c in ["growOx", "growGly", "goOx", "goGly", "grow", "go", "quiescent"]:
        df["f_" + c] = df[c] / tot
    # parse "key=value;key=value;" override labels into numeric columns
    params = df["overrides"].astype(str).str.findall(r"(\w+)=([\d.eE+-]+)")
    for key in {k for lst in params for k, _ in lst}:
        df[key] = params.map(lambda lst: next((float(v) for k, v in lst if k == key), np.nan))
    return df


def load_regimen(d):
    """Main arms (ts_*.csv) plus the irinotecan-only arm from the drug-components experiment,
    relabeled CHEMO_ONLY. Without anti-angiogenic drug the schedule label is meaningless, so
    one set (the metronomic-labeled runs, same seeds as the main arms) stands for the arm."""
    files = sorted(glob.glob(os.path.join(d, "ts_*.csv")))
    chemo = sorted(glob.glob(os.path.join(d, "arms", "METRONOMIC_DRUG_chemo_r*.csv")))
    df = _read_ts(files + chemo)
    if df is not None and chemo:
        is_chemo = df["run"].str.contains("_chemo_r")
        df.loc[is_chemo, "mode"] = "CHEMO_ONLY"
        df.loc[is_chemo, "run"] = "chemo_" + df.loc[is_chemo, "run"]
    return df


def load_exp(d, name):
    return _read_ts(sorted(glob.glob(os.path.join(d, name, "*.csv"))))


def fill(df, col, default):
    if col not in df:
        df[col] = default
    df[col] = df[col].fillna(default)
    return df


def summarize(df, col, by=("mode", "day")):
    """Mean and 95% confidence interval of the mean across replicates (normal approximation,
    mean +/- 1.96 SEM; collapses to the mean when n = 1)."""
    g = df.groupby(list(by))[col]
    mu, n = g.mean(), g.count()
    half = 1.96 * g.std(ddof=1).fillna(0) / np.sqrt(n.clip(lower=1))
    return pd.DataFrame({"mean": mu, "lo": mu - half, "hi": mu + half, "n": n}).reset_index()


def per_run(df):
    """One row per simulation run with the end-point quantities used in several figures."""
    rows = []
    for run, r in df.groupby("run"):
        r = r.sort_values("tick")
        first, last = r.iloc[0], r.iloc[-1]
        sched = r["scheduledDrugOn"] == 1 if r["mode"].iloc[0] == "PULSED_DRUG" else pd.Series(True, index=r.index)
        rdi = r.loc[sched, "actuallyDosed"].mean() if sched.any() else np.nan
        prog = r.loc[r["total"] >= 2 * first["total"], "day"]
        rows.append(dict(run=run, mode=first["mode"], final=last["total"],
                         fGo=last["go"] / last["total"] if last["total"] else np.nan,
                         fGrow=last["grow"] / last["total"] if last["total"] else np.nan,
                         rdi=rdi, prog_day=prog.iloc[0] if len(prog) else np.nan,
                         progressed=len(prog) > 0, last_day=last["day"],
                         **{k: first[k] for k in ["adherenceProbability", "drugDosePerTick",
                                                  "drugHalfLife", "cBaseline"] if k in r}))
    return pd.DataFrame(rows)


def schedule_shade(ax, sub, mode):
    """Pink = drug scheduled on, green = off. Uses the schedule the model reported."""
    if mode in ("NO_DRUG", "CHEMO_ONLY"):   # no anti-angiogenic drug, nothing to shade
        return
    one = sub[sub["run"] == sub["run"].iloc[0]].sort_values("day")
    if mode == "PULSED_DRUG":
        fs.shade_schedule(ax, one["day"].to_numpy(), one["scheduledDrugOn"].to_numpy())
    else:  # continuous low dose: a lighter tint so the data stay dominant
        ax.axvspan(one["day"].min(), one["day"].max(), color=fs.DRUG_ON_SHADE, lw=0, zorder=0)


def chemo_ticks(ax, max_day, y=0.965, transform=None):
    for t in range(0, int(max_day * 24) + 1, CHEMO_CYCLE_HOURS):
        ax.plot(t / 24, y, marker="v", ms=fs.s(3.2), color=fs.INK, mec="white", mew=fs.s(0.3), clip_on=False, zorder=6,
                transform=transform or ax.get_xaxis_transform())


def arm_title(ax, mode, n=None):
    """Ink title over a thin header strip in the arm's color (identity is never text color)."""
    t = fs.TREATMENT_LABEL[mode] + (f"  (n = {n})" if n else "")
    ax.set_title(t, color=fs.INK)


def ends_label(ax, items, pad=0.075):
    """items: list of (x, y, text). Direct labels at line ends, nudged apart so they never
    overlap (works on log axes too)."""
    log = ax.get_yscale() == "log"
    tf = (lambda v: np.log10(max(v, 1e-9))) if log else (lambda v: v)
    inv = (lambda v: 10 ** v) if log else (lambda v: v)
    lo, hi = (tf(v) for v in ax.get_ylim())
    items = sorted(items, key=lambda t: t[1])
    ys = [tf(it[1]) for it in items]
    for i in range(1, len(ys)):
        ys[i] = max(ys[i], ys[i - 1] + pad * (hi - lo))
    # recenter the stack on the data so labels spread both ways, then keep it inside the axes
    shift = np.mean([tf(it[1]) for it in items]) - np.mean(ys)
    ys = [y + shift for y in ys]
    over = ys[-1] - (hi - 0.02 * (hi - lo))
    if over > 0:
        ys = [y - over for y in ys]
    for (x, y0, txt), y in zip(items, ys):
        moved = abs(y - tf(y0)) > 0.02 * (hi - lo)     # label had to move: connect it to its line
        ax.annotate(txt, xy=(x, y0), xytext=(fs.s(16), inv(y)), textcoords=("offset points", "data"),
                    ha="left", va="center", color=fs.INK, fontsize=fs.mpl.rcParams["legend.fontsize"],
                    annotation_clip=False,
                    arrowprops=dict(arrowstyle="-", color=fs.INK_MUTED, lw=fs.s(0.5), shrinkA=fs.s(1), shrinkB=fs.s(4))
                    if moved else None)


def strip_box(ax, groups, positions, colors, width=0.6, jitter=0.12, rng=np.random.default_rng(1)):
    """Box plot with every replicate shown as a dot (never hide n)."""
    bp = ax.boxplot(groups, positions=positions, widths=width, patch_artist=True, showfliers=False,
                    medianprops=dict(color=fs.INK, lw=fs.s(1.2)),
                    whiskerprops=dict(color=fs.INK, lw=fs.s(0.6)), capprops=dict(color=fs.INK, lw=fs.s(0.6)),
                    boxprops=dict(lw=fs.s(0.6), edgecolor=fs.INK))
    for patch, c in zip(bp["boxes"], colors):
        patch.set_facecolor(c)
        patch.set_alpha(0.55)
    for g, x in zip(groups, positions):
        g = np.asarray(g)
        ax.scatter(x + rng.uniform(-jitter, jitter, len(g)) * width, g, s=fs.s(7), color=fs.INK,
                   alpha=0.65, lw=0, zorder=4)
    return bp


def small_n_note(ax, n):
    ax.text(0.99, 0.01, f"n = {n} per group — rerun with ≥{MIN_N_FOR_STATS} for significance tests",
            transform=ax.transAxes, ha="right", va="bottom", color=fs.INK_MUTED,
            fontsize=fs.mpl.rcParams["xtick.labelsize"] - fs.s(0.5), style="italic")


def phenotype_legend(fig, extra=()):
    h = [Line2D([], [], color=c, ls=ls, label=lab) for _, lab, c, ls in fs.PHENOTYPES]
    h.append(Line2D([], [], color=fs.QUIESCENT, ls=(0, (1, 1.2)), label="Quiescent (any phenotype)"))
    h += list(extra)
    fig.legend(handles=h, loc="outside lower center", ncol=len(h))


# =============================================================================
# 1 -- the game (Archetti & Pienta 2019, Box 2 style)
# =============================================================================
# =============================================================================
# 2 -- composition + burden by regimen (old 18 + 29)
# =============================================================================
def fig_regimen(ts, out):
    modes = [m for m in fs.TREATMENT_ORDER if m in ts["mode"].unique()]
    fig = plt.figure(figsize=(fs.WIDTHS_MM["double"] * fs.MM * fs._CONTEXT["scale"],
                              125 * fs.HEIGHT_BOOST * fs.MM * fs._CONTEXT["scale"]), layout="constrained")
    gs = fig.add_gridspec(2, len(modes), height_ratios=[1.15, 1])
    top = [fig.add_subplot(gs[0, i]) for i in range(len(modes))]
    bot = fig.add_subplot(gs[1, :])
    for ax, m in zip(top, modes):
        sub = ts[ts["mode"] == m]
        schedule_shade(ax, sub, m)
        for col, lab, c, ls in fs.PHENOTYPES:
            s = summarize(sub, "f_" + col)
            ax.fill_between(s["day"], s["lo"], s["hi"], color=c, alpha=0.18, lw=0)
            ax.plot(s["day"], s["mean"], color=c, ls=ls)
        s = summarize(sub, "f_quiescent")
        ax.plot(s["day"], s["mean"], color=fs.QUIESCENT, ls=(0, (1, 1.2)))
        if m != "NO_DRUG":
            chemo_ticks(ax, sub["day"].max())
        ax.set_ylim(0, 1)
        ax.set_xlim(0, sub["day"].max())
        arm_title(ax, m, sub["run"].nunique())
    top[len(top) // 2].set_xlabel("Time (days)")
    if ts[["growGly", "goGly"]].to_numpy().max() == 0:
        top[0].text(0.03, 0.025, "Grow–Gly and Go–Gly stay at 0 (no cell falls below O$_2$ 0.15)",
                    transform=top[0].transAxes, va="bottom", color=fs.INK_MUTED,
                    fontsize=fs.mpl.rcParams["xtick.labelsize"] - fs.s(1))
    top[0].set_ylabel("Fraction of tumor cells")
    for ax in top[1:]:
        ax.tick_params(labelleft=False)

    ends = []
    for m in modes:
        s = summarize(ts[ts["mode"] == m], "total")
        c = fs.TREATMENT[m]
        bot.fill_between(s["day"], s["lo"].clip(lower=1), s["hi"].clip(lower=1), color=c, alpha=0.18, lw=0)
        bot.plot(s["day"], s["mean"].clip(lower=1), color=c)
        ends.append((s["day"].iloc[-1], s["mean"].iloc[-1], fs.TREATMENT_LABEL[m]))
    span = ts["total"].clip(lower=1)
    if span.max() / span.min() > 20:       # log only when burden spans orders of magnitude
        bot.set_yscale("log")
        fs.human_log_axis(bot.yaxis)
        bot.set_ylabel("Tumor cells (log scale)")
    else:
        bot.set_ylim(bottom=0)
        bot.yaxis.set_major_formatter(fs.mpl.ticker.FuncFormatter(lambda v, _: f"{v/1000:g}k" if v else "0"))
        bot.set_ylabel("Tumor cells")
    bot.set_xlim(0, ts["day"].max())
    bot.set_xlabel("Time (days)")
    bot.set_title("Tumor burden")
    ends_label(bot, [(x, max(y, 1), t) for x, y, t in ends])
    phenotype_legend(fig, fs.schedule_legend_handles() +
                     [Line2D([], [], marker="v", ls="none", color=fs.INK, ms=fs.s(3), label="irinotecan dose")])
    fs.panel_labels([top[0], bot])
    return fs.save(fig, "fig07_regimen_composition_burden", out)


# =============================================================================
# 3 -- vascular normalization and oxygenation (old 19)
# =============================================================================
def fig_vascular(ts, out):
    modes = [m for m in fs.TREATMENT_ORDER if m in ts["mode"].unique()]
    fig, axes = fs.figure(2, len(modes), width="double", height_mm=115, sharex=True, sharey="row")
    rows = [(("vesselIntegrity", "Integrity", "-"), ("vesselEfficiency", "Delivery efficiency", (0, (3, 1.5))),
             "Vessel integrity / efficiency"),
            (("meanO2", "Mean tumor O$_2$", "-"), ("rimO2", "Rim O$_2$", (0, (3, 1.5))), "O$_2$ (model units)")]
    for j, m in enumerate(modes):
        sub = ts[ts["mode"] == m]
        c = fs.TREATMENT[m]
        for i, (a, b, ylab) in enumerate(rows):
            ax = axes[i, j]
            schedule_shade(ax, sub, m)
            for col, lab, ls in (a, b):
                s = summarize(sub, col)
                ax.fill_between(s["day"], s["lo"], s["hi"], color=c, alpha=0.18, lw=0)
                ax.plot(s["day"], s["mean"], color=c, ls=ls)
            if i == 1 and j == 0 and (sub["rimO2"] - sub["meanO2"]).abs().max() < 0.01:
                ax.text(0.97, 0.6, "rim O$_2$ ≈ mean O$_2$\n(lines overlap)", transform=ax.transAxes, ha="right",
                        color=fs.INK_MUTED, fontsize=fs.mpl.rcParams["xtick.labelsize"] - fs.s(1))
            if i == 1:
                ax.axhline(fs.HYPOXIA_O2, color=fs.INK_MUTED, lw=fs.s(0.6), ls=(0, (3, 2)))
                if j == 0:
                    ax.text(1, fs.HYPOXIA_O2, "glycolysis cutoff", transform=ax.get_yaxis_transform(),
                            ha="right", va="bottom", color=fs.INK_MUTED,
                            fontsize=fs.mpl.rcParams["xtick.labelsize"] - fs.s(0.5))
                ax.axhline(fs.NECROSIS_O2, color=fs.INK, lw=fs.s(0.6), ls=(0, (1, 1.5)))
                if j == 0:
                    ax.text(1, fs.NECROSIS_O2, "necrosis threshold", transform=ax.get_yaxis_transform(),
                            ha="right", va="bottom", color=fs.INK_MUTED,
                            fontsize=fs.mpl.rcParams["xtick.labelsize"] - fs.s(0.5))
            if j == 0:
                ax.set_ylabel(ylab)
        arm_title(axes[0, j], m, sub["run"].nunique())
        axes[1, j].set_xlim(0, sub["day"].max())
    axes[1, len(modes) // 2].set_xlabel("Time (days)")
    for i, (a, b, _) in enumerate(rows):
        axes[i, -1].legend(handles=[Line2D([], [], color=fs.INK, ls=a[2], label=a[1]),
                                    Line2D([], [], color=fs.INK, ls=b[2], label=b[1])],
                           loc="center right", bbox_to_anchor=(1.0, 0.62 if i == 0 else 0.75))
    fig.legend(handles=fs.schedule_legend_handles(), loc="outside lower center", ncol=2)
    fs.panel_labels(axes[:, 0])
    return fs.save(fig, "fig08_vascular_oxygenation", out)


# =============================================================================
# 4 -- spatial morphology (old 34)
# =============================================================================
def fig_spatial(data_dir, out, crop_px=215, last_only=False):
    files = sorted(glob.glob(os.path.join(data_dir, "sp_*.csv")))
    frames = [read_spatial(f) for f in files if os.path.getsize(f) > 0]
    if not frames:
        return []
    sp = pd.concat(frames, ignore_index=True)
    modes = [m for m in fs.TREATMENT_ORDER if m in sp["mode"].unique()]
    ticks = sorted(sp["tick"].unique())
    if last_only:
        ticks = ticks[-1:]
    nrow = len(ticks) + 1                       # last row: zoom on the invasive rim at the final time
    fig, axes = fs.figure(nrow, len(modes), width="double",
                          height_mm=183 / len(modes) * nrow + 14)
    ZOOM_HALF = 40                               # px (= 0.8 mm) half-width of the zoom window
    pal = dict(growOx=fs.GROW, growGly=fs.GROW_LIGHT, goOx=fs.GO, goGly=fs.GO_LIGHT,
               q="#BDBDBD", v=fs.TISSUE, vocc=fs.VESSEL_OCCLUDED)
    rgb = {k: np.array(fs.mpl.colors.to_rgb(v)) for k, v in pal.items()}
    n = 2 * crop_px + 1
    for j, m in enumerate(modes):
        for i, t in enumerate(ticks):
            ax = axes[i, j]
            d = sp[(sp["mode"] == m) & (sp["tick"] == t)]
            d = d[(d["x"].abs() <= crop_px) & (d["y"].abs() <= crop_px)]
            img = np.ones((n, n, 3))
            X, Y = d["x"].to_numpy() + crop_px, d["y"].to_numpy() + crop_px
            vessel = d["isVessel"].to_numpy() == 1
            q = d["quiescent"].to_numpy() == 1
            go = d["type"].to_numpy() == 1
            hyp = d["localO2"].to_numpy() < fs.HYPOXIA_O2
            col = np.where(go[:, None], np.where(hyp[:, None], rgb["goGly"], rgb["goOx"]),
                           np.where(hyp[:, None], rgb["growGly"], rgb["growOx"]))
            col[q & ~vessel] = rgb["q"]
            col[vessel] = rgb["v"]
            img[Y, X] = col
            ax.imshow(img, origin="lower", interpolation="nearest")
            if i == len(ticks) - 1:                # remember the final frame for the zoom row
                cells_xy = np.hypot(d["x"].to_numpy()[~vessel], d["y"].to_numpy()[~vessel])
                R = np.percentile(cells_xy, 97) if len(cells_xy) else crop_px / 2
                cx = int(np.clip(crop_px + 0.78 * R, ZOOM_HALF, n - ZOOM_HALF - 1)); cy = crop_px
                zax = axes[nrow - 1, j]
                zax.imshow(img[cy - ZOOM_HALF:cy + ZOOM_HALF + 1, cx - ZOOM_HALF:cx + ZOOM_HALF + 1],
                           origin="lower", interpolation="nearest")
                zax.set_xticks([]); zax.set_yticks([])
                for sp_ in zax.spines.values():
                    sp_.set_color(fs.INK); sp_.set_linewidth(fs.s(0.8))
                ax.add_patch(fs.mpl.patches.Rectangle((cx - ZOOM_HALF, cy - ZOOM_HALF), 2 * ZOOM_HALF, 2 * ZOOM_HALF,
                                                      fill=False, ec=fs.INK, lw=fs.s(0.8), zorder=5))
                if j == 0:
                    zax.set_ylabel(f"Rim, day {day_label(t)}\n(zoom)", fontweight="bold")
                    fs.scalebar(zax, 500 / PIXEL_UM, "0.5 mm")
            if 0 < (~vessel).sum() < 3000:   # tiny populations: draw cells as dots so they stay visible
                cells = ~vessel
                ax.scatter(X[cells], Y[cells], c=col[cells], s=fs.s(14), lw=fs.s(0.4), edgecolors="white", zorder=3)
            ax.set_xticks([]); ax.set_yticks([])
            for sp_ in ax.spines.values():
                sp_.set_visible(False)
            ncell = int((~vessel).sum())
            ax.text(0.98, 0.02, f"{ncell:,} cells", transform=ax.transAxes, ha="right", va="bottom",
                    color=fs.INK_MUTED, fontsize=fs.mpl.rcParams["xtick.labelsize"] - fs.s(0.5))
            if i == 0:
                arm_title(ax, m)
                ax.title.set_ha("left")
            if j == 0:
                ax.set_ylabel(f"Day {day_label(t)}", fontweight="bold")
            if i == len(ticks) - 1 and j == 0:
                fs.scalebar(ax, 1000 / PIXEL_UM, "1 mm")
    h = [Patch(fc=pal[k], label=l) for k, l in
         [("growOx", "Grow–Ox"), ("growGly", "Grow–Gly"), ("goOx", "Go–Ox"), ("goGly", "Go–Gly"),
          ("q", "Quiescent"), ("v", "Capillary")]]
    fig.legend(handles=h, loc="outside lower center", ncol=len(h))
    return fs.save(fig, "fig09_spatial_morphology", out)


# =============================================================================
# 5 -- drug delivery, missed doses, replicate spread (old 21)
# =============================================================================
def fig_delivery(ts, out):
    sub = ts[ts["mode"] == "PULSED_DRUG"]
    if sub.empty:
        return []
    c = fs.TREATMENT["PULSED_DRUG"]
    fig, axes = fs.figure(2, 1, width="double", height_mm=120, sharex=True)
    ax = axes[0, 0]
    runs = sorted(sub["run"].unique())
    one = sub[sub["run"] == runs[0]].sort_values("day")
    fs.shade_schedule(ax, one["day"], one["scheduledDrugOn"], on_color=fs.DRUG_ON_SHADE, off_color="white")
    missed = (one["scheduledDrugOn"] == 1) & (one["actuallyDosed"] == 0)
    t_ = one["day"].to_numpy(); m_ = missed.to_numpy()
    for k in np.where(np.diff(np.r_[0, m_.astype(int), 0]) == 1)[0]:     # hatched band per missed course
        k1 = k + np.argmin(m_[k:]) if not m_[k:].all() else len(m_)
        ax.axvspan(t_[k], t_[min(k1, len(t_) - 1)], fc="white", ec=fs.MISSED_DOSE, hatch="////",
                   lw=0, zorder=1)
    ax.plot(one["day"], one["drugLevel"], color=c, zorder=3)
    ax.set_ylabel("Plasma drug level\n(model units)")
    ax.set_title("Single pulsed replicate")
    ax.legend(handles=[Line2D([], [], color=c, label="Drug level"),
                       Patch(fc=fs.DRUG_ON_SHADE, label="Dose scheduled"),
                       Patch(fc="white", ec=fs.MISSED_DOSE, hatch="////", lw=0,
                             label="Dose withheld (missed or toxicity hold)")],
              loc="upper left", bbox_to_anchor=(1.01, 1))

    ax = axes[1, 0]
    g = sub.groupby("day")["drugLevel"]
    q10, q90, q25, q75 = g.quantile(0.10), g.quantile(0.90), g.quantile(0.25), g.quantile(0.75)
    s = summarize(sub, "drugLevel", by=("day",))
    ax.fill_between(q10.index, q10, q90, color=c, alpha=0.18, lw=0)
    ax.fill_between(q25.index, q25, q75, color=c, alpha=0.35, lw=0)
    ax.plot(s["day"], s["mean"], color=fs.INK, lw=fs.s(1.4))
    ax.set_ylabel("Plasma drug level\n(model units)")
    ax.set_xlabel("Time (days)")
    ax.set_title(f"All pulsed replicates (n = {len(runs)})")
    ax.legend(handles=[Line2D([], [], color=fs.INK, lw=fs.s(1.4), label="Mean"),
                       Patch(fc=c, alpha=0.5, label="Interquartile range"),
                       Patch(fc=c, alpha=0.2, label="10th–90th percentile")],
              loc="upper left", bbox_to_anchor=(1.01, 1))
    ax.set_xlim(0, sub["day"].max())
    fs.panel_labels(axes)
    return fs.save(fig, "fig12_drug_delivery", out)


# =============================================================================
# 6 -- time to progression by adherence (old 22)
# =============================================================================
def km_curve(days, events, horizon):
    order = np.argsort(np.where(np.isnan(days), np.inf, days))
    t = np.where(np.isnan(days), horizon, days)[order]
    e = np.asarray(events)[order]
    n = len(t)
    xs, ys, surv = [0.0], [1.0], 1.0
    at_risk = n
    for ti, ei in zip(t, e):
        if ei:
            surv *= (at_risk - 1) / at_risk
            xs += [ti, ti]; ys += [ys[-1], surv]
        at_risk -= 1
    xs.append(horizon); ys.append(ys[-1])
    return np.array(xs), np.array(ys)


def fig_progression(adh, out):
    pr = per_run(adh)
    modes = [m for m in ["METRONOMIC_DRUG", "PULSED_DRUG"] if m in set(pr["mode"])]
    levels = sorted(pr["adherenceProbability"].unique())
    cols = fs.seq_colors(len(levels))
    fig, axes = fs.figure(1, len(modes), width="double", height_mm=78, sharey=True)
    horizon = pr["last_day"].max()
    for ax, m in zip(axes.flat, modes):
        for lvl, c in zip(levels, cols):
            g = pr[(pr["mode"] == m) & (pr["adherenceProbability"] == lvl)]
            if g.empty:
                continue
            x, y = km_curve(g["prog_day"].to_numpy(), g["progressed"].to_numpy(), horizon)
            ax.plot(x, y, color=c, drawstyle="default")
        first = pr.loc[pr["progressed"], "prog_day"].min()
        x0 = max(0, 10 * np.floor((first - 15) / 10)) if np.isfinite(first) else 0
        ax.set_xlim(x0, horizon)
        ax.set_ylim(-0.02, 1.08)
        arm_title(ax, m)
        ax.set_xlabel("Time (days)")
        n = pr[pr["mode"] == m].groupby("adherenceProbability").size().min()
        ax.text(0.02, 0.03, f"n = {n} per level", transform=ax.transAxes, color=fs.INK_MUTED,
                fontsize=fs.mpl.rcParams["xtick.labelsize"])
    axes[0, 0].set_ylabel("Fraction without progression")
    h = [Line2D([], [], color=c, label=f"{l:g}") for l, c in zip(levels, cols)]
    fig.legend(handles=h, loc="outside right center", title="Adherence\nprobability",
               title_fontsize=fs.mpl.rcParams["legend.fontsize"])
    first = pr.loc[pr["progressed"], "prog_day"].min()
    fs.panel_labels(axes)
    return fs.save(fig, "fig13_progression_by_adherence", out)


# =============================================================================
# 7 -- relative dose intensity (old 23 + 24)
# =============================================================================
def fig_rdi(adh, out):
    pr = per_run(adh)
    modes = [m for m in ["METRONOMIC_DRUG", "PULSED_DRUG"] if m in set(pr["mode"])]
    levels = sorted(pr["adherenceProbability"].unique())
    fig, axes = fs.figure(1, len(modes), width="double", height_mm=80, sharey=True)
    for ax, m in zip(axes.flat, modes):
        groups = [pr[(pr["mode"] == m) & (pr["adherenceProbability"] == l)]["rdi"].dropna().to_numpy() for l in levels]
        pos = np.arange(len(levels))
        strip_box(ax, groups, pos, fs.seq_colors(len(levels)))
        ax.plot(pos, levels, color=fs.INK_MUTED, lw=fs.s(0.6), ls=(0, (2, 2)), zorder=2)
        ax.set_xticks(pos, [f"{l:g}" for l in levels])
        ax.set_xlabel("Adherence probability")
        arm_title(ax, m)
        nmin = min(len(g) for g in groups)
        if nmin >= MIN_N_FOR_STATS:
            ref = groups[-1]
            top = max(np.max(g) for g in groups)
            for k in range(len(groups) - 1):
                p = stats.mannwhitneyu(groups[k], ref).pvalue
                ax.text(pos[k], top + 0.05, fs.sig_stars(p), ha="center", fontsize=fs.mpl.rcParams["xtick.labelsize"])
        else:
            small_n_note(ax, nmin)
    axes[0, 0].set_ylabel("Relative dose intensity\n(delivered ÷ scheduled)")
    axes[0, 0].set_ylim(0, 1.12)
    fig.legend(handles=[Line2D([], [], color=fs.INK_MUTED, ls=(0, (2, 2)), label="Expected from adherence alone"),
                        Line2D([], [], marker="o", ls="none", color=fs.INK, ms=fs.s(3), label="Individual replicate")],
               loc="outside lower center", ncol=2)
    fs.panel_labels(axes)
    return fs.save(fig, "fig14_dose_intensity", out)


# =============================================================================
# 8 -- robustness: burden by dose x adherence (old 27)
# =============================================================================
def fig_robustness(dose, out):
    pr = per_run(dose)
    doses = sorted(pr["drugDosePerTick"].unique())
    levels = sorted(pr["adherenceProbability"].unique())
    cols = fs.seq_colors(len(doses))
    fig, axes = fs.figure(1, 1, width="double", height_mm=85)
    ax = axes[0, 0]
    w = 0.8 / len(doses)
    nmin = 99
    for i, lvl in enumerate(levels):
        groups = [pr[(pr["adherenceProbability"] == lvl) & (pr["drugDosePerTick"] == d)]["final"].clip(lower=1).to_numpy()
                  for d in doses]
        pos = i + (np.arange(len(doses)) - (len(doses) - 1) / 2) * w
        strip_box(ax, groups, pos, cols, width=w * 0.85)
        nmin = min(nmin, *(len(g) for g in groups))
        if min(len(g) for g in groups) >= MIN_N_FOR_STATS:
            p = stats.kruskal(*groups).pvalue
            fs.bracket(ax, pos[0], pos[-1], max(np.max(g) for g in groups) * 1.3, fs.sig_stars(p))
    vals = pr["final"].clip(lower=1)
    if vals.max() / vals.min() > 5:          # log only when outcomes span orders of magnitude
        ax.set_yscale("log")
        fs.human_log_axis(ax.yaxis)
        ax.set_ylabel("Tumor cells at day 180 (log scale)")
    else:
        ax.set_ylabel("Tumor cells at day 180")
        ax.yaxis.set_major_formatter(fs.mpl.ticker.FuncFormatter(lambda v, _: f"{v/1000:g}k" if v else "0"))
    ax.set_xticks(range(len(levels)), [f"{l:g}" for l in levels])
    ax.set_xlabel("Adherence probability")
    ax.set_title("Tumor burden by dose and adherence (pulsed)")
    if nmin < MIN_N_FOR_STATS:
        small_n_note(ax, nmin)
    ax.legend(handles=[Patch(fc=c, alpha=0.6, ec=fs.INK, lw=fs.s(0.4), label=f"{d:g}") for d, c in zip(doses, cols)],
              title="Anti-angiogenic\ndose per hour", loc="upper left", bbox_to_anchor=(1.01, 1),
              title_fontsize=fs.mpl.rcParams["legend.fontsize"])
    return fs.save(fig, "fig15_dose_adherence_robustness", out)


# =============================================================================
# 9 -- dose x migration cost (old 26)
# =============================================================================
def fig_dosecost(dc, out):
    pr = per_run(dc)
    doses = sorted(pr["drugDosePerTick"].unique())
    cs = sorted(pr["cBaseline"].unique())
    g = pr.groupby(["cBaseline", "drugDosePerTick"]).agg(fGo=("fGo", "mean"), final=("final", "mean")).reset_index()
    fig, axes = fs.figure(1, 2, width="double", height_mm=82)
    specs = [("fGo", "Go fraction at day 180",
              fs.GO_CMAP, None),
             ("final", "Tumor cells at day 180",
              fs.SEQ_CMAP, "log")]
    for ax, (col, lab, cmap, scale) in zip(axes.flat, specs):
        M = np.full((len(cs), len(doses)), np.nan)
        for _, r in g.iterrows():
            M[cs.index(r["cBaseline"]), doses.index(r["drugDosePerTick"])] = r[col]
        norm = fs.mpl.colors.LogNorm(vmin=max(1, np.nanmin(M)), vmax=np.nanmax(M)) if scale else None
        im = ax.imshow(np.where(M > 0, M, np.nan) if scale else M, cmap=cmap, norm=norm,
                       origin="lower", aspect="auto")
        for (i, j), v in np.ndenumerate(M):
            if np.isnan(v):
                txt = "extinct"
            else:
                txt = f"{v:.2f}" if col == "fGo" else (f"{v/1000:.0f}k" if v >= 1000 else f"{v:.0f}")
            rgba = im.cmap(im.norm(v)) if not np.isnan(v) else (1, 1, 1, 1)
            lum = 0.299 * rgba[0] + 0.587 * rgba[1] + 0.114 * rgba[2]
            ax.text(j, i, txt, ha="center", va="center", color="white" if lum < 0.5 else fs.INK,
                    fontsize=fs.mpl.rcParams["xtick.labelsize"])
        ax.set_xticks(range(len(doses)), [f"{d:g}" for d in doses])
        ax.set_yticks(range(len(cs)), [f"{c:g}" for c in cs])
        ax.set_xticks(np.arange(len(doses) + 1) - 0.5, minor=True)
        ax.set_yticks(np.arange(len(cs) + 1) - 0.5, minor=True)
        ax.grid(which="minor", color="white", lw=fs.s(1.5))
        ax.tick_params(which="minor", length=0)
        for sp_ in ax.spines.values():
            sp_.set_visible(False)
        ax.set_xlabel("Anti-angiogenic dose per hour")
        cb = fig.colorbar(im, ax=ax, fraction=0.05, pad=0.02)
        cb.set_label(lab)
        if scale:
            fs.human_log_axis(cb.ax.yaxis)
        cb.outline.set_visible(False)
    axes[0, 0].set_ylabel("Migration cost, $c$ (ATP units)")
    axes[0, 0].set_title("Go fraction")
    axes[0, 1].set_title("Tumor burden")
    fs.panel_labels(axes)
    return fs.save(fig, "fig16_dose_migration_cost", out)


# =============================================================================
# 10 -- half-life (old 30 + 32 + 33)
# =============================================================================
def fig_halflife(hl, out):
    hl = fill(hl, "drugHalfLife", DEFAULT_HALFLIFE)
    vals = sorted(hl["drugHalfLife"].unique())
    cols = fs.seq_colors(len(vals))
    fig = plt.figure(figsize=(fs.WIDTHS_MM["double"] * fs.MM * fs._CONTEXT["scale"],
                              150 * fs.HEIGHT_BOOST * fs.MM * fs._CONTEXT["scale"]), layout="constrained")
    gs = fig.add_gridspec(2, 3)
    ax_f = fig.add_subplot(gs[0, 0:2])
    ax_e = fig.add_subplot(gs[0, 2])
    lvl_axes = [fig.add_subplot(gs[1, k]) for k in range(3)]
    # (a) Grow fraction over time
    for v, c in zip(vals, cols):
        s = summarize(hl[hl["drugHalfLife"] == v], "f_go", by=("day",))
        ax_f.plot(s["day"], s["mean"], color=c)
    ax_f.set_xlabel("Time (days)")
    ax_f.set_ylabel("Go fraction")
    ax_f.set_title("Go fraction over time")
    ax_f.set_xlim(0, hl["day"].max())
    ax_f.legend(handles=[Line2D([], [], color=c, label=f"{v:g} h") for v, c in zip(vals, cols)],
                title="Half-life", ncol=2, loc="best", title_fontsize=fs.mpl.rcParams["legend.fontsize"])
    # (b) end-point vs half-life
    pr = fill(per_run(hl), "drugHalfLife", DEFAULT_HALFLIFE)
    for v, c in zip(vals, cols):
        g = pr[pr["drugHalfLife"] == v]
        ax_e.scatter(np.full(len(g), v), g["final"].clip(lower=1), color=c, s=fs.s(14), zorder=3, lw=0)
    m = pr.groupby("drugHalfLife")["final"].median().clip(lower=1)
    ax_e.plot(m.index, m.values, color=fs.INK, lw=fs.s(0.8))
    ax_e.yaxis.set_major_formatter(fs.mpl.ticker.FuncFormatter(lambda v, _: f"{v/1000:.0f}k"))
    ax_e.set_xlabel("Drug half-life (h)")
    ax_e.set_ylabel("Tumor cells at day 180")
    ax_e.set_title("Tumor burden")
    # (c) drug level, small multiples for 3 representative half-lives
    picks = [vals[0], vals[len(vals) // 2], vals[-1]]
    ymax = hl["drugLevel"].max() * 1.05
    for ax, v in zip(lvl_axes, picks):
        sub = hl[hl["drugHalfLife"] == v]
        one = sub[sub["run"] == sub["run"].iloc[0]].sort_values("day")
        fs.shade_schedule(ax, one["day"], one["scheduledDrugOn"])
        s = summarize(sub, "drugLevel", by=("day",))
        c = cols[vals.index(v)]
        ax.fill_between(s["day"], s["lo"], s["hi"], color=c, alpha=0.25, lw=0)
        ax.plot(s["day"], s["mean"], color=c)
        ax.set_title(f"t½ = {v:g} h")
        ax.set_ylim(0, ymax)
        ax.set_xlim(0, hl["day"].max())
    lvl_axes[1].set_xlabel("Time (days)")
    lvl_axes[0].set_ylabel("Plasma drug level\n(model units)")
    for ax in lvl_axes[1:]:
        ax.tick_params(labelleft=False)
    fig.legend(handles=fs.schedule_legend_handles(), loc="outside lower center", ncol=2)
    fs.panel_labels([ax_f, ax_e, lvl_axes[0]])
    return fs.save(fig, "fig17_half_life", out)


# =============================================================================
# 11 -- integrated view (old 31) -- shared x, separate honest y axes (no normalizing)
# =============================================================================
def fig_integrated(ts, out):
    modes = [m for m in fs.TREATMENT_ORDER if m in ts["mode"].unique()]
    rows = [("drugLevel", "Anti-angiogenic\ndrug level", None), ("total", "Tumor cells", "log"),
            ("vesselSource", "Vessel O$_2$ source", None), ("f_go", "Go fraction", None)]
    fig, axes = fs.figure(len(rows), len(modes), width="double", height_mm=150, sharex=True, sharey="row")
    for j, m in enumerate(modes):
        sub = ts[ts["mode"] == m]
        c = fs.TREATMENT[m]
        for i, (col, lab, scale) in enumerate(rows):
            ax = axes[i, j]
            if col == "drugLevel" and m in ("NO_DRUG", "CHEMO_ONLY"):
                ax.text(0.5, 0.5, "no anti-angiogenic\ndrug", transform=ax.transAxes, ha="center",
                        va="center", color=fs.INK_MUTED, fontsize=fs.mpl.rcParams["legend.fontsize"])
                ax.tick_params(left=False, labelleft=False)
                ax.spines["left"].set_visible(False)
                if j == 0:
                    ax.set_ylabel(lab)
                continue
            schedule_shade(ax, sub, m)
            s = summarize(sub, col)
            lo, hi, mu = s["lo"], s["hi"], s["mean"]
            use_log = scale == "log" and ts[col].clip(lower=1).max() / ts[col].clip(lower=1).min() > 20
            if use_log:
                lo, hi, mu = lo.clip(lower=1), hi.clip(lower=1), mu.clip(lower=1)
            ax.fill_between(s["day"], lo, hi, color=c, alpha=0.18, lw=0)
            ax.plot(s["day"], mu, color=c)
            if use_log:
                ax.set_yscale("log")
                fs.human_log_axis(ax.yaxis)
            elif scale == "log":          # burden on a linear axis: limits only after the data exist
                ax.set_ylim(0, ts[col].max() * 1.05)
                ax.yaxis.set_major_formatter(fs.mpl.ticker.FuncFormatter(lambda v, _: f"{v/1000:g}k" if v else "0"))
            if j == 0:
                ax.set_ylabel(lab)
        arm_title(axes[0, j], m, sub["run"].nunique())
        axes[-1, j].set_xlim(0, sub["day"].max())
    for j, m in enumerate(modes):                 # drug row: tick labels on the first arm that has the drug
        if m not in ("NO_DRUG", "CHEMO_ONLY"):
            axes[0, j].tick_params(labelleft=True)
            break
    axes[-1, len(modes) // 2].set_xlabel("Time (days)")
    fig.legend(handles=fs.schedule_legend_handles() + [Patch(fc=fs.TREATMENT["METRONOMIC_DRUG"], alpha=0.3, label="95% CI of the mean")],
               loc="outside lower center", ncol=3)
    fs.panel_labels(axes[:, 0])
    return fs.save(fig, "fig11_integrated_response", out)


# =============================================================================
# 12 -- phase plane (Gluzman et al. 2020 style)
# =============================================================================
def fig_phase(ts, out):
    """Go fraction against tumor oxygenation, one path per arm (7-day rolling means of the
    arm means). Starts at day 21, after the initial sorting transient."""
    fig, axes = fs.figure(1, 1, width="single", height_mm=85)
    ax = axes[0, 0]
    modes = [m for m in fs.TREATMENT_ORDER if m in ts["mode"].unique()]
    START_DAY = 21
    ends = []
    for m in modes:
        sub = ts[(ts["mode"] == m) & (ts["total"] > 0)].groupby("day")[["meanO2", "f_go"]].mean()
        sub = sub.rolling(14, center=True, min_periods=7).mean().reset_index()   # one pulsed / chemo cycle
        sub = sub[sub["day"] >= START_DAY]
        x, y = sub["meanO2"].to_numpy(), sub["f_go"].to_numpy()
        c = fs.TREATMENT[m]
        ax.plot(x, y, color=c, lw=fs.s(1.4), zorder=3)
        ax.plot(x[0], y[0], "o", ms=fs.s(4.5), mfc="white", mec=c, mew=fs.s(1.2), zorder=6)
        ax.plot(x[-1], y[-1], "o", ms=fs.s(4.5), mfc=c, mec="white", mew=fs.s(0.6), zorder=6)
        ends.append((x[-1], y[-1], fs.TREATMENT_LABEL[m]))
    ax.margins(x=0.08, y=0.10)
    ax.set_xlabel("Mean tumor O$_2$  (14-day rolling mean)")
    ax.set_ylabel("Fraction of cells playing Go")
    ax.set_title("Go fraction against tumor oxygenation")
    h = [Line2D([], [], color=fs.TREATMENT[m], lw=fs.s(1.4), label=fs.TREATMENT_LABEL[m]) for m in modes]
    h += [Line2D([], [], marker="o", ls="none", mfc="white", mec=fs.INK, ms=fs.s(4.5), label=f"Day {START_DAY}"),
          Line2D([], [], marker="o", ls="none", mfc=fs.INK, mec="white", ms=fs.s(4.5), label="Day 180")]
    ax.legend(handles=h, loc="upper right")
    return fs.save(fig, "fig10_phase_plane", out)


# =============================================================================
# 13 -- outcome map (Basanta et al. 2012 style)
# =============================================================================
OUTCOME_STYLE = {
    "GROW_DOMINANT": ("Grow dominates (>55%)", fs.GROW_TINT),
    "ROUGHLY_EQUAL": ("Coexistence (45–55%)", fs.NEUTRAL_TINT),
    "GO_DOMINANT": ("Go dominates (>55%)", fs.GO_TINT),
    "EXTINCT": ("Extinct", "#FFFFFF"),
}


def fig_outcome(data_dir, out):
    files = glob.glob(os.path.join(data_dir, "sw_*.csv"))
    rows = [pd.read_csv(f, header=None, names=SW_COLS) for f in files if os.path.getsize(f) > 0]
    if not rows:
        return []
    sw = pd.concat(rows).groupby(["cBaseline", "vesselSource"]).agg(
        go=("go", "mean"), total=("total", "mean"),
        outcome=("outcome", lambda v: v.mode().iloc[0])).reset_index()
    cs = sorted(sw["cBaseline"].unique())
    vs = sorted(sw["vesselSource"].unique())
    sw["fgo"] = sw["go"] / sw["total"].replace(0, np.nan)
    grid = np.full((len(vs), len(cs)), np.nan)
    for _, r in sw.iterrows():
        grid[vs.index(r["vesselSource"]), cs.index(r["cBaseline"])] = r["fgo"]
    fig, axes = fs.figure(1, 1, width="onehalf", height_mm=85)
    ax = axes[0, 0]
    cmap = fs.GO_CMAP
    im = ax.imshow(grid, cmap=cmap, origin="lower", aspect="auto")
    for _, r in sw.iterrows():
        i, j = vs.index(r["vesselSource"]), cs.index(r["cBaseline"])
        v = r["fgo"]
        rgba = im.cmap(im.norm(v)) if not np.isnan(v) else (1, 1, 1, 1)
        lum = 0.299 * rgba[0] + 0.587 * rgba[1] + 0.114 * rgba[2]
        ax.text(j, i, "extinct" if np.isnan(v) else f"{v:.0%}", ha="center", va="center",
                color="white" if lum < 0.5 else fs.INK, fontsize=fs.mpl.rcParams["xtick.labelsize"])
    ax.set_xticks(np.arange(len(cs) + 1) - 0.5, minor=True)
    ax.set_yticks(np.arange(len(vs) + 1) - 0.5, minor=True)
    ax.grid(which="minor", color="white", lw=fs.s(1.5))
    ax.tick_params(which="minor", length=0)
    ax.set_xticks(range(len(cs)), [f"{c:g}" for c in cs])
    ax.set_yticks(range(len(vs)), [f"{v:g}" for v in vs])
    ax.set_xlabel("Migration cost, $c$ (ATP units)")
    ax.set_ylabel("Vessel O$_2$ source strength")
    ax.set_title("Go fraction in untreated tumors after 500 h (≈21 days)")
    for sp_ in ax.spines.values():
        sp_.set_visible(False)
    cb = fig.colorbar(im, ax=ax, fraction=0.05, pad=0.02, format=lambda v, _: f"{v:.0%}")
    cb.set_label("Go fraction")
    cb.outline.set_visible(False)
    return fs.save(fig, "fig06_outcome_map", out)



# =============================================================================
# 14 -- game structure: payoff matrices + game-type map
# =============================================================================
OCC_COLORS = dict()   # occupancy uses the shared graphite ramp


def _matrix_panel(ax, o2, title, occ=0.75):
    """Effective 2x2 payoff matrix in a crowded neighborhood: same-type neighbors compete
    for space, so Grow-Grow and Go-Go payoffs are discounted by (1 - occupancy), exactly as in
    Tumor_Cell.Step(). Arrows show the best response to each neighbor type."""
    from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
    disc = 1 - occ
    M = np.array([[P.grow_grow(o2) * disc, P.grow_go(o2)], [P.go_grow(o2), P.go_go(o2) * disc]])
    best = M.argmax(axis=0)                       # best focal strategy against each neighbor type
    gap = 0.07
    for (i, j), v in np.ndenumerate(M):
        win = best[j] == i
        fc = (fs.GROW_TINT if i == 0 else fs.GO_TINT) if win else "#F4F4F4"
        ax.add_patch(FancyBboxPatch((j + gap, 1 - i + gap), 1 - 2 * gap, 1 - 2 * gap,
                                    boxstyle="round,pad=0,rounding_size=0.06", fc=fc,
                                    ec=(fs.GROW if i == 0 else fs.GO) if win else "none", lw=fs.s(1.0)))
        ax.text(j + 0.5, 1 - i + 0.5, f"{v:.0f}", ha="center", va="center",
                fontsize=fs.mpl.rcParams["font.size"] + fs.s(2),
                fontweight="bold" if win else "normal", color=fs.INK if win else fs.INK_MUTED)
    ax.set_xlim(0, 2); ax.set_ylim(0, 2)
    ax.set_aspect("equal")
    ax.set_xticks([0.5, 1.5], ["Grow", "Go"])
    ax.set_yticks([1.5, 0.5], ["Grow", "Go"])
    ax.xaxis.set_ticks_position("top"); ax.xaxis.set_label_position("top")
    ax.set_xlabel("Neighbor plays", labelpad=fs.s(4))
    ax.set_ylabel("Focal cell plays")
    ax.tick_params(length=0)
    for sp_ in ax.spines.values():
        sp_.set_visible(False)
    ax.set_title(title)
    return M, best


def fig_game(out):
    """Fig 1: the game. Top: the payoff matrix and what it implies (best replies). Bottom: the
    same game as payoff curves, showing the stable mix it produces."""
    occ = 0.75
    f = np.linspace(0, 1, 201)
    fig = plt.figure(figsize=(fs.WIDTHS_MM["double"] * fs.MM * fs._CONTEXT["scale"],
                              150 * fs.HEIGHT_BOOST * fs.MM * fs._CONTEXT["scale"]), layout="constrained")
    gs = fig.add_gridspec(2, 2, height_ratios=[0.85, 1])
    conds = [(0.8, "Normoxic payoff matrix (O$_2$ = 0.8)"), (0.1, "Hypoxic payoff matrix (O$_2$ = 0.1)")]
    mats, lines = [], []
    for k, (o2, title) in enumerate(conds):
        ax = fig.add_subplot(gs[0, k])
        M, best = _matrix_panel(ax, o2, title, occ)
        verdict = ("Outlined = the better reply to each neighbor. Each strategy does best against the other, so neither can take over: a stable mix"
                   if best[0] == 1 and best[1] == 0 else
                   "Grow is the best reply to both, so Grow takes over" if (best == 0).all() else
                   "Go is the best reply to both, so Go takes over" if (best == 1).all() else
                   "Each strategy does best against itself: whichever is common wins")
        mats.append(ax)
        ax = fig.add_subplot(gs[1, k])
        pgo, pgrow = P.neighborhood_payoffs(o2, f, occ)
        ax.plot(f, pgrow, color=fs.GROW)
        ax.plot(f, pgo, color=fs.GO)
        d = pgo - pgrow
        for i in np.where(np.diff(np.sign(d)) != 0)[0]:
            fx = f[i] - d[i] * (f[i + 1] - f[i]) / (d[i + 1] - d[i])
            fy = np.interp(fx, f, pgo)
            ax.plot(fx, fy, "o", ms=fs.s(5), mfc=fs.INK, mec=fs.INK, zorder=5)
            ax.axvline(fx, color=fs.INK_MUTED, lw=fs.s(0.5), ls=(0, (2, 2)), zorder=1)
            ax.text(fx, 0.16, f" $x^*$ = {fx:.2f}", transform=ax.get_xaxis_transform(),
                    ha="left", va="center", fontsize=fs.mpl.rcParams["legend.fontsize"])
        for x0 in (0.04, 0.96):
            dx = np.sign(np.interp(x0, f, d))
            ax.annotate("", xy=(x0 + dx * 0.13, 0.05), xytext=(x0, 0.05), xycoords=ax.get_xaxis_transform(),
                        arrowprops=dict(arrowstyle="-|>", color=fs.INK, lw=fs.s(0.9), mutation_scale=fs.s(8)))
        ax.set_xlim(0, 1)
        ax.set_xlabel("Fraction of neighbors playing Go")
        ax.set_title(f"Expected payoffs (O$_2$ = {o2:g}, occupancy {occ:g})")
        fs.direct_label(ax, 1.0, pgrow[-1], "Grow", None)
        fs.direct_label(ax, 1.0, pgo[-1], "Go", None)
        if k == 0:
            ax.set_ylabel("Expected payoff (ATP units)")
        lines.append(ax)
    fs.panel_labels(mats + lines)
    return fs.save(fig, "fig01_game_payoffs", out)


def fig_game_structure(out):
    """Fig 2: where the stable mix sits -- (a) across oxygen and crowding at the model's
    migration cost, (b) across migration cost and crowding, showing when the game changes type."""
    fig, axes = fs.figure(1, 2, width="double", height_mm=82)
    ax = axes[0, 0]
    o2 = np.linspace(0.02, 1.0, 150)
    oc = np.linspace(0.05, 1.0, 150)
    O, C = np.meshgrid(o2, oc)
    d0 = np.subtract(*P.neighborhood_payoffs(O, 0.0, C))
    d1 = np.subtract(*P.neighborhood_payoffs(O, 1.0, C))
    fstar = np.where((d0 > 0) & (d1 < 0), d0 / (d0 - d1), np.where(d0 <= 0, 0.0, 1.0))
    im = ax.pcolormesh(O, C, fstar, cmap=fs.GO_CMAP, vmin=0, vmax=0.6, shading="auto", rasterized=True)
    cs = ax.contour(O, C, fstar, levels=[0.1, 0.2, 0.3, 0.4], colors="white", linewidths=fs.s(0.6))
    ax.clabel(cs, fmt=lambda v: f"{v:.0%}", fontsize=fs.mpl.rcParams["xtick.labelsize"] - fs.s(1))
    ax.set_xlabel("Local O$_2$")
    ax.set_ylabel("Neighborhood occupancy")
    ax.set_title("Equilibrium Go fraction")
    cb = fig.colorbar(im, ax=ax, fraction=0.05, pad=0.02)
    cb.set_label("Go fraction at equilibrium")
    cb.outline.set_visible(False)

    a3 = axes[0, 1]
    c_save = P.c_baseline
    cs_ = np.linspace(0, 100, 201)
    occ = np.linspace(0.02, 1.0, 197)
    Cg, Og = np.meshgrid(cs_, occ)
    xstar = np.full_like(Cg, np.nan)
    D0 = np.zeros_like(Cg)
    for j, c in enumerate(cs_):
        P.c_baseline = c
        t = P.game_type(0.8, occ)
        dd0, dd1 = P.delta(0.8, 0.0, occ), P.delta(0.8, 1.0, occ)
        D0[:, j] = dd0
        xstar[:, j] = np.where(t == 1, dd0 / (dd0 - dd1), np.nan)
    P.c_baseline = c_save
    a3.contourf(Cg, Og, D0, levels=[-1e9, 0, 1e9], colors=[fs.GROW_TINT, fs.GO_TINT])
    cl = a3.contour(Cg, Og, xstar, levels=[0.1, 0.2, 0.3, 0.4], colors=fs.GO, linewidths=fs.s(0.7))
    a3.clabel(cl, fmt=lambda v: f"{v:.0%} Go", fontsize=fs.mpl.rcParams["xtick.labelsize"] - fs.s(1))
    a3.contour(Cg, Og, D0, levels=[0], colors=fs.INK, linewidths=fs.s(1.2))
    a3.axvline(c_save, color=fs.INK, lw=fs.s(0.6), ls=(0, (2, 2)))
    a3.text(c_save, 1.0, " default", va="bottom", ha="left", transform=a3.get_xaxis_transform(),
            fontsize=fs.mpl.rcParams["xtick.labelsize"] - fs.s(0.5), color=fs.INK_MUTED)
    a3.text(70, 0.12, "Grow dominates", ha="center", va="center", fontweight="semibold", color=fs.INK)
    a3.text(56, 0.965, "Stable Go–Grow mix", ha="center", va="center",
            fontweight="semibold", color=fs.INK, bbox=dict(fc=fs.GO_TINT, ec="none", pad=fs.s(2)), zorder=6)
    a3.set_xlabel("Migration cost, $c$ (ATP units)")
    a3.set_ylabel("Neighborhood occupancy")
    a3.set_title("Game classification (O$_2$ = 0.8)")
    fs.panel_labels(axes)
    return fs.save(fig, "fig02_game_structure", out)


# =============================================================================
# 15 -- selection dynamics: gradient of selection, replicator flow, theory vs ABM
# =============================================================================
def fig_selection(ts, out):
    occs = [0.25, 0.5, 0.75, 1.0]
    cols = fs.seq_colors(len(occs), **OCC_COLORS)
    x = np.linspace(0, 1, 401)
    fig, axes = fs.figure(1, 3, width="double", height_mm=80)
    ax = axes[0, 0]
    ax.axhline(0, color=fs.INK_MUTED, lw=fs.s(0.5))
    for oc, c in zip(occs, cols):
        g = P.replicator_rhs(x, 0.8, oc)
        ax.plot(x, g, color=c)
        d = P.delta(0.8, x, oc)
        for i in np.where(np.diff(np.sign(d)) != 0)[0]:
            ax.plot(x[i], 0, "o", ms=fs.s(4.5), color=c, mec=fs.INK, mew=fs.s(0.5), zorder=5)
    ax.set_xlabel("Go fraction, $x$")
    ax.set_ylabel("Selection gradient  $x(1-x)\\,\\Delta\\pi$")
    ax.set_title("Gradient of selection (O$_2$ = 0.8)")
    ax.legend(handles=[Line2D([], [], color=c, label=f"{oc:g}") for oc, c in zip(occs, cols)] +
              [Line2D([], [], marker="o", ls="none", color=fs.INK_MUTED, mec=fs.INK, ms=fs.s(4), label="stable equilibrium")],
              title="Neighborhood\noccupancy", loc="lower left", alignment="left")

    ax = axes[0, 1]
    t = np.linspace(0, 0.05, 400)
    from scipy.integrate import odeint
    for x0 in [0.02, 0.15, 0.3, 0.6, 0.8, 0.98]:
        sol = odeint(lambda y, _: P.replicator_rhs(np.clip(y, 0, 1), 0.8, 0.9), [x0], t)[:, 0]
        ax.plot(t * 1000, sol, color=fs.GO, lw=fs.s(1.0), alpha=0.85)
    xe = P.meanfield_fixed_point(0.8, 0.9)
    ax.set_ylim(0, 1)
    ax.set_xlim(0, 40)
    ax.set_xlabel("Time (arbitrary units)")
    ax.set_ylabel("Go fraction, $x$")
    ax.set_title("Replicator dynamics (occupancy 0.9)")
    if False: ax.text(0.97, 0.03, "", transform=ax.transAxes, ha="right", va="bottom",
            fontsize=fs.mpl.rcParams["xtick.labelsize"] - fs.s(0.5), color=fs.INK_MUTED)

    ax = axes[0, 2]
    ends = []
    if ts is not None:
        for m in [m for m in fs.TREATMENT_ORDER if m in ts["mode"].unique()]:
            sub = ts[(ts["mode"] == m) & (ts["total"] > 1000)]
            sm = summarize(sub, "f_go", by=("day",))
            o2 = sub.groupby("day")["meanO2"].mean().rolling(7, center=True, min_periods=1).mean()
            days = o2.index.to_numpy()[::3]
            theo = [P.meanfield_fixed_point(max(v, 0.01), 0.9) for v in o2.to_numpy()[::3]]
            ax.plot(days, theo, color=fs.TREATMENT[m], lw=fs.s(0.9), ls=(0, (3, 2)))
            ax.plot(sm["day"], sm["mean"], color=fs.TREATMENT[m], lw=fs.s(1.2))
            ends.append((sm["day"].iloc[-1], sm["mean"].iloc[-1], fs.TREATMENT_LABEL[m]))
        ax.set_xlim(0, ts["day"].max())
    ax.set_ylim(0.38, 0.72)
    ax.set_xlabel("Time (days)")
    ax.set_ylabel("Go fraction")
    ax.set_title("Simulation vs mean-field prediction")
    arms = [m for m in fs.TREATMENT_ORDER if ts is not None and m in ts["mode"].unique()]
    ax.legend(handles=[Line2D([], [], color=fs.INK, lw=fs.s(1.2), label="Simulation"),
                       Line2D([], [], color=fs.INK, lw=fs.s(0.9), ls=(0, (3, 2)),
                              label="Mean-field prediction")] +
              [Line2D([], [], color=fs.TREATMENT[m], lw=fs.s(1.4), label=fs.TREATMENT_LABEL[m]) for m in arms],
              loc="lower right", ncol=2, columnspacing=fs.s(0.8), handlelength=fs.s(1.0))
    fs.panel_labels(axes)
    return fs.save(fig, "fig03_selection_dynamics", out)


# =============================================================================
# 16 -- the strategy-update rule and switching activity in the ABM
# =============================================================================
def fig_switching(ts, out):
    fig, axes = fs.figure(1, 2, width="double", height_mm=80)
    ax = axes[0, 0]
    d = np.linspace(-400, 400, 801)
    for x0, x1 in ((-185, -45), (45, 185)):
        ax.axvspan(x0, x1, color=fs.NEUTRAL_TINT, lw=0, zorder=0)
    ax.text(0.03, 0.97, "shaded: typical |Δπ|\nin the model (45–185)", ha="left", va="top",
            transform=ax.transAxes, fontsize=fs.mpl.rcParams["xtick.labelsize"] - fs.s(0.8),
            color=fs.INK_MUTED)
    betas = [0.005, 0.01, 0.02]
    cols = fs.seq_colors(3)
    handles = []
    for b, c in zip(betas, cols):
        p = 1 / (1 + np.exp(-b * d))
        lw = fs.s(1.8) if b == 0.01 else fs.s(1.0)
        ax.plot(d, p, color=c, lw=lw)
        handles.append(Line2D([], [], color=c, lw=lw, label=f"β = {b:g}" + ("  (model)" if b == 0.01 else "")))
    p = 1 / (1 + np.exp(-0.01 * d))
    k = P.PHENOTYPE_SWITCH_COMMITMENT
    ax.plot(d, p ** k / (p ** k + (1 - p) ** k), color=fs.INK, ls=(0, (3, 1.5)), lw=fs.s(1.2))
    handles.append(Line2D([], [], color=fs.INK, ls=(0, (3, 1.5)), lw=fs.s(1.2),
                          label=f"model β, after {k}-draw commitment"))
    ax.legend(handles=handles, loc="lower right")
    ax.set_xlabel("Payoff advantage of Go,  Δπ = π$_{Go}$ − π$_{Grow}$")
    ax.set_ylabel("Probability of choosing Go")
    ax.set_title("Fermi update rule")
    ax.set_xlim(-400, 400)

    ax = axes[0, 1]
    ends = []
    if ts is not None:
        for m in [m for m in fs.TREATMENT_ORDER if m in ts["mode"].unique()]:
            sub = ts[ts["mode"] == m].sort_values(["run", "day"]).copy()
            sub["rate"] = sub.groupby("run")["cumSwitches"].diff() / sub["total"].replace(0, np.nan) * 1000
            sub = sub[sub["total"] > 1000]
            sm = sub.groupby("day")["rate"].mean().rolling(5, center=True, min_periods=1).mean()
            ax.plot(sm.index, sm.values, color=fs.TREATMENT[m])
            ends.append((sm.index[-1], sm.values[-1], fs.TREATMENT_LABEL[m]))
        ax.set_xlim(0, ts["day"].max())
    ax.set_ylim(bottom=0)
    ends_label(ax, ends, pad=0.075)
    ax.set_xlabel("Time (days)")
    ax.set_ylabel("Strategy switches per 1,000 cells per day")
    ax.set_title("Switching activity in the ABM")
    fs.panel_labels(axes)
    return fs.save(fig, "fig04_switching_rule", out)


# =============================================================================
# 17 -- equilibrium Go share vs migration cost: theory curve + ABM sweep points
# =============================================================================
def fig_cost_equilibrium(data_dir, out):
    c_save = P.c_baseline
    cs = np.linspace(0, 40, 81)
    fig, axes = fs.figure(1, 1, width="onehalf", height_mm=85)
    ax = axes[0, 0]
    occs = [0.75, 0.9, 1.0]
    cols = fs.seq_colors(len(occs), **OCC_COLORS)
    for oc, c in zip(occs, cols):
        xs = []
        for cc in cs:
            P.c_baseline = cc
            xs.append(P.meanfield_fixed_point(0.8, oc))
        ax.plot(cs, xs, color=c)
        fs.direct_label(ax, cs[-1], xs[-1], f"theory (O$_2$ 0.8), occ. {oc:g}", None)
    P.c_baseline = c_save
    files = glob.glob(os.path.join(data_dir, "sw_*.csv"))
    rows = [pd.read_csv(f, header=None, names=SW_COLS) for f in files if os.path.getsize(f) > 0]
    if rows:
        sw = pd.concat(rows)
        sw = sw[sw["total"] > 0]
        sw["fgo"] = sw["go"] / sw["total"]
        rng = np.random.default_rng(3)
        ax.scatter(sw["cBaseline"] + rng.uniform(-0.6, 0.6, len(sw)), sw["fgo"], s=fs.s(10), color=fs.GO,
                   alpha=0.7, lw=0, zorder=4, label="ABM (untreated, 500 h ≈ 21 days; one dot per vessel-supply level)")
        mean = sw.groupby("cBaseline")["fgo"].mean()
        ax.plot(mean.index, mean.values, color=fs.GO, lw=fs.s(0.8), ls=(0, (2, 1.5)), zorder=3)
        ax.legend(loc="lower left")
    ax.set_xlabel("Migration cost, $c$ (ATP units)")
    ax.set_ylabel("Equilibrium Go fraction")
    ax.set_title("Raising the cost of moving shrinks the Go share")
    ax.set_xlim(0, 40)
    return fs.save(fig, "fig05_cost_equilibrium", out)


# =============================================================================
# 18 -- robustness: necrosis threshold sensitivity (fix 4)
# =============================================================================
def fig_necrosis(nec, out):
    pr = per_run(nec)
    pr["necrosisThreshold"] = pr["run"].str.extract(r"_n([\d.]+)_").astype(float)
    modes = [m for m in fs.TREATMENT_ORDER if m in set(pr["mode"])]
    fig, axes = fs.figure(1, 2, width="double", height_mm=78)
    for ax, (col, lab) in zip(axes.flat, [("final", "Tumor cells at day 180"), ("fGo", "Go fraction at day 180")]):
        for m in modes:
            g = pr[pr["mode"] == m].groupby("necrosisThreshold")[col]
            x = g.mean().index.to_numpy()
            ax.plot(x, g.mean().clip(lower=1) if col == "final" else g.mean(), "-o", color=fs.TREATMENT[m],
                    ms=fs.s(4), mec="white", mew=fs.s(0.5))
            for t, grp in pr[pr["mode"] == m].groupby("necrosisThreshold"):
                ax.scatter(np.full(len(grp), t), grp[col].clip(lower=1) if col == "final" else grp[col],
                           color=fs.TREATMENT[m], s=fs.s(5), alpha=0.4, lw=0)
        ax.axvline(fs.NECROSIS_O2, color=fs.INK_MUTED, lw=fs.s(0.6), ls=(0, (2, 2)))
        ax.text(fs.NECROSIS_O2, 1.0, " default", transform=ax.get_xaxis_transform(), va="bottom",
                fontsize=fs.mpl.rcParams["xtick.labelsize"] - fs.s(0.5), color=fs.INK_MUTED)
        ax.axvline(fs.HYPOXIA_O2, color=fs.INK_MUTED, lw=fs.s(0.6), ls=(0, (1, 1.5)))
        ax.text(fs.HYPOXIA_O2, 0.02, " glycolysis cutoff", transform=ax.get_xaxis_transform(), va="bottom",
                fontsize=fs.mpl.rcParams["xtick.labelsize"] - fs.s(0.5), color=fs.INK_MUTED)
        ax.set_xlabel("Necrosis O$_2$ threshold")
        ax.set_ylabel(lab)
        if col == "final":
            ax.set_yscale("log"); fs.human_log_axis(ax.yaxis)
    ends_label(axes[0, 0], [(pr["necrosisThreshold"].max(), pr[pr["mode"] == m].groupby("necrosisThreshold")["final"].mean().clip(lower=1).iloc[-1],
                             fs.TREATMENT_LABEL[m]) for m in modes])
    axes[0, 1].legend(handles=[Line2D([], [], color=fs.TREATMENT[m], marker="o", ms=fs.s(4), mec="white",
                                      label=fs.TREATMENT_LABEL[m]) for m in modes], loc="upper left", bbox_to_anchor=(0.36, 1.0))
    axes[0, 0].set_title("Tumor burden")
    axes[0, 1].set_title("Go fraction")
    fs.panel_labels(axes)
    return fs.save(fig, "fig18_necrosis_sensitivity", out)


# =============================================================================
# 19 -- which drug does what: anti-angiogenic vs irinotecan vs both (fix 5)
# =============================================================================
ARM_LABEL = {"both": "Anti-angiogenic + irinotecan", "aa": "Anti-angiogenic only", "chemo": "Irinotecan only"}
ARM_STYLE = {"both": "-", "aa": (0, (4, 1.5)), "chemo": (0, (1, 1.2))}


def fig_arms(arms, out, ts=None):
    arms = arms.copy()
    arms["arm"] = arms["run"].str.extract(r"_(both|aa|chemo)_")[0]
    modes = [m for m in ["METRONOMIC_DRUG", "PULSED_DRUG"] if m in set(arms["mode"])]
    fig, axes = fs.figure(1, len(modes), width="double", height_mm=80, sharey=True)
    for ax, m in zip(axes.flat, modes):
        if ts is not None:
            s0 = summarize(ts[ts["mode"] == "NO_DRUG"], "total", by=("day",))
            ax.plot(s0["day"], s0["mean"].clip(lower=1), color=fs.TREATMENT["NO_DRUG"], lw=fs.s(1.0))
        ends = []
        for arm in ["both", "aa", "chemo"]:
            sub = arms[(arms["mode"] == m) & (arms["arm"] == arm)]
            if sub.empty:
                continue
            sm = summarize(sub, "total", by=("day",))
            ax.plot(sm["day"], sm["mean"].clip(lower=1), color=fs.TREATMENT[m], ls=ARM_STYLE[arm])
        ax.yaxis.set_major_formatter(fs.mpl.ticker.FuncFormatter(lambda v, _: f"{v/1000:g}k" if v else "0"))
        arm_title(ax, m)
        ax.set_xlabel("Time (days)")
        ax.set_xlim(0, arms["day"].max())
    axes[0, 0].set_ylabel("Tumor cells")
    h = [Line2D([], [], color=fs.INK, ls=ARM_STYLE[a], label=ARM_LABEL[a]) for a in ["both", "aa", "chemo"]]
    if ts is not None:
        h.append(Line2D([], [], color=fs.TREATMENT["NO_DRUG"], label="Untreated"))
    fig.legend(handles=h, loc="outside lower center", ncol=len(h))
    fs.panel_labels(axes)
    return fs.save(fig, "fig19_drug_components", out)


# =============================================================================
# 20 -- toxicity holds: how much delivered dose do they cost? (fix 7)
# =============================================================================
def fig_toxicity(tox, out, ts=None):
    pr = per_run(tox)
    pr["hold"] = pr["run"].str.extract(r"_h(\d+)_").astype(float)
    modes = [m for m in ["METRONOMIC_DRUG", "PULSED_DRUG"] if m in set(pr["mode"])]
    fig, axes = fs.figure(1, 2, width="double", height_mm=75)
    for ax, (col, lab) in zip(axes.flat, [("rdi", "Relative dose intensity"), ("final", "Tumor cells at day 180")]):
        for m in modes:
            sub = pr[pr["mode"] == m]
            g = sub.groupby("hold")[col].mean()
            jit = {"METRONOMIC_DRUG": -0.35, "PULSED_DRUG": 0.35}.get(m, 0)
            ax.scatter(sub["hold"] / 24 + jit, sub[col], color=fs.TREATMENT[m], s=fs.s(6), alpha=0.45, lw=0)
            ax.plot(g.index / 24, g, "-o", color=fs.TREATMENT[m],
                    ms=fs.s(4), mec="white", mew=fs.s(0.5), label=fs.TREATMENT_LABEL[m])
        ax.set_xlabel("Toxicity-hold length (days)")
        ax.set_ylabel(lab)
        if col == "final":
            ax.yaxis.set_major_formatter(fs.mpl.ticker.FuncFormatter(lambda v, _: f"{v/1000:g}k" if v else "0"))
            if ts is not None:      # reference arms at day 180 (no anti-angiogenic drug)
                last = ts[ts["day"] == ts["day"].max()]
                for ref in ["NO_DRUG", "CHEMO_ONLY"]:
                    v = last.loc[last["mode"] == ref, "total"].mean()
                    if np.isfinite(v):
                        ax.axhline(v, color=fs.TREATMENT[ref], lw=fs.s(0.9), ls=(0, (4, 2)), zorder=1)
                        ax.annotate(fs.TREATMENT_LABEL[ref], (1, v), xycoords=("axes fraction", "data"),
                                    xytext=(fs.s(3), 0), textcoords="offset points", va="center",
                                    color=fs.INK, fontsize=fs.mpl.rcParams["legend.fontsize"], annotation_clip=False)
        else:
            ax.set_ylim(0, 1.05)
    axes[0, 0].legend(loc="lower left")
    axes[0, 1].legend(handles=[Line2D([], [], color=fs.TREATMENT[m], marker="o", ms=fs.s(4), mec="white",
                                      label=fs.TREATMENT_LABEL[m]) for m in modes], loc="upper left")
    axes[0, 0].set_title("Delivered dose intensity (adherence 1.0)")
    axes[0, 1].set_title("Tumor burden")
    fs.panel_labels(axes)
    return fs.save(fig, "fig20_toxicity_holds", out)


# =============================================================================
# PHENOTYPIC SPECTRUM -- continuous go-grow trait g (0 = pure Grow, 1 = pure Go)
# =============================================================================
TRAIT_CMAP = fs.TRAIT_CMAP      # Grow -> neutral gray ("both") -> Go
DENSITY_CMAP = fs.SEQ_CMAP
K_TITLE = {-150: "Generalism penalized", 0: "Linear trade-off", 150: "Generalism favored"}


def load_traits(d, name="spectrum"):
    files = sorted(glob.glob(os.path.join(d, name, "*.csv")))
    frames = []
    for f in files:
        if os.path.getsize(f) == 0:
            continue
        t = pd.read_csv(f, header=None, names=TR_COLS, keep_default_na=False)
        t["run"] = os.path.basename(f)
        frames.append(t)
    if not frames:
        return None
    t = pd.concat(frames, ignore_index=True)
    t["k"] = t["run"].str.extract(r"_k(-?\d+)_")[0].astype(float)
    t["day"] = t["tick"] / 24.0
    B = t[BINS].to_numpy(float)
    tot = B.sum(1, keepdims=True).clip(min=1)
    t["specialists"] = (B[:, :2].sum(1) + B[:, -2:].sum(1)) / tot[:, 0]   # g < 0.1 or g > 0.9
    return t


def _trait_axis(ax):
    """Color strip on the y axis so 'up = Go, down = Grow' reads at a glance."""
    strip = ax.inset_axes([-0.03, 0, 0.018, 1])
    strip.imshow(np.linspace(0, 1, 100)[:, None], cmap=TRAIT_CMAP, aspect="auto", origin="lower")
    strip.set_axis_off()
    ax.set_yticks([0, 0.5, 1], ["Grow  0", "0.5", "Go  1"])
    ax.tick_params(axis="y", pad=fs.s(9))


def day_label(t_hours):
    """Label a snapshot tick in days; the last cell step (tick 4296) is the end-of-run state, day 180."""
    d = round(t_hours / 24)
    return 180 if d >= 179 else d


def fmt_k(k):
    k = int(k)
    return "0" if k == 0 else f"{'+' if k > 0 else '−'}{abs(k)}"


def fig_trait_evolution(tr, out):
    t = tr[tr["mode"] == "NO_DRUG"]
    ks = [k for k in (-150, 0, 150) if k in set(t["k"])]
    if not ks:
        return []
    fig = plt.figure(figsize=(fs.WIDTHS_MM["double"] * fs.MM * fs._CONTEXT["scale"],
                              130 * fs.HEIGHT_BOOST * fs.MM * fs._CONTEXT["scale"]), layout="constrained")
    gs = fig.add_gridspec(2, len(ks), height_ratios=[1.5, 1])
    tops, bots = [], []
    for j, k in enumerate(ks):
        sub = t[t["k"] == k]
        mean_frac = sub.groupby("day")[BINS].sum()
        mean_frac = mean_frac.div(mean_frac.sum(1).clip(lower=1), axis=0)
        ax = fig.add_subplot(gs[0, j]); tops.append(ax)
        im = ax.imshow(mean_frac.to_numpy().T, origin="lower", aspect="auto", cmap=DENSITY_CMAP,
                       extent=(mean_frac.index.min(), mean_frac.index.max(), 0, 1),
                       norm=fs.mpl.colors.PowerNorm(0.5, vmin=0, vmax=max(0.25, mean_frac.to_numpy().max())))
        ax.set_title(f"{K_TITLE.get(int(k), '')}  (κ = {fmt_k(k)})")
        ax.set_xlabel("Time (days)" if j == len(ks) // 2 else "")
        if j == 0:
            ax.set_ylabel("Go-grow trait, g")
            _trait_axis(ax)
        else:
            ax.set_yticks([0, 0.5, 1], ["", "", ""])
        ax2 = fig.add_subplot(gs[1, j]); bots.append(ax2)
        first = sub[sub["day"] == sub["day"].min()][BINS].sum().to_numpy(float)
        last = sub[sub["day"] == sub["day"].max()][BINS].sum().to_numpy(float)
        first, last = first / max(first.sum(), 1), last / max(last.sum(), 1)
        ax2.bar(G_MID, last, width=0.05 * 0.85, color=TRAIT_CMAP(G_MID), edgecolor="none")
        ax2.step(np.r_[0, G_MID + 0.025], np.r_[first[0], first], where="pre", color=fs.INK_MUTED,
                 lw=fs.s(0.8), ls=(0, (2, 1.5)))
        ax2.set_xlim(0, 1)
        ax2.set_xticks([0, 0.5, 1], ["0\nGrow", "0.5", "1\nGo"])
        ax2.set_xlabel("Go-grow trait, g" if j == len(ks) // 2 else "")
        if j == 0:
            ax2.set_ylabel("Fraction of cells")
        n = sub["run"].nunique()
        ax2.text(0.5, 0.97, f"n = {n}", transform=ax2.transAxes, ha="center", va="top",
                 fontsize=fs.mpl.rcParams["xtick.labelsize"] - fs.s(0.5), color=fs.INK_MUTED)
    ymax = max(a.get_ylim()[1] for a in bots)
    for a in bots:
        a.set_ylim(0, ymax)
    cb = fig.colorbar(im, ax=tops, fraction=0.03, pad=0.01)
    cb.set_label("Fraction of cells")
    cb.outline.set_visible(False)
    fig.legend(handles=[Line2D([], [], color=fs.INK_MUTED, ls=(0, (2, 1.5)), label="Day 0"),
                        Patch(fc=fs.INK_MUTED, label=f"Day {day_label(t['day'].max() * 24)}")], loc="outside lower center", ncol=2)
    fs.panel_labels([tops[0], bots[0]])
    return fs.save(fig, "fig21_trait_evolution", out)


def fig_branching(tr, noplast, out):
    last = tr.sort_values("day").groupby("run").tail(1)
    modes = [m for m in fs.TREATMENT_ORDER if m in set(last["mode"])]
    panels = 3 if noplast is not None else 2
    fig, axes = fs.figure(1, panels, width="double", height_mm=80)
    for ax, (col, lab) in zip(axes.flat[:2], [("specialists", "Specialist cells (g < 0.1 or > 0.9)"),
                                              ("sort", "Rim − core mean trait")]):
        last = last.assign(sort=last["gRim"] - last["gCore"])
        for m in modes:
            g = last[last["mode"] == m].groupby("k")[col]
            ax.plot(g.mean().index, g.mean().values, "-o", color=fs.TREATMENT[m], ms=fs.s(4), mec="white",
                    mew=fs.s(0.5), label=fs.TREATMENT_LABEL[m])
            sub = last[last["mode"] == m]
            ax.scatter(sub["k"], sub[col], color=fs.TREATMENT[m], s=fs.s(5), alpha=0.4, lw=0)
        ax.axvline(0, color=fs.INK_MUTED, lw=fs.s(0.5), ls=(0, (2, 2)))
        ax.set_xlabel("Trade-off curvature κ (ATP)")
        ax.set_ylabel(lab)
    axes[0, 0].set_title("Specialist fraction")
    for ax in axes.flat[:2]:
        ax.set_xlabel("Trade-off curvature κ (ATP)")
    axes[0, 1].axhline(0, color=fs.INK_MUTED, lw=fs.s(0.5))
    axes[0, 1].set_title("Rim–core trait difference")
    axes[0, 0].legend(loc="upper right")
    if noplast is not None:
        ax = axes[0, 2]
        lp = noplast.sort_values("day").groupby("run").tail(1)
        base = tr[tr["mode"] == "NO_DRUG"].sort_values("day").groupby("run").tail(1)
        xs = []
        for i, k in enumerate([-150, 150]):
            for dx, df_, lab, c in [(-0.17, base, "Plasticity + inheritance", fs.INK), (0.17, lp, "Inheritance only", fs.INK_MUTED)]:
                v = df_[df_["k"] == k]["specialists"]
                if v.empty:
                    continue
                ax.bar(i + dx, v.mean(), width=0.3, color=c, alpha=0.85, label=lab if i == 0 else None)
                ax.scatter(np.full(len(v), i + dx), v, color="white", edgecolor=c, s=fs.s(9), lw=fs.s(0.5), zorder=3)
        ax.set_xticks([0, 1], ["κ = −150", "κ = +150"])
        ax.set_ylabel("Specialist cells at day 180")
        ax.set_title("Plasticity vs inheritance only")
        ax.legend(loc="upper right")
    fs.panel_labels(axes)
    return fs.save(fig, "fig22_branching", out)


def fig_trait_space(data_dir, out, crop_px=215):
    files = sorted(glob.glob(os.path.join(data_dir, "spectrum_sp", "*.csv")))
    frames = []
    for f in files:
        if os.path.getsize(f) == 0:
            continue
        d = read_spatial(f)
        d["k"] = float(re.search(r"_k(-?\d+)", f).group(1))
        frames.append(d)
    if not frames or "g" not in frames[0]:
        return []
    sp = pd.concat(frames, ignore_index=True)
    ks = sorted(sp["k"].unique())
    ticks = sorted(sp["tick"].unique())
    fig, axes = fs.figure(len(ks), len(ticks), width="double", height_mm=183 / len(ticks) * len(ks) + 22)
    n = 2 * crop_px + 1
    for i, k in enumerate(ks):
        for j, t in enumerate(ticks):
            ax = axes[i, j]
            d = sp[(sp["k"] == k) & (sp["tick"] == t)]
            d = d[(d["x"].abs() <= crop_px) & (d["y"].abs() <= crop_px)]
            img = np.ones((n, n, 4))
            vessel = d["isVessel"].to_numpy() == 1
            X, Y = d["x"].to_numpy() + crop_px, d["y"].to_numpy() + crop_px
            img[Y[vessel], X[vessel]] = fs.mpl.colors.to_rgba(fs.TISSUE)
            cells = ~vessel
            img[Y[cells], X[cells]] = TRAIT_CMAP(d["g"].to_numpy()[cells])
            ax.imshow(img, origin="lower", interpolation="nearest")
            ax.set_xticks([]); ax.set_yticks([])
            for sp_ in ax.spines.values():
                sp_.set_visible(False)
            if i == 0:
                ax.set_title(f"Day {day_label(t)}", loc="center", fontweight="medium")
            if j == 0:
                ax.set_ylabel(f"{K_TITLE.get(int(k), '')}\n(κ = {fmt_k(k)})", fontweight="semibold")
            if i == len(ks) - 1 and j == 0:
                fs.scalebar(ax, 1000 / PIXEL_UM, "1 mm")
    sm = fs.mpl.cm.ScalarMappable(cmap=TRAIT_CMAP, norm=fs.mpl.colors.Normalize(0, 1))
    cb = fig.colorbar(sm, ax=axes, orientation="horizontal", fraction=0.04, pad=0.02, aspect=30, shrink=0.55)
    cb.set_ticks([0, 0.5, 1], labels=["0 (Grow)", "0.5", "1 (Go)"])
    cb.set_label("Go-grow trait, g")
    cb.outline.set_visible(False)
    return fs.save(fig, "fig23_trait_space", out)

# =============================================================================
ALL = ["game", "gamestructure", "selection", "regimen", "vascular", "spatial", "delivery", "progression", "rdi",
       "robustness", "dosecost", "halflife", "necrosis", "arms", "toxicity", "traitevo", "branching", "traitspace", "integrated", "phase", "outcome",
       "endpoints", "window", "chi", "exposure", "angio"]



# =============================================================================
# NEW -- summary figures (day-180 endpoints, window sensitivity, chi, exposure)
# =============================================================================
DIV_CMAP = fs._LSC.from_list("benefit", ["#2F6B8F", "#F7F7F7", "#A8513A"])


def _endpoints(ts):
    """One row per run at its last time point (day 180)."""
    last = ts.sort_values("tick").groupby("run").tail(1).copy()
    last["fGly"] = (last["growGly"] + last["goGly"]) / last["total"].replace(0, np.nan)
    last["fGoEnd"] = last["go"] / last["total"].replace(0, np.nan)
    return last


def _paired_p(a, b):
    """Paired Wilcoxon on replicate seeds shared by the two arms."""
    j = a.join(b, lsuffix="_a", rsuffix="_b", how="inner").dropna()
    if len(j) < MIN_N_FOR_STATS:
        return np.nan, len(j)
    return stats.wilcoxon(j.iloc[:, 0], j.iloc[:, 1]).pvalue, len(j)


def fig_endpoints(ts, out):
    ep = _endpoints(ts)
    modes = [m for m in fs.TREATMENT_ORDER if m in set(ep["mode"])]
    metrics = [("total", "Tumor cells", lambda v: v / 1000, "Tumor cells at day 180 (thousands)"),
               ("fGoEnd", "Go fraction", lambda v: v * 100, "Go cells (% of tumor)"),
               ("fGly", "Glycolytic fraction", lambda v: v * 100, "Glycolytic cells (% of tumor)"),
               ("vesselIntegrity", "Vessel integrity", lambda v: v, "Mean vessel integrity (0–1)")]
    fig, axes = fs.figure(1, 4, width="double", height_mm=78)
    pos = np.arange(len(modes))
    short = {"NO_DRUG": "Untreated", "CHEMO_ONLY": "Chemo only",
             "METRONOMIC_DRUG": "Metronomic", "PULSED_DRUG": "Pulsed"}
    pvals = []
    for ax, (col, title, f, ylab) in zip(axes.flat, metrics):
        series = {m: ep[ep["mode"] == m].set_index("replicate")[col].map(f) for m in modes}
        strip_box(ax, [series[m].dropna().to_numpy() for m in modes], pos,
                  [fs.TREATMENT[m] for m in modes], width=0.62)
        ax.set_xticks(pos, [short[m] for m in modes], rotation=45, ha="right", rotation_mode="anchor")
        ax.set_title(title)
        ax.set_ylabel(ylab)
        lo, hi = ax.get_ylim()
        step = 0.09 * (hi - lo)
        top = max(s.max() for s in series.values())
        pairs = [("NO_DRUG", m) for m in modes[1:]]
        if {"METRONOMIC_DRUG", "PULSED_DRUG"} <= set(modes):
            pairs.append(("METRONOMIC_DRUG", "PULSED_DRUG"))
        y = top + 0.04 * (hi - lo)
        # shortest brackets lowest so they nest without crossing
        for a, b in sorted(pairs, key=lambda pr: abs(modes.index(pr[1]) - modes.index(pr[0]))):
            p, n = _paired_p(series[a].to_frame(), series[b].to_frame())
            pvals.append(dict(metric=col, a=a, b=b, p=p, n=n))
            if np.isnan(p):
                continue
            fs.bracket(ax, modes.index(a), modes.index(b), y, fs.sig_stars(p), h=0.015 * (hi - lo))
            y += step
        ax.set_ylim(lo, y + 0.02 * (hi - lo))
    # Holm correction across all comparisons in the figure, reported in the caption file
    P_ = pd.DataFrame(pvals).dropna()
    if len(P_):
        order = np.argsort(P_["p"].to_numpy())
        m_ = len(P_)
        adj = np.empty(m_)
        run_max = 0
        for rank, i in enumerate(order):
            run_max = max(run_max, min(1, (m_ - rank) * P_["p"].iloc[i]))
            adj[i] = run_max
        P_["p_holm"] = adj
        os.makedirs(out, exist_ok=True)
        P_.to_csv(os.path.join(out, "fig_endpoints_tests.csv"), index=False)
    fs.panel_labels(axes)
    return fs.save(fig, "fig24_day180_summary", out)


def fig_window(win, ts, out):
    """Treated minus untreated day-180 burden across the normalization-window parameters."""
    pr = per_run(win)
    prm = win.groupby("run")[["normPeakEffect", "pruneHalfEffect"]].first()
    pr = pr.join(prm, on="run")
    pr["replicate"] = pr["run"].str.extract(r"_r(\d+)\.csv$")[0].astype(int)
    # baseline: the untreated runs of the same experiment (same seeds; window parameters do nothing without drug)
    key = ["normPeakEffect", "pruneHalfEffect", "replicate"]
    base = pr[pr["mode"] == "NO_DRUG"].set_index(key)["final"]
    if base.empty:
        b0 = _endpoints(ts)
        base_r = b0[b0["mode"] == "NO_DRUG"].set_index("replicate")["total"]
        pr["diff"] = pr["final"] - pr["replicate"].map(base_r)
    else:
        pr["diff"] = pr["final"] - pd.Series(list(zip(*[pr[k] for k in key]))).map(base).to_numpy()
    modes = [m for m in ["METRONOMIC_DRUG", "PULSED_DRUG"] if m in set(pr["mode"])]
    eps = sorted(pr["normPeakEffect"].unique())
    ecs = sorted(pr["pruneHalfEffect"].unique())
    tabs = {m: pr[pr["mode"] == m].groupby(["normPeakEffect", "pruneHalfEffect"])["diff"]
            .agg(["mean", "count", lambda v: stats.wilcoxon(v).pvalue if len(v) >= MIN_N_FOR_STATS else np.nan])
            for m in modes}
    vmax = max(np.nanmax(np.abs(t["mean"])) for t in tabs.values()) / 1000
    fig, axes = fs.figure(1, len(modes), width="double", height_mm=82)
    for ax, m in zip(axes.flat, modes):
        t = tabs[m]
        M = np.array([[t.loc[(e, c), "mean"] / 1000 for c in ecs] for e in eps])
        Pv = np.array([[t.loc[(e, c)].iloc[2] for c in ecs] for e in eps])
        im = ax.imshow(M, cmap=DIV_CMAP, vmin=-vmax, vmax=vmax, origin="lower", aspect="auto")
        for i in range(len(eps)):
            for j in range(len(ecs)):
                v = M[i, j]
                txt = f"{v:+.1f}k\n{fs.sig_stars(Pv[i, j])}"
                ax.text(j, i, txt, ha="center", va="center",
                        color="white" if abs(v) > 0.6 * vmax else fs.INK,
                        fontsize=fs.mpl.rcParams["xtick.labelsize"])
        ax.set_xticks(range(len(ecs)), [f"{c:g}" for c in ecs])
        ax.set_yticks(range(len(eps)), [f"{e:g}" for e in eps])
        ax.set_xlabel("Pruning midpoint EC$_{50}$")
        ax.set_ylabel("Peak normalization effect E$_p$")
        arm_title(ax, m)
        # mark the default parameter set
        if 0.45 in eps and 0.72 in ecs:
            ax.add_patch(fs.mpl.patches.Rectangle((ecs.index(0.72) - 0.5, eps.index(0.45) - 0.5), 1, 1,
                                                  fill=False, ec=fs.INK, lw=fs.s(1.4)))
    cb = fig.colorbar(im, ax=axes.ravel().tolist(), shrink=0.85, pad=0.02)
    cb.set_label("Change in day-180 tumor cells vs untreated\n(thousands; blue = treatment smaller)")
    fs.panel_labels(axes)
    return fs.save(fig, "fig25_window_sensitivity", out)


CHI_COLS = ["mode", "rep", "ov", "tick", "n", "go", "r50", "r95", "r99", "rmax"] + \
           [f"{k}{b}" for b in (0, 1) for k in ("cd", "mv", "msq", "dv")]


def load_chi(d):
    """Per-run front speed c, edge diffusivity D, edge division rate r, chi and predicted chi
    (Sadhukhan et al.). Same calculation as chi/analyze_chi.py."""
    rows, tracks = [], []
    files = sorted(glob.glob(os.path.join(d, "chi", "runs", "*.csv"))) or \
        sorted(glob.glob(os.path.join(d, "..", "chi", "runs", "*.csv")))
    for f in files:
        x = pd.read_csv(f, header=None, names=CHI_COLS, keep_default_na=False)
        if len(x) < 150:
            continue
        arm = os.path.basename(f).rsplit("_r", 1)[0]
        x["day"] = x["tick"] / 24
        tracks.append(x.assign(arm=arm))
        w = x[(x["day"] >= 30) & (x["day"] <= 179)]
        o = dict(arm=arm, rep=int(x["rep"].iloc[0]), c=np.polyfit(w["day"], w["r95"], 1)[0] * 20.0)
        for b, tag in ((0, "10"), (1, "20")):
            cd, mv, msq, dv = (w[f"{k}{b}"].sum() for k in ("cd", "mv", "msq", "dv"))
            phi = mv / cd
            Dm = (msq / mv) * 400.0 / 4.0
            r = -np.log(1 - dv / (cd - mv))
            o[f"chi_{tag}"] = o["c"] / (2 * np.sqrt(r * Dm))
            o[f"pred_{tag}"] = np.sqrt(phi * (1 - phi))
        rows.append(o)
    if not rows:
        return None, None
    return pd.DataFrame(rows), pd.concat(tracks, ignore_index=True)


def fig_chi(data_dir, out):
    R, T = load_chi(data_dir)
    if R is None:
        print("  no chi runs found")
        return []
    modes = [m for m in fs.TREATMENT_ORDER if m in set(R["arm"])]
    fig, axes = fs.figure(1, 2, width="double", height_mm=80, gridspec_kw=dict(width_ratios=[1.25, 1]))
    ax = axes[0, 0]
    short = {"NO_DRUG": "Untreated", "CHEMO_ONLY": "Chemo only",
             "METRONOMIC_DRUG": "Metronomic", "PULSED_DRUG": "Pulsed"}
    pos = np.arange(len(modes))
    strip_box(ax, [R[R["arm"] == m]["chi_10"].to_numpy() for m in modes], pos,
              [fs.TREATMENT[m] for m in modes], width=0.55)
    for i, m in enumerate(modes):
        pr = R[R["arm"] == m]["pred_10"].median()
        ax.plot([i - 0.36, i + 0.36], [pr, pr], color=fs.INK, lw=fs.s(1.0), ls=(0, (2, 1.5)), zorder=5)
    ax.axhline(1.0, color=fs.INK_MUTED, lw=fs.s(0.6), zorder=1)
    ax.text(len(modes) - 0.5, 1.0, "Fisher–KPP speed (χ = 1)",
            ha="right", va="bottom", color=fs.INK_MUTED, fontsize=fs.mpl.rcParams["xtick.labelsize"] - fs.s(0.5))
    ax.set_xticks(pos, [short[m] for m in modes])
    ax.set_ylabel("Front-speed ratio, χ = c / 2√(rD)")
    ax.set_ylim(0, max(1.25, R["chi_10"].max() * 1.12))
    ax.set_title("Measured vs predicted front speed")
    ax.legend(handles=[Line2D([], [], color=fs.INK, ls=(0, (2, 1.5)),
                              label="Go-or-grow prediction, √(φ(1−φ))")],
              loc="lower left")
    ax = axes[0, 1]
    T["r95um"] = T["r95"] * 20 / 1000
    sm = summarize(T, "r95um", by=("arm", "day"))
    ends = []
    for m in modes:
        s_ = sm[sm["arm"] == m]
        ax.fill_between(s_["day"], s_["lo"], s_["hi"], color=fs.TREATMENT[m], alpha=0.18, lw=0)
        ax.plot(s_["day"], s_["mean"], color=fs.TREATMENT[m])
        ends.append((s_["day"].iloc[-1], s_["mean"].iloc[-1], short[m]))
    ax.set_xlabel("Time (days)")
    ax.set_ylabel("Tumor edge radius, 95th percentile (mm)")
    ax.set_title("Invasion front position")
    ax.set_xlim(0, 180)
    ends_label(ax, ends)
    fs.panel_labels(axes)
    return fs.save(fig, "fig26_chi_front_speed", out)


def fig_exposure(data_dir, ts, out):
    """Pool every experiment that changes how much anti-angiogenic drug is actually delivered."""
    sets = [("Main arms", ts[ts["mode"].isin(["METRONOMIC_DRUG", "PULSED_DRUG"])], "o"),
            ("Adherence", load_exp(data_dir, "adh"), "s"),
            ("Half-life", load_exp(data_dir, "hl"), "^"),
            ("Dose", load_exp(data_dir, "dose"), "D"),
            ("Toxicity holds", load_exp(data_dir, "tox"), "v")]
    base = _endpoints(ts)
    base = base[base["mode"] == "NO_DRUG"]["total"]
    rows = []
    for name, d, mk in sets:
        if d is None or d.empty:
            continue
        g = d.groupby("run").agg(mode=("mode", "first"), exposure=("drugLevel", "mean"),
                                 final=("total", "last"))
        g["set"], g["marker"] = name, mk
        rows.append(g)
    u = ts[ts["mode"] == "NO_DRUG"].groupby("run").agg(mode=("mode", "first"), exposure=("drugLevel", "mean"),
                                                       final=("total", "last"))
    u["set"], u["marker"] = "Main arms", "o"
    rows.append(u)
    A = pd.concat(rows)
    fig, axes = fs.figure(1, 1, width="single", height_mm=80)
    ax = axes[0, 0]
    for (name, mode), g in A.groupby(["set", "mode"]):
        ax.scatter(g["exposure"], g["final"] / 1000, s=fs.s(9), marker=g["marker"].iloc[0],
                   color=fs.TREATMENT.get(mode, fs.INK), alpha=0.55, lw=0)
    # binned median trend with 95% interval of the median
    Tr = A[A["mode"] != "NO_DRUG"]
    q = pd.qcut(Tr["exposure"], 10, duplicates="drop")
    b = Tr.groupby(q, observed=True).agg(x=("exposure", "median"), y=("final", "median"))
    ax.plot(b["x"], b["y"] / 1000, color=fs.INK, lw=fs.s(1.4), marker="o", ms=fs.s(3), zorder=6)
    ax.axhline(base.median() / 1000, color=fs.TREATMENT["NO_DRUG"],
               lw=fs.s(0.8), ls=(0, (3, 2)))
    ax.text(ax.get_xlim()[1], base.median() / 1000, "Untreated median ", ha="right", va="bottom",
            color=fs.INK_MUTED, fontsize=fs.mpl.rcParams["xtick.labelsize"] - fs.s(0.5))
    rho, p = stats.spearmanr(Tr["exposure"], Tr["final"])
    ax.set_xlabel("Mean anti-angiogenic drug level over 180 days")
    ax.set_ylabel("Tumor cells at day 180 (thousands)")
    ax.set_title(f"Delivered exposure and tumor burden (n = {len(A)})")
    ax.set_xlim(left=-12)
    h = [Line2D([], [], marker=mk, ls="none", color=fs.INK_MUTED, ms=fs.s(4), label=nm)
         for nm, _, mk in sets if nm in set(A["set"])]
    leg1 = ax.legend(handles=h, loc="upper left", bbox_to_anchor=(1.01, 1), title="Experiment",
                     alignment="left", title_fontsize=fs.mpl.rcParams["legend.fontsize"])
    ax.add_artist(leg1)
    h2 = [Line2D([], [], marker="o", ls="none", color=fs.TREATMENT[m], ms=fs.s(4), label=fs.TREATMENT_LABEL[m])
          for m in ["NO_DRUG", "METRONOMIC_DRUG", "PULSED_DRUG"]]
    h2 += [Line2D([], [], color=fs.INK, marker="o", ms=fs.s(3), label="Decile median")]
    ax.legend(handles=h2, loc="upper left", bbox_to_anchor=(1.01, 0.52), title="Arm",
              alignment="left", title_fontsize=fs.mpl.rcParams["legend.fontsize"])
    ax.text(0.98, 0.02, f"Treated runs: Spearman ρ = {rho:.2f}", transform=ax.transAxes, ha="right", va="bottom",
            fontsize=fs.mpl.rcParams["xtick.labelsize"])
    return fs.save(fig, "fig27_exposure_synthesis", out)



# =============================================================================
# EXTENSION -- does the conclusion hold when vessels can grow? (VEGF-driven sprouting)
# =============================================================================
def load_angio(d):
    files = sorted(glob.glob(os.path.join(d, "angio", "ts_*_s*_r*.csv")))
    rows = []
    for f in files:
        m_ = re.match(r".*ts_(.+)_s([\d.]+)_r(\d+)\.csv", f)
        if not m_ or os.path.getsize(f) == 0:
            continue
        x = pd.read_csv(f, header=None, names=TS_COLS, keep_default_na=False)
        if len(x) < 150:
            continue
        L = x.iloc[-1]
        rows.append(dict(mode=m_.group(1), sprout=float(m_.group(2)), replicate=int(m_.group(3)),
                         total=L["total"], fGly=(L["growGly"] + L["goGly"]) / L["total"]))
    return pd.DataFrame(rows) if rows else None


def fig_angio(data_dir, ts, out):
    A = load_angio(data_dir)
    if A is None:
        print("  no angiogenesis runs found")
        return []
    reps = sorted(set(A["replicate"]))
    ep = _endpoints(ts)
    ep = ep[ep["mode"].isin(["NO_DRUG", "METRONOMIC_DRUG", "PULSED_DRUG"]) & ep["replicate"].isin(reps)]
    base = pd.DataFrame(dict(mode=ep["mode"], sprout=0.0, replicate=ep["replicate"],
                             total=ep["total"], fGly=ep["fGly"]))
    A = pd.concat([base, A], ignore_index=True)
    levels = sorted(A["sprout"].unique())
    lab = {0.0: "Fixed vessels\n(main model)"}
    lab.update({s: f"Sprouting\n{s:.0%} per day" for s in levels if s > 0})
    modes = ["NO_DRUG", "METRONOMIC_DRUG", "PULSED_DRUG"]
    fig, axes = fs.figure(1, 2, width="double", height_mm=82)
    for ax, (col, f, ylab, title) in zip(axes.flat, [
            ("total", lambda v: v / 1000, "Tumor cells at day 180 (thousands)", "Tumor burden"),
            ("fGly", lambda v: v * 100, "Glycolytic cells (% of tumor)", "Glycolytic fraction")]):
        w = 0.26
        tops = []
        for i, s in enumerate(levels):
            series = {m: A[(A["sprout"] == s) & (A["mode"] == m)].set_index("replicate")[col].map(f) for m in modes}
            pos = i + (np.arange(3) - 1) * w
            strip_box(ax, [series[m].to_numpy() for m in modes], pos, [fs.TREATMENT[m] for m in modes],
                      width=w * 0.85, jitter=0.1)
            tops.append((i, pos, series))
        lo, hi = ax.get_ylim()
        for i, pos, series in tops:
            top = max(v.max() for v in series.values())
            y = top + 0.04 * (hi - lo)
            for k, m in enumerate(modes[1:], start=1):
                p, n = _paired_p(series["NO_DRUG"].to_frame(), series[m].to_frame())
                if not np.isnan(p):
                    fs.bracket(ax, pos[0], pos[k], y, fs.sig_stars(p), h=0.012 * (hi - lo))
                    y += 0.08 * (hi - lo)
            hi = max(hi, y)
        ax.set_ylim(lo, hi + 0.02 * (hi - lo))
        ax.set_xticks(range(len(levels)), [lab[s] for s in levels])
        ax.set_ylabel(ylab)
        ax.set_title(title)
    fig.legend(handles=[Patch(fc=fs.TREATMENT[m], alpha=0.6, ec=fs.INK, lw=fs.s(0.4), label=fs.TREATMENT_LABEL[m])
                        for m in modes], loc="outside lower center", ncol=3)
    fs.panel_labels(axes)
    return fs.save(fig, "fig28_angiogenesis_robustness", out)


# Oct 2026: old Figs 4 (switching rule) and 5 (cost equilibrium) were cut; later figures move up two.
RENUMBER = {1: 1, 2: 2, 3: 3, **{k: k - 2 for k in range(6, 40)}}
_orig_save = fs.save


_MINUS = re.compile(r"(?<![\w\u2212])-(?=\d)")


def _tidy(fig):
    """House rules applied to every figure at save time:
    * time axes in days run 0-180 with a tick every 30 days (one per month of treatment);
    * a hyphen in front of a number becomes a true minus sign (matches the tick labels)."""
    from matplotlib.text import Text
    for ax in fig.axes:
        if ax.get_xlabel() == "Day":
            ax.set_xlabel("Time (days)")
    has_time = any(a.get_xlabel() == "Time (days)" for a in fig.axes)
    for ax in fig.axes:
        lo, hi = ax.get_xlim()
        unlabeled_time = has_time and ax.get_xlabel() == "" and lo <= 5 and 170 <= hi <= 200
        if (ax.get_xlabel() == "Time (days)" or unlabeled_time) and ax.get_xscale() == "linear":
            if lo <= 5 and 150 <= hi <= 200:
                ax.set_xlim(lo, max(hi, 180))
                ax.set_xticks(np.arange(0, 181, 30))
    for t in fig.findobj(Text):
        txt = t.get_text()
        if "-" in txt and not txt.startswith("$"):
            new = _MINUS.sub("\u2212", txt)
            if new != txt:
                t.set_text(new)


def _save_renumbered(fig, name, out="output", **kw):
    _tidy(fig)
    m_ = re.match(r"fig(\d\d)_(.*)", name)
    if m_:
        name = f"fig{RENUMBER[int(m_.group(1))]:02d}_{m_.group(2)}"
    return _orig_save(fig, name, out, **kw)


fs.save = _save_renumbered


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default="data")
    ap.add_argument("--out", default="output")
    ap.add_argument("--context", default="poster", choices=["paper", "talk", "poster"])
    ap.add_argument("--font", default="helvetica", help="helvetica (default), source, arial, plex, inter")
    ap.add_argument("--only", nargs="*", default=None, help=" ".join(ALL))
    ap.add_argument("--font-boost", type=float, default=1.0, help="scale all text, e.g. 1.3 for a poster board")
    ap.add_argument("--spatial-last", action="store_true", help="spatial figure: final day + rim zoom only")
    a = ap.parse_args()
    fs.FONT_BOOST = a.font_boost
    fs.set_style(a.context, a.font)
    want = set(a.only or ALL)
    made, skipped = [], []

    def run(name, fn, *args):
        if name not in want:
            return
        if any(x is None or (hasattr(x, "empty") and x.empty) for x in args if not isinstance(x, str)):
            skipped.append(name)
            return
        made.extend(fn(*args) or [])
        plt.close("all")

    ts = load_regimen(a.data)
    adh = load_exp(a.data, "adh")
    dose = load_exp(a.data, "dose")
    dc = load_exp(a.data, "dosec")
    hl = load_exp(a.data, "hl")
    run("game", fig_game, a.out)
    run("gamestructure", fig_game_structure, a.out)
    run("selection", fig_selection, ts, a.out)
    run("regimen", fig_regimen, ts, a.out)
    run("vascular", fig_vascular, ts, a.out)
    run("spatial", lambda d, o: fig_spatial(d, o, last_only=a.spatial_last), a.data, a.out)
    run("delivery", fig_delivery, ts, a.out)
    run("progression", fig_progression, adh, a.out)
    run("rdi", fig_rdi, adh, a.out)
    run("robustness", fig_robustness, dose, a.out)
    run("dosecost", fig_dosecost, dc, a.out)
    run("halflife", fig_halflife, hl, a.out)
    run("necrosis", fig_necrosis, load_exp(a.data, "necrosis"), a.out)
    run("arms", lambda d, o: fig_arms(d, o, ts), load_exp(a.data, "arms"), a.out)
    run("toxicity", lambda d, o: fig_toxicity(d, o, ts), load_exp(a.data, "tox"), a.out)
    tr = load_traits(a.data)
    run("traitevo", fig_trait_evolution, tr, a.out)
    if tr is not None and "branching" in want:
        made.extend(fig_branching(tr, load_traits(a.data, "spectrum_noplast"), a.out) or []); plt.close("all")
    run("traitspace", fig_trait_space, a.data, a.out)
    run("integrated", fig_integrated, ts, a.out)
    run("phase", fig_phase, ts, a.out)
    run("outcome", fig_outcome, a.data, a.out)
    run("endpoints", fig_endpoints, ts, a.out)
    run("window", lambda d, o: fig_window(d, ts, o), load_exp(a.data, "window"), a.out)
    run("chi", fig_chi, a.data, a.out)
    run("exposure", lambda d, o: fig_exposure(d, ts, o), a.data, a.out)
    run("angio", lambda d, o: fig_angio(d, ts, o), a.data, a.out)
    print("\n".join(p for p in made if p.endswith(".png")))
    if fs.OVERLAP_REPORT:
        print(f"\nOVERLAP CHECK: {len(fs.OVERLAP_REPORT)} problem(s)")
        for name, p in fs.OVERLAP_REPORT:
            print(f"  {name}: {p}")
    else:
        print("\nOVERLAP CHECK: no text overlaps found")
    if skipped:
        print("no data yet for:", " ".join(skipped))


if __name__ == "__main__":
    main()
