"""Fig 27 -- does raising the cost of migration (a migration-blocking therapy) change invasion?
Cost 15 = main model (data/ts_*_r0-9.csv); cost 30 = data/migcost/ts_*_c30_r*.csv. Same seeds, paired."""
import argparse, numpy as np, pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from scipy import stats
import figstyle as fs
import make_figures as m

ap = argparse.ArgumentParser()
ap.add_argument("--out", default="figures_v12")
ap.add_argument("--context", default="poster")
ap.add_argument("--font-boost", type=float, default=1.0)
a = ap.parse_args()
fs.FONT_BOOST = a.font_boost
fs.set_style(a.context, "helvetica")
E = pd.read_csv("data/migcost/endpoints.csv")
modes = ["NO_DRUG", "METRONOMIC_DRUG", "PULSED_DRUG"]
fig, axes = fs.figure(1, 2, width="double", height_mm=82)
for ax, (col, f, ylab, title) in zip(axes.flat, [
        ("fGo", lambda v: v * 100, "Go cells (% of tumor)", "Go fraction"),
        ("total", lambda v: v / 1000, "Tumor cells at day 180 (thousands)", "Tumor burden")]):
    w = 0.34
    tops = []
    for i, md in enumerate(modes):
        s = {c: E[(E["mode"] == md) & (E["cost"] == c)].set_index("rep")[col].map(f) for c in (15, 30)}
        pos = [i - w / 2 - 0.02, i + w / 2 + 0.02]
        bp = m.strip_box(ax, [s[15].to_numpy(), s[30].to_numpy()], pos, [fs.TREATMENT[md]] * 2, width=w * 0.9, jitter=0.1)
        bp["boxes"][1].set_hatch("////"); bp["boxes"][1].set_alpha(0.85)
        bp["boxes"][0].set_alpha(0.35)
        tops.append((pos, s))
    lo, hi = ax.get_ylim()
    for pos, s in tops:
        k = s[15].index.intersection(s[30].index)
        p = stats.wilcoxon(s[30].loc[k], s[15].loc[k]).pvalue
        y = max(s[15].max(), s[30].max()) + 0.05 * (hi - lo)
        fs.bracket(ax, pos[0], pos[1], y, fs.sig_stars(p), h=0.015 * (hi - lo))
        hi = max(hi, y + 0.1 * (hi - lo))
    ax.set_ylim(lo, hi)
    ax.set_xticks(range(3), [fs.TREATMENT_LABEL[md] for md in modes])
    ax.set_ylabel(ylab)
    ax.set_title(title)
fig.legend(handles=[Patch(fc="#BBBBBB", alpha=0.5, ec=fs.INK, lw=fs.s(0.4), label="Default motility cost (15 ATP)"),
                    Patch(fc="#BBBBBB", ec=fs.INK, lw=fs.s(0.4), hatch="////", label="Doubled motility cost (30 ATP)")],
           loc="outside lower center", ncol=2)
fs.panel_labels(axes)
print(m._orig_save(fig, "fig27_migration_cost", a.out))  # bypass the renumbering wrapper
print("overlaps:", fs.OVERLAP_REPORT)
