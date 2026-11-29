"""chi = c / (2 sqrt(r D)) (Sadhukhan, Santra & Dey 2026), measured at the tumour's leading edge.
c: front speed = slope of the 95th-percentile cell radius vs time (days 30-179).
D: diffusivity of a cell while moving = <step^2> / (4 x 1 day)   (2-D, one decision per day).
r: division rate of edge cells that did not move that day, r = -ln(1 - divisions / stationary cell-days).
phi_m: fraction of edge cell-days spent moving -> their prediction chi = sqrt(phi_m (1 - phi_m))."""
import glob, os, sys, numpy as np, pandas as pd
D_ = sys.argv[1] if len(sys.argv) > 1 else "runs"
A = 20.0  # um per lattice site
cols = ["mode", "rep", "ov", "tick", "n", "go", "r50", "r95", "r99", "rmax"] + \
       [f"{k}{b}" for b in (0, 1) for k in ("cd", "mv", "msq", "dv")]
rows = []
for f in sorted(glob.glob(os.path.join(D_, "*.csv"))):
    d = pd.read_csv(f, header=None, names=cols, keep_default_na=False)
    if len(d) < 150:
        continue
    arm = os.path.basename(f).rsplit("_r", 1)[0]
    d["day"] = d["tick"] / 24
    w = d[(d["day"] >= 30) & (d["day"] <= 179)]
    out = dict(arm=arm, rep=int(d["rep"].iloc[0]))
    for q in ("r95", "r99"):
        out[f"c_{q}"] = np.polyfit(w["day"], w[q], 1)[0] * A          # um/day
    for b, tag in ((0, "10"), (1, "20")):
        cd, mv, msq, dv = (w[f"{k}{b}"].sum() for k in ("cd", "mv", "msq", "dv"))
        phi = mv / cd
        Dm = (msq / mv) * A * A / 4.0                                    # um^2/day while moving
        r = -np.log(1 - dv / (cd - mv))                                  # /day, stationary cells
        out.update({f"phi_{tag}": phi, f"D_{tag}": Dm, f"r_{tag}": r,
                    f"cF_{tag}": 2 * np.sqrt(r * Dm),
                    f"chi_{tag}": out["c_r95"] / (2 * np.sqrt(r * Dm)),
                    f"chipred_{tag}": np.sqrt(phi * (1 - phi))})
    rows.append(out)
R = pd.DataFrame(rows)
R.to_csv("chi_per_run.csv", index=False)
order = ["NO_DRUG", "CHEMO_ONLY", "METRONOMIC_DRUG", "PULSED_DRUG"]
def m(x): q = np.percentile(x, [25, 50, 75]); return f"{q[1]:.3g} [{q[0]:.3g}-{q[2]:.3g}]"
for tag in ("10", "20"):
    print(f"\n=== edge band = outer {tag}% of radius")
    for a in order:
        g = R[R["arm"] == a]
        if g.empty: continue
        print(f"{a:16s} n={len(g):2d}  c={m(g['c_r95'])} um/d  D={m(g[f'D_{tag}'])} um2/d  r={m(g[f'r_{tag}'])} /d  "
              f"phi_m={m(g[f'phi_{tag}'])}  cF={m(g[f'cF_{tag}'])}  chi={m(g[f'chi_{tag}'])}  pred={m(g[f'chipred_{tag}'])}")
print("\nc from r99 vs r95 (median ratio):", (R["c_r99"] / R["c_r95"]).median().round(3))
from scipy import stats
u = R[R.arm == "NO_DRUG"].set_index("rep")
for a in order[1:]:
    g = R[R.arm == a].set_index("rep").reindex(u.index).dropna()
    if len(g): print(a, "vs untreated chi_10: Wilcoxon p =", stats.wilcoxon(g["chi_10"], u.loc[g.index, "chi_10"]).pvalue)
