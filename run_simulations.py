"""
run_simulations.py -- generate every CSV that make_figures.py reads, using the headless
modes already in Tumor_Model.java. Works on Mac, Windows and Linux.

BEFORE THE FIRST RUN
  1. Replace MyCode/Tumor_Model.java and MyCode/Get_Payoff.java with the fixed versions in
     java/ (see java/CHANGES.md). The runs below rely on the new command-line overrides.
  2. Build the project in IntelliJ (Build > Build Project).
  3. Find the folder that holds the compiled classes (usually out/production/<Project>)
     and the HAL jars (HAL/lib). Pass both as --classpath:
       Mac/Linux:  --classpath "out/production/HALProject:HAL/lib/*"
       Windows:    --classpath "out\\production\\HALProject;HAL\\lib\\*"

RUN
  python run_simulations.py --classpath "..." --reps 10 --workers 7
  python run_simulations.py --classpath "..." --only regimen spatial    # just some experiments

Every 180-day run takes ~3 minutes on one core. Runs are independent, so --workers N
runs N at once (use cores - 1). Already-finished CSVs are skipped, so you can stop and
restart any time. Use --only to run one experiment at a time; the script prints the total
number of runs before it starts. Experiments: regimen, spatial, adherence, dose, dosecost,
halflife, outcome, necrosis, arms, toxicity, window, spectrum (continuous go-grow trait).
"""
import argparse
import itertools
import os
import subprocess
from concurrent.futures import ThreadPoolExecutor

MODES = ["NO_DRUG", "METRONOMIC_DRUG", "PULSED_DRUG"]
ADHERENCE = [0.5, 0.6, 0.7, 0.8, 0.9, 1.0]
DOSES_X_ADH = [0.5, 1.5, 3.0, 4.0]
ADH_X_DOSE = [0.5, 0.6, 0.7, 0.8, 0.9, 1.0]
DOSES_X_COST = [0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0]
COSTS = [5, 10, 15, 20, 25, 30]
HALF_LIVES = [48, 96, 168, 240, 336, 480]          # real half-lives (h) after fix 6; bevacizumab ~480 h
NECROSIS = [0.05, 0.08, 0.15, 0.25, 0.35]
TOX_HOLD_HOURS = [0, 168, 336, 504]
CURVATURES = [-150, -100, -50, 0, 50, 100, 150]   # phenotypic spectrum: go-grow trade-off shape (ATP)
TRAITS = ["--traits", "ticks=4320", "outputIntervalHours=24"]
NORM_PEAK = [0.25, 0.45, 0.65]          # normalisation-window assumptions (fix 1) -- sensitivity sweep
PRUNE_HALF = [0.55, 0.72, 0.85]
SWEEP_C = [5, 10, 15, 20, 25]
SWEEP_SOURCE = [0.6, 0.8, 1.0, 1.2, 1.4]
TS = ["--timeseries", "ticks=4320", "outputIntervalHours=24"]


def jobs(a):
    want = set(a.only)
    # interleave replicates so every figure gets data early
    for r in range(a.reps):
        if "regimen" in want:
            for m in MODES:
                yield f"ts_{m}_{r}.csv", TS + [f"mode={m}", f"replicate={r}"]
        if "adherence" in want:
            for m, p in itertools.product(["PULSED_DRUG", "METRONOMIC_DRUG"], ADHERENCE):
                yield f"adh/{m}_a{p}_r{r}.csv", TS + [f"mode={m}", f"adherenceProbability={p}", f"replicate={r}"]
        if "dose" in want:
            for d, p in itertools.product(DOSES_X_ADH, ADH_X_DOSE):
                yield f"dose/d{d}_a{p}_r{r}.csv", TS + ["mode=PULSED_DRUG", f"drugDosePerTick={d}",
                                                          f"adherenceProbability={p}", f"replicate={r}"]
        if "dosecost" in want and r < a.reps_heatmap:
            for d, c in itertools.product(DOSES_X_COST, COSTS):
                yield f"dosec/d{d}_c{c}_r{r}.csv", TS + ["mode=PULSED_DRUG", f"drugDosePerTick={d}",
                                                           f"cBaseline={c}", f"replicate={r}"]
        if "halflife" in want:
            for h in HALF_LIVES:
                yield f"hl/hl{h}_r{r}.csv", TS + ["mode=PULSED_DRUG", f"drugHalfLife={h}", f"replicate={r}"]
        if "necrosis" in want:
            for m, t in itertools.product(MODES, NECROSIS):
                yield f"necrosis/{m}_n{t}_r{r}.csv", TS + [f"mode={m}", f"necrosisThreshold={t}", f"replicate={r}"]
        if "arms" in want:
            for m in ["METRONOMIC_DRUG", "PULSED_DRUG"]:
                yield f"arms/{m}_both_r{r}.csv", TS + [f"mode={m}", f"replicate={r}"]
                yield f"arms/{m}_aa_r{r}.csv", TS + [f"mode={m}", "chemoDosePerEvent=0", f"replicate={r}"]
                yield f"arms/{m}_chemo_r{r}.csv", TS + [f"mode={m}", "drugDosePerTick=0", f"replicate={r}"]
        if "spectrum" in want and r < a.reps_heatmap + 1:
            for m, k in itertools.product(MODES, CURVATURES):
                yield f"spectrum/{m}_k{k}_r{r}.csv", TRAITS + [f"mode={m}", f"tradeoffCurvature={k}", f"replicate={r}"]
            for k in (-150, 150):   # heritable evolution only (no within-cell plasticity)
                yield (f"spectrum_noplast/NO_DRUG_k{k}_r{r}.csv",
                       TRAITS + ["mode=NO_DRUG", f"tradeoffCurvature={k}", "plasticityRate=0", "plasticityNoise=0",
                                 f"replicate={r}"])
        if "window" in want and r < a.reps_heatmap + 1:
            for m, npk, ph in itertools.product(MODES, NORM_PEAK, PRUNE_HALF):
                yield (f"window/{m}_np{npk}_ph{ph}_r{r}.csv",
                       TS + [f"mode={m}", f"normPeakEffect={npk}", f"pruneHalfEffect={ph}", f"replicate={r}"])
        if "toxicity" in want and r < a.reps_heatmap + 1:
            for m, h in itertools.product(["METRONOMIC_DRUG", "PULSED_DRUG"], TOX_HOLD_HOURS):
                extra = ["toxicityEventProbPerDay=0"] if h == 0 else [f"toxicityHolidayDurationHours={h}"]
                yield f"tox/{m}_h{h}_r{r}.csv", TS + [f"mode={m}", "adherenceProbability=1.0", *extra, f"replicate={r}"]
    if "spatial" in want:
        for m in MODES:
            yield f"sp_{m}.csv", ["--spatial", f"mode={m}", "replicate=0", "snapshotTicks=24,1440,2880,4296"]
    if "spectrum" in want:
        for k in (-150, 150):
            yield (f"spectrum_sp/sp_NO_DRUG_k{k}.csv",
                   ["--spatial", "mode=NO_DRUG", "phenotypeContinuous=1", f"tradeoffCurvature={k}", "replicate=0",
                    "snapshotTicks=24,1440,2880,4296"])
    if "outcome" in want:
        for c, s in itertools.product(SWEEP_C, SWEEP_SOURCE):
            yield f"sw_{c}_{s}.csv", [str(c), str(s), "500"]


def run(job, a):
    name, args = job
    path = os.path.join(a.data, name)
    if os.path.exists(path) and os.path.getsize(path) > 0 and not a.force:
        return f"skip {name}"
    os.makedirs(os.path.dirname(path), exist_ok=True)
    cmd = ["java", "-Djava.awt.headless=true", "-cp", a.classpath, "MyCode.Tumor_Model", *args]
    tmp = path + ".tmp"
    with open(tmp, "w") as out:
        res = subprocess.run(cmd, stdout=out, stderr=subprocess.PIPE, text=True)
    if res.returncode != 0 or os.path.getsize(tmp) == 0:
        return f"FAILED {name}: {res.stderr.strip().splitlines()[-1] if res.stderr.strip() else 'no output'}"
    os.replace(tmp, path)
    return f"done {name}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--classpath", required=True)
    ap.add_argument("--data", default="data")
    ap.add_argument("--reps", type=int, default=10, help="replicates per condition (>=5 for stats)")
    ap.add_argument("--reps-heatmap", type=int, default=2, help="replicates per dose x cost cell")
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) - 1))
    ap.add_argument("--only", nargs="*", default=["regimen", "spatial", "adherence", "dose", "dosecost",
                                                    "halflife", "outcome", "necrosis", "arms", "toxicity", "window",
                                                    "spectrum"])
    ap.add_argument("--force", action="store_true", help="re-run even if the CSV exists")
    a = ap.parse_args()
    os.makedirs(a.data, exist_ok=True)
    todo = list(jobs(a))
    print(f"{len(todo)} runs, {a.workers} at a time")
    with ThreadPoolExecutor(a.workers) as ex:
        for i, msg in enumerate(ex.map(lambda j: run(j, a), todo), 1):
            print(f"[{i}/{len(todo)}] {msg}", flush=True)


if __name__ == "__main__":
    main()
