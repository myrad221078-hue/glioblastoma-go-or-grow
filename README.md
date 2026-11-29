# Go or Grow: an agent-based model of glioblastoma under anti-angiogenic therapy

Glioblastoma cells seem to face a trade-off: they can **migrate** (Go) or **divide** (Grow), but not both well at once. This project is an agent-based model, built in the [Hybrid Automata Library (HAL)](https://github.com/MathOnco/HAL) for Java, that asks how that choice is shaped by oxygen, blood vessels, and treatment. In particular it looks at anti-angiogenic drugs combined with irinotecan chemotherapy, given on a metronomic or pulsed schedule.

Made by Myra Dang for a science fair.

## What the model does

- A 550 × 550 lattice (20 µm per site, about 11 × 11 mm of tissue) with a glomeruloid capillary bed. Oxygen, VEGF and drug diffuse as PDE fields.
- Each tumor cell is Go or Grow, and glycolytic or oxidative. Every 24 h it picks a phenotype through an evolutionary-game payoff based on local oxygen and crowding (`Get_Payoff.java`).
- Vessels have an *integrity* value. Anti-angiogenic drug first **normalizes** leaky vessels (better oxygen delivery), then **prunes** them at higher exposure.
- Treatment arms: untreated, chemo only (irinotecan), metronomic combination, pulsed combination. Runs last 180 days.
- Optional extras: a continuous go–grow trait *g* ∈ [0, 1] with plasticity and mutation, necrotic core, mild immune pressure, toxicity holds, and adherence.

All parameters, their sources and the ranges tested are in [`docs/table1_parameters.md`](docs/table1_parameters.md).

## Main findings (50 seeds per arm, day 180)

| | Untreated | Chemo only | Metronomic | Pulsed |
|---|---|---|---|---|
| Tumor burden (cells) | 37.3k | 35.8k | 44.0k | 42.8k |
| Go fraction | 0.567 | 0.569 | 0.550 | 0.553 |
| Mean O₂ | 0.248 | 0.250 | 0.316 | 0.319 |
| Progressed by day 180 | 0% | 0% | 62% | 48% |

- At standard exposure the anti-angiogenic drug **normalizes** vessels, raises tumor oxygen and makes tumors *larger*. This outweighs irinotecan's small benefit.
- Effect of exposure is **non-monotonic**: low or moderate exposure feeds the tumor, while high exposure (full adherence, long half-life) prunes vessels and shrinks it, but raises the Go (invasive) fraction.
- With matched dose, metronomic and pulsed schedules do not differ.
- In every arm, the Go fraction is set by tumor oxygenation (all arms fall on one O₂-vs-Go curve, Fig. 7).
- With a continuous trait and a wasteful (convex) trade-off, the population **branches** into Go and Grow specialists. This needs phenotypic plasticity within 180 days.
- A published front-speed test (χ) measures about 1 here, not the ≤ 0.5 that go-or-grow theory predicts, so that test would not detect the dichotomy in this model (Fig. S15).

Figures are in [`figures/`](figures) (main), [`figures/supplementary/`](figures/supplementary) and [`figures/poster/`](figures/poster).

## Repository layout

```
MyCode/Tumor_Model.java     the model (cells, vessels, PDEs, treatment, headless run modes)
MyCode/Get_Payoff.java      evolutionary-game payoff matrix
MyCode/FigureSweeps.java    older parameter-sweep driver
HAL/                        Hybrid Automata Library source + libraries (MIT, see HAL/LICENSE-HAL)
run_simulations.py          runs every experiment and writes CSVs to data/
make_figures.py, figstyle.py, make_fig_migcost.py, schematic.py, payoff.py
                            figure scripts (read data/, write figures)
make_table1.py              builds the parameter table PDF
rebuild_figures.sh          rebuilds all figures and the numbered set
chi/                        χ front-speed test (instrumented model copy, run + analysis scripts, per-run results)
docs/                       parameter table, endpoint statistics
fonts/                      open-licence fonts used in figures
```

## Running it

Requires Java 11+ (JDK) and Python 3 with `numpy pandas scipy matplotlib reportlab`.

**Compile** (from the repository folder):

```bash
javac -d out -cp "HAL/lib/*" $(find HAL MyCode -name "*.java")
```

On Windows, use `HAL\lib\*` and a `;` separator, or just open the folder in IntelliJ and use *Build → Build Project*.

**Watch a run** (opens a window with the three arms side by side and writes `Tumor_Model.gif` and `outputs.csv`):

```bash
java -cp "out:HAL/lib/*" MyCode.Tumor_Model
```

**Run the experiments** (headless; about 3 min per 180-day run per core; resumable):

```bash
python3 run_simulations.py --classpath "out:HAL/lib/*" --reps 10 --workers 7
python3 run_simulations.py --classpath "out:HAL/lib/*" --only regimen spatial
```

(Note: the "before the first run" step in the script's header about replacing the Java files is already done in this repository.)

**Make the figures** from `data/`:

```bash
bash rebuild_figures.sh
```

**χ front-speed test:**

```bash
javac -d chi/cls -cp "HAL/lib/*" $(find HAL -name "*.java") chi/Tumor_Model_chi.java
cd chi && bash run_chi.sh 20 && python3 analyze_chi.py
```

Raw simulation output (about 3,200 runs) is not included because of its size. It can be regenerated with the commands above.

## Credits

Built on the Hybrid Automata Library: Bravo et al. (2020), *Hybrid Automata Library: a flexible platform for hybrid modeling with real-time visualization*, PLOS Computational Biology. HAL is MIT-licensed; its licence and citation file are in `HAL/`. References for model parameters are listed in the parameter table.
