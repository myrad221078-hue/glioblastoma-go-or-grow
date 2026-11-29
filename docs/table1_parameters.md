**Table 1. Model parameters.** Default values used in all main runs. "Assumed" means set by reasoning or tuned to give qualitatively realistic behavior, not measured. Ranges in the last column were tested in sensitivity experiments; a dash means the value was held fixed.

| Parameter | Meaning | Value | Source | Range tested |
| --- | --- | --- | --- | --- |
| **Space and time** | | | | |
| Grid | Lattice size and site width | 550 × 550 sites, 20 µm | Assumed (≈ one cell diameter) | – |
| Time step | Model step; cells act once per day | 1 h; cells every 24 h | Assumed | – |
| Duration | Length of each run | 180 days | Assumed | – |
| Initial tumor | Disc of cells at grid center | radius 2 mm (~22,500 cells) | Assumed | – |
| **Vessels and oxygen** | | | | |
| Vessel layout | Glomeruloid clusters within 4 mm of center | every 240 µm; 5 vessels, radius 20–40 µm | Pattern: Brat & Van Meir 2001; values assumed | – |
| S₀ | Baseline O₂ at a vessel site | 1.2 | Assumed | 0.6–1.4 |
| Leakiness | Maximum delivery loss below integrity 0.7 | 0.45 | Assumed (concept: Jain 2001) | – |
| Normalization boost | Maximum delivery gain, peaking at integrity 0.7 (width 0.2) | 0.25 | Assumed (concept: Jain 2001) | – |
| Occlusion rate | Daily shutdown probability of a vessel within 240 µm of tumor | 0.01 × m | Mechanism: Holash et al. 1999; rate tuned | – |
| m | Occlusion multiplier, 1 + 2(0.5 − I), clipped | 0.2–3 | Assumed | – |
| Diffusion | Coefficient for O₂, VEGF and irinotecan (ADI, 25 sub-steps per day) | 0.5 grid units | Assumed; method: Peaceman & Rachford 1955 | – |
| V_max | O₂ uptake, Grow / Go cells (quiescent: none) | 0.014 / 0.007 | Form: Robertson-Tessi et al. 2015; values assumed | – |
| K_m | Half-saturation of O₂ uptake | 0.05 | Assumed | – |
| Uptake scale | Multiplier matching consumption to supply | 150 | Tuned | – |
| Glycolysis threshold | O₂ below which a cell is glycolytic | 0.15 | Basanta et al. 2008a | – |
| VEGF secretion | Per unit hypoxia score per day; 5% cleared per sub-step | 0.02 | Assumed | – |
| VEGF benefit / cost | Maximum payoff bonus; cost per unit secreted | 40 / 3 ATP | Assumed | – |
| **Game and payoffs** | | | | |
| Oxidative yield | Maximum ATP from oxidative metabolism | 640 | Assumed (structure: Basanta et al. 2008a) | – |
| Glycolytic yield | Maximum ATP from glycolysis | 400 | Assumed | – |
| Payoff O₂ half-saturation | O₂ factor O₂ / (O₂ + 0.6) | 0.6 | Assumed | – |
| c | Motility cost per day | 15 ATP | Assumed | 5–30 |
| Cooperation bonus | Grow payoff gain next to Go (× O₂ factor) | 30% | Assumed | – |
| Go–Go penalty | Competition for free space | 1.5c | Assumed | – |
| Trapped penalty | Go next to Grow (× O₂ factor) | 2c | Assumed | – |
| β | Fermi selection strength | 0.01 | Rule: Szabó & Tőke 1998; Traulsen et al. 2006; value assumed | – |
| k | Consecutive draws needed to switch | 5 | Assumed | – |
| Switching cost | ATP paid when a switch commits | 20 ATP | Assumed | – |
| **Cell behavior** | | | | |
| Movement condition | Minimum share of empty neighbors | 75% (6 of 8) | Assumed | – |
| Movement cost | ATP per move | 5 ATP | Assumed | – |
| Chemotaxis bias | Baseline chance of moving to highest-O₂ site (rises with hypoxia) | 0.6 | Assumed | – |
| Division threshold | ATP store needed to divide (then split equally) | 1,500 ATP | Assumed | – |
| Basal death | Daily probability, Grow / Go | 0.5% / 0.6% | Assumed | – |
| Hypoxic death | Logistic midpoint, width; maximum Grow / Go | 0.06, 0.02; 30% / 20% | Assumed | – |
| Isolation death | Added when all neighbors are empty | +5% | Assumed | – |
| Necrosis threshold | Logistic midpoint, width, for leaving necrotic tissue | 0.08, 0.02 | Assumed | 0.05–0.35 |
| Quiescence | Death protection; persistence boost | × 0.4; × 1.5 | Assumed | – |
| Immune kill | Maximum daily probability; O₂ half-saturation; crowding shield | 2%; 0.15; 0.5 | Assumed | – |
| Pseudopalisade rim | Distance to necrosis or occluded vessel | 60 µm | Brat & Van Meir 2004 | – |
| Rim effects | Go probability; chemotaxis; death; quiescence | +0.3; +0.2; × 2.5; × 0.3 | Death: Rong et al. 2006 *(to verify)*; others assumed | – |
| **Anti-angiogenic drug** | | | | |
| t½ | Plasma half-life (one compartment) | 240 h | Shorter than bevacizumab's ~20 d (Lu et al. 2008) | 48–480 h |
| E_max, EC₅₀ | Drug effect E = E_max · C / (C + EC₅₀) | 0.9, 60 | Form: Goutelle et al. 2008; values assumed | – |
| Pulsed dose | Hourly dose while on; 96 h on, 240 h off | 2.15 | Assumed | 0.5–4 |
| Metronomic dose | Hourly dose, matched average (× 96/336) | 0.61 | Concept: Browder et al. 2000 | – |
| G, E_p | Maximum normalization gain; drug effect at peak | 0.35, 0.45 | Assumed (concept: Jain 2001; Winkler et al. 2004) | E_p 0.25–0.65 |
| L, EC₅₀ (pruning), n | Maximum pruning loss; half-maximal effect; steepness | 0.45, 0.72, 8 | Assumed | EC₅₀ 0.55–0.85 |
| I₀ | Untreated target integrity | 0.5 | Assumed | – |
| Remodeling rate | Daily approach to target integrity; regrowth × 0.75 | 3% | Assumed | – |
| Perfusion | P = 1.2 · max(0.35, 1 − 0.4E) | 1.2, 0.35, 0.4 | Assumed | – |
| **Chemotherapy (irinotecan)** | | | | |
| Schedule | One bolus every 14 days in treated arms | 120 units | Vredenburgh et al. 2007 (schedule); dose assumed | – |
| Half-life | Plasma (SN-38) | 47 h | Mathijssen et al. 2001 *(to verify)* | – |
| Kill | Maximum daily kill; half-maximal level | 15%; 30 | Assumed | – |
| Resistance | Go cells; quiescent cells | × 0.5; × 0.15 | Assumed (Go = O₂-use ratio) | – |
| **Adherence and toxicity** | | | | |
| Adherence | Probability each course is taken | 0.85 | Assumed | 0.5–1.0 |
| Toxicity holds | Daily probability; hold length | 2%; 14 days | Derived from trial adverse-event rates *(source to confirm)* | 0–21 days |
| **Continuous trait (extension)** | | | | |
| κ | Trade-off curvature | – | Assumed | −150 to +150 |
| Movement | Probability of moving | 0.5g | Assumed | – |
| Plasticity | Daily adjustment rate; noise SD | 0.05; 0.01 | Assumed | 0 (control) |
| Inheritance | Mutation SD at division | 0.05 | Assumed | – |
| Initial trait | Starting g | 0.5 ± 0.05 | Assumed | – |
| **Vessel growth (extension)** | | | | |
| Sprouting | Maximum daily probability per open vessel; half-max VEGF; length | 2% or 5%; 0.01; 120 µm | Assumed | 2%, 5% |
