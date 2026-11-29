#!/bin/bash
# Rebuild every figure with the Nov 13 cleanup (American spelling, 0–180 day axes,
# minus signs, k-format counts, day-180 labels) and assemble the numbered paper set.
# Run from the HALProject folder:   bash rebuild_figures.sh
set -e
cd "$(dirname "$0")"
OUT=figures_v13
mkdir -p "$OUT" figures_final_numbered_v13
python3 make_figures.py --out "$OUT" | tee figures_v13_log.txt
python3 make_fig_migcost.py --out "$OUT"
python3 schematic.py
python3 make_table1.py table1_parameters.md figures_final_numbered_v13/Table1_parameters.pdf
while read new old; do
  for ext in pdf png; do cp "$OUT/$old.$ext" "figures_final_numbered_v13/$new.$ext"; done
done <<'MAP'
Fig01_model_schematic figM1_cell_step
Fig02_game_payoffs fig01_game_payoffs
Fig03_composition_burden fig05_regimen_composition_burden
Fig04_vessels_oxygen fig06_vascular_oxygenation
Fig05_spatial_maps fig07_spatial_morphology
Fig06_day180_summary fig22_day180_summary
Fig07_go_vs_oxygen fig08_phase_plane
Fig08_delivered_exposure fig25_exposure_synthesis
Fig09_branching fig20_branching
Fig10_window_sensitivity fig23_window_sensitivity
Fig11_vessel_sprouting fig26_angiogenesis_robustness
Fig12_migration_cost fig27_migration_cost
FigS01_selection_dynamics fig03_selection_dynamics
FigS02_game_structure fig02_game_structure
FigS03_outcome_map fig04_outcome_map
FigS04_integrated_response fig09_integrated_response
FigS05_drug_delivery fig10_drug_delivery
FigS06_drug_components fig17_drug_components
FigS07_progression fig11_progression_by_adherence
FigS08_dose_intensity fig12_dose_intensity
FigS09_dose_adherence fig13_dose_adherence_robustness
FigS10_toxicity_holds fig18_toxicity_holds
FigS11_dose_migration_cost fig14_dose_migration_cost
FigS12_half_life fig15_half_life
FigS13_trait_evolution fig19_trait_evolution
FigS14_trait_space fig21_trait_space
FigS15_front_speed fig24_chi_front_speed
FigS16_necrosis fig16_necrosis_sensitivity
MAP
echo "Done: figures_final_numbered_v13"
