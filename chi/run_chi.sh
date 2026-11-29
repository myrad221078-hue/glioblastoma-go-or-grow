#!/bin/bash
# Runs the chi measurement: 4 arms x N replicates, 180 days, 4 at a time. Resumable.
cd "$(dirname "$0")"
N=${1:-10}
CP="cls:../HAL/lib/*"
mkdir -p runs
jobs=()
for r in $(seq 0 $((N-1))); do
  jobs+=("NO_DRUG_r$r mode=NO_DRUG replicate=$r")
  jobs+=("CHEMO_ONLY_r$r mode=METRONOMIC_DRUG drugDosePerTick=0 replicate=$r")
  jobs+=("METRONOMIC_DRUG_r$r mode=METRONOMIC_DRUG replicate=$r")
  jobs+=("PULSED_DRUG_r$r mode=PULSED_DRUG replicate=$r")
done
printf '%s\n' "${jobs[@]}" | xargs -P 4 -L 1 bash -c '
  name=$0
  [ -s runs/$name.csv ] && exit 0
  java -Djava.awt.headless=true -cp "'"$CP"'" MyCode.Tumor_Model --chi ticks=4320 "$@" > runs/$name.csv.tmp 2>/dev/null && mv runs/$name.csv.tmp runs/$name.csv && echo done $name'
