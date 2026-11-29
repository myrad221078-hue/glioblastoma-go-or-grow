#!/bin/bash
# Run the next K unfinished chi jobs (4 in parallel) within one call. Usage: bash batch.sh K
cd "$(dirname "$0")"; K=${1:-4}; mkdir -p runs
todo=()
for r in $(seq 0 19); do
  for spec in "NO_DRUG|mode=NO_DRUG" "CHEMO_ONLY|mode=METRONOMIC_DRUG drugDosePerTick=0" "METRONOMIC_DRUG|mode=METRONOMIC_DRUG" "PULSED_DRUG|mode=PULSED_DRUG"; do
    name="${spec%%|*}_r$r"; args="${spec#*|} replicate=$r"
    [ -s runs/$name.csv ] && continue
    [ -e runs/$name.claimed ] && continue
    todo+=("$name $args")
  done
done
printf '%s\n' "${todo[@]:0:$K}" | xargs -P 4 -L 1 bash -c 'name=$0
  timeout 176 java -Djava.awt.headless=true -cp "cls:../HAL/lib/*" MyCode.Tumor_Model --chi ticks=4320 "$@" > runs/$name.part 2>/dev/null
  n=$(wc -l < runs/$name.part); if [ "$n" -ge 180 ]; then cp runs/$name.part runs/$name.csv; echo "done $name"; else echo "short $name ($n)"; fi'
