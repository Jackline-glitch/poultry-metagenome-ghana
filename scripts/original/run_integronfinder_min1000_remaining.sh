#!/usr/bin/env bash
set -euo pipefail

cd /data/poultry_metagenome

SAMPLES=(
GHJTC01A
GHJTC02A
GHJTC03A
GHJTF01A
GHJTF02A
GHJTF03A
)

for SAMPLE in "${SAMPLES[@]}"
do

    INPUT="results/assembly/filtered/min1000/${SAMPLE}.min1000.fa"
    OUT="results/mobilome/integronfinder/${SAMPLE}"
    RES="${OUT}/Results_Integron_Finder_${SAMPLE}.min1000"
    INT="${RES}/${SAMPLE}.min1000.integrons"
    SUMMARY="${RES}/${SAMPLE}.min1000.summary"

    if [[ -s "$INT" && -s "$SUMMARY" ]]
    then
        echo "===== ${SAMPLE}: already complete; skipping ====="
        continue
    fi

    mkdir -p "$OUT"

    echo
    echo "=================================================="
    echo "INTEGRONFINDER: ${SAMPLE}"
    echo "Started: $(date)"
    echo "=================================================="

    /usr/bin/time -v \
    integron_finder \
      --local-max \
      --cpu 4 \
      --linear \
      --outdir "$OUT" \
      "$INPUT" \
    2>&1 | tee \
      "${OUT}/${SAMPLE}.integronfinder.log"

    echo
    echo "Finished ${SAMPLE}: $(date)"
    echo

done
