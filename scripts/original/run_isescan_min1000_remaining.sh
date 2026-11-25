#!/usr/bin/env bash
set -euo pipefail

cd /data/poultry_metagenome

SAMPLES=(
GHJTC01A
GHJTC02A
GHJTC03A
GHJTF01A
GHJTF02A
)

for SAMPLE in "${SAMPLES[@]}"
do

    INPUT="results/assembly/filtered/min1000/${SAMPLE}.min1000.fa"
    OUT="results/mobilome/isescan_min1000/${SAMPLE}"

    mkdir -p "$OUT"

    RESULT="${OUT}/min1000/${SAMPLE}.min1000.fa.tsv"

    if [[ -s "$RESULT" ]]
    then
        echo "===== ${SAMPLE}: already complete; skipping ====="
        continue
    fi

    echo
    echo "=================================================="
    echo "ISESCAN: ${SAMPLE}"
    echo "Started: $(date)"
    echo "=================================================="

    /usr/bin/time -v \
    isescan.py \
      --seqfile "$INPUT" \
      --output "$OUT" \
      --nthread 18 \
      --removeShortIS \
    2>&1 | tee "${OUT}/${SAMPLE}.isescan.log"

    echo
    echo "Finished ${SAMPLE}: $(date)"
    echo

done
