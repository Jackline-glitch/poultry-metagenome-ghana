#!/usr/bin/env bash
set -euo pipefail

cd /data/poultry_metagenome

DB="/data/databases/genomad/genomad_db"

SAMPLES=(
    GHJTC01A
    GHJTC02A
    GHJTF01A
    GHJTF02A
    GHJTF03A
)

mkdir -p results/mobilome/genomad
mkdir -p logs/genomad

for SAMPLE in "${SAMPLES[@]}"
do

    INPUT="results/assembly/filtered/min1000/${SAMPLE}.min1000.fa"
    OUTDIR="results/mobilome/genomad/${SAMPLE}"
    LOG="logs/genomad/${SAMPLE}.genomad.log"

    SUMMARY="${OUTDIR}/${SAMPLE}.min1000_summary/${SAMPLE}.min1000_virus_summary.tsv"

    echo
    echo "============================================================"
    echo "Starting geNomad: ${SAMPLE}"
    echo "============================================================"
    date

    if [[ -s "$SUMMARY" ]]
    then
        echo "${SAMPLE}: completed summary already exists — SKIPPING"
        continue
    fi

    mkdir -p "$OUTDIR"

    /usr/bin/time -v \
    genomad end-to-end \
        --cleanup \
        --threads 4 \
        --splits 8 \
        "$INPUT" \
        "$OUTDIR" \
        "$DB" \
        2>&1 | tee "$LOG"

    echo
    echo "Completed: ${SAMPLE}"
    date

done

echo
echo "============================================================"
echo "ALL REMAINING geNomad RUNS COMPLETED"
echo "============================================================"
date
