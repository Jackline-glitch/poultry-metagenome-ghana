#!/usr/bin/env bash
set -euo pipefail

cd /data/poultry_metagenome

DB="/data/databases/dbcan"

SAMPLES=(
    GHJTC01A
    GHJTC02A
    GHJTF01A
    GHJTF02A
    GHJTF03A
)

mkdir -p results/cazyme/dbcan
mkdir -p logs/cazyme

for SAMPLE in "${SAMPLES[@]}"
do

    INPUT="results/resistome/prodigal_rgi/${SAMPLE}/prodigal/${SAMPLE}.proteins.faa"
    OUTDIR="results/cazyme/dbcan/${SAMPLE}"
    LOG="logs/cazyme/${SAMPLE}.dbcan.log"

    echo
    echo "============================================================"
    echo "Starting dbCAN: ${SAMPLE}"
    echo "============================================================"
    date

    # Skip completed runs
    if [[ -s "${OUTDIR}/overview.tsv" ]]
    then
        echo "${SAMPLE}: overview.tsv already exists — SKIPPING"
        continue
    fi

    mkdir -p "${OUTDIR}"

    /usr/bin/time -v \
    run_dbcan CAZyme_annotation \
        --input_raw_data "${INPUT}" \
        --mode protein \
        --output_dir "${OUTDIR}" \
        --db_dir "${DB}" \
        --methods diamond,hmm,dbCANsub \
        --threads 8 \
        2>&1 | tee "${LOG}"

    echo
    echo "Completed: ${SAMPLE}"
    date

done

echo
echo "============================================================"
echo "ALL REMAINING dbCAN RUNS COMPLETED"
echo "============================================================"
date
