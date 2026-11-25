#!/usr/bin/env bash
set -euo pipefail

cd /data/poultry_metagenome

INPUT="results/assembly/filtered/min500"
OUTROOT="results/resistome/rgi_contigs"

mkdir -p "$OUTROOT"

SAMPLES=(
    GHJTC01A
    GHJTC02A
    GHJTC03A
    GHJTF01A
    GHJTF02A
)

for SAMPLE in "${SAMPLES[@]}"
do
    FASTA="${INPUT}/${SAMPLE}.min500.fa"
    OUTDIR="${OUTROOT}/${SAMPLE}"
    PREFIX="${OUTDIR}/${SAMPLE}"
    LOG="${OUTDIR}/${SAMPLE}.rgi.log"

    mkdir -p "$OUTDIR"

    echo
    echo "=================================================="
    echo "RGI START: ${SAMPLE}"
    echo "TIME: $(date)"
    echo "=================================================="

    if [[ -s "${PREFIX}.txt" ]]; then
        echo "${SAMPLE} already completed. Skipping."
        continue
    fi

    set -o pipefail

    /usr/bin/time -v \
    rgi main \
      -i "$FASTA" \
      -o "$PREFIX" \
      -t contig \
      -a DIAMOND \
      -n 18 \
      --local \
      --low_quality \
      -d wgs \
      --clean \
      --keep \
    2>&1 | tee "$LOG"

    if [[ ! -s "${PREFIX}.txt" ]]; then
        echo "ERROR: RGI did not produce ${PREFIX}.txt"
        exit 1
    fi

    echo
    echo "COMPLETED: ${SAMPLE}"
    echo "TIME: $(date)"
done

echo
echo "=================================================="
echo "ALL REMAINING RGI CONTIG SCREENS COMPLETED"
echo "TIME: $(date)"
echo "=================================================="
