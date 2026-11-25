#!/usr/bin/env bash
set -euo pipefail
PROJECT="${PROJECT:-/data/poultry_metagenome}"
THREADS="${THREADS:-8}"
SAMPLES=(GHJTC01A GHJTC02A GHJTC03A GHJTF01A GHJTF02A GHJTF03A)

IN="${IN:-$PROJECT/host_depleted}"
OUT="${OUT:-$PROJECT/results/taxonomy/metaphlan}"
DB="${METAPHLAN_DB:?Set METAPHLAN_DB}"
IDX="${METAPHLAN_INDEX:-mpa_vJan25_CHOCOPhlAnSGB_202503}"
mkdir -p "$OUT"

for s in "${SAMPLES[@]}"; do
  metaphlan \
    "$IN/${s}_hostdepleted_1.fastq.gz,$IN/${s}_hostdepleted_2.fastq.gz" \
    --input_type fastq \
    --nproc "$THREADS" \
    --bowtie2db "$DB" \
    -x "$IDX" \
    -o "$OUT/${s}.profile.tsv"
done
