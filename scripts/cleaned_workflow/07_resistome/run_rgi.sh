#!/usr/bin/env bash
set -euo pipefail
PROJECT="${PROJECT:-/data/poultry_metagenome}"
THREADS="${THREADS:-8}"
SAMPLES=(GHJTC01A GHJTC02A GHJTC03A GHJTF01A GHJTF02A GHJTF03A)

ASSEMBLY="${ASSEMBLY:-$PROJECT/results/assembly}"
OUT="${OUT:-$PROJECT/results/resistome/rgi}"
mkdir -p "$OUT"

for s in "${SAMPLES[@]}"; do
  rgi main \
    --input_sequence "$ASSEMBLY/$s/final.contigs.fa" \
    --output_file "$OUT/$s" \
    --input_type contig \
    --clean \
    --local \
    --num_threads "$THREADS"
done
