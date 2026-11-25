#!/usr/bin/env bash
set -euo pipefail
PROJECT="${PROJECT:-/data/poultry_metagenome}"
THREADS="${THREADS:-8}"
SAMPLES=(GHJTC01A GHJTC02A GHJTC03A GHJTF01A GHJTF02A GHJTF03A)

ASSEMBLY="${ASSEMBLY:-$PROJECT/results/assembly}"
OUT="${OUT:-$PROJECT/results/mobilome/integronfinder}"
mkdir -p "$OUT"

for s in "${SAMPLES[@]}"; do
  integron_finder \
    "$ASSEMBLY/$s/final.contigs.fa" \
    --outdir "$OUT/$s" \
    --cpu "$THREADS" \
    --local-max
done
