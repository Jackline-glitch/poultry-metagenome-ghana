#!/usr/bin/env bash
set -euo pipefail
PROJECT="${PROJECT:-/data/poultry_metagenome}"
THREADS="${THREADS:-8}"
SAMPLES=(GHJTC01A GHJTC02A GHJTC03A GHJTF01A GHJTF02A GHJTF03A)

ASSEMBLY="${ASSEMBLY:-$PROJECT/results/assembly}"
OUT="${OUT:-$PROJECT/results/mobilome/genomad}"
DB="${GENOMAD_DB:?Set GENOMAD_DB to geNomad database v1.9}"
mkdir -p "$OUT"

for s in "${SAMPLES[@]}"; do
  genomad end-to-end \
    --cleanup \
    --threads "$THREADS" \
    --splits 8 \
    "$ASSEMBLY/$s/final.contigs.fa" \
    "$OUT/$s" \
    "$DB"
done
