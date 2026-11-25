#!/usr/bin/env bash
set -euo pipefail
PROJECT="${PROJECT:-/data/poultry_metagenome}"
THREADS="${THREADS:-8}"
SAMPLES=(GHJTC01A GHJTC02A GHJTC03A GHJTF01A GHJTF02A GHJTF03A)

ASSEMBLY="${ASSEMBLY:-$PROJECT/results/assembly}"
OUT="${OUT:-$PROJECT/results/mobilome/isescan}"
mkdir -p "$OUT"

for s in "${SAMPLES[@]}"; do
  mkdir -p "$OUT/$s"
  isescan.py --seqfile "$ASSEMBLY/$s/final.contigs.fa" \
    --output "$OUT/$s" --nthread "$THREADS"
done
