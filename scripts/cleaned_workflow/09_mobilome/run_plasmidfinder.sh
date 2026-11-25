#!/usr/bin/env bash
set -euo pipefail
PROJECT="${PROJECT:-/data/poultry_metagenome}"
THREADS="${THREADS:-8}"
SAMPLES=(GHJTC01A GHJTC02A GHJTC03A GHJTF01A GHJTF02A GHJTF03A)

ASSEMBLY="${ASSEMBLY:-$PROJECT/results/assembly}"
OUT="${OUT:-$PROJECT/results/mobilome/plasmidfinder}"
mkdir -p "$OUT"

for s in "${SAMPLES[@]}"; do
  abricate --db plasmidfinder \
    "$ASSEMBLY/$s/final.contigs.fa" > "$OUT/${s}.plasmidfinder.tsv"
done
