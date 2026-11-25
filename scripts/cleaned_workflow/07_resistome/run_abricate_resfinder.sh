#!/usr/bin/env bash
set -euo pipefail
PROJECT="${PROJECT:-/data/poultry_metagenome}"
THREADS="${THREADS:-8}"
SAMPLES=(GHJTC01A GHJTC02A GHJTC03A GHJTF01A GHJTF02A GHJTF03A)

ASSEMBLY="${ASSEMBLY:-$PROJECT/results/assembly}"
OUT="${OUT:-$PROJECT/results/resistome/resfinder}"
mkdir -p "$OUT"

for s in "${SAMPLES[@]}"; do
  abricate --db resfinder \
    --minid 90 --mincov 80 \
    "$ASSEMBLY/$s/final.contigs.fa" > "$OUT/${s}.resfinder.tsv"
done
