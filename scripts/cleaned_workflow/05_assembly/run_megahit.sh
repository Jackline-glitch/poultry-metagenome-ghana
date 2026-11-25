#!/usr/bin/env bash
set -euo pipefail
PROJECT="${PROJECT:-/data/poultry_metagenome}"
THREADS="${THREADS:-8}"
SAMPLES=(GHJTC01A GHJTC02A GHJTC03A GHJTF01A GHJTF02A GHJTF03A)

IN="${IN:-$PROJECT/host_depleted}"
OUT="${OUT:-$PROJECT/results/assembly}"
mkdir -p "$OUT"

for s in "${SAMPLES[@]}"; do
  megahit \
    -1 "$IN/${s}_hostdepleted_1.fastq.gz" \
    -2 "$IN/${s}_hostdepleted_2.fastq.gz" \
    -o "$OUT/$s" \
    -t "$THREADS"
done
