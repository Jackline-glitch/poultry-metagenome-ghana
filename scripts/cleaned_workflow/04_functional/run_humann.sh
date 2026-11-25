#!/usr/bin/env bash
set -euo pipefail
PROJECT="${PROJECT:-/data/poultry_metagenome}"
THREADS="${THREADS:-8}"
SAMPLES=(GHJTC01A GHJTC02A GHJTC03A GHJTF01A GHJTF02A GHJTF03A)

IN="${IN:-$PROJECT/host_depleted}"
OUT="${OUT:-$PROJECT/results/functional/humann}"
NUC_DB="${HUMANN_NUC_DB:?Set HUMANN_NUC_DB to ChocoPhlAn directory}"
PROT_DB="${HUMANN_PROT_DB:?Set HUMANN_PROT_DB to UniRef50 directory}"
mkdir -p "$OUT"

for s in "${SAMPLES[@]}"; do
  # HUMAnN input naming/layout may differ from the original workstation.
  # Use the exact original script from scripts/original/ for archival reproduction.
  humann \
    --input "$IN/${s}_hostdepleted_1.fastq.gz" \
    --output "$OUT/$s" \
    --threads "$THREADS" \
    --nucleotide-database "$NUC_DB" \
    --protein-database "$PROT_DB"
done
