#!/usr/bin/env bash
set -euo pipefail
PROJECT="${PROJECT:-/data/poultry_metagenome}"
THREADS="${THREADS:-8}"
SAMPLES=(GHJTC01A GHJTC02A GHJTC03A GHJTF01A GHJTF02A GHJTF03A)

ASSEMBLY="${ASSEMBLY:-$PROJECT/results/assembly}"
OUT="${OUT:-$PROJECT/results/cazymes}"
DBCAN_DB="${DBCAN_DB:?Set DBCAN_DB}"
mkdir -p "$OUT"

for s in "${SAMPLES[@]}"; do
  mkdir -p "$OUT/$s"
  prodigal \
    -i "$ASSEMBLY/$s/final.contigs.fa" \
    -a "$OUT/$s/${s}.faa" \
    -d "$OUT/$s/${s}.fna" \
    -p meta \
    -q

  run_dbcan "$OUT/$s/${s}.faa" protein \
    --db_dir "$DBCAN_DB" \
    --out_dir "$OUT/$s/dbcan" \
    --tools all \
    --dia_cpu "$THREADS" --hmm_cpu "$THREADS"
done
