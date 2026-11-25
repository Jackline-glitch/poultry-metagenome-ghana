#!/usr/bin/env bash
set -euo pipefail
PROJECT="${PROJECT:-/data/poultry_metagenome}"
THREADS="${THREADS:-8}"
SAMPLES=(GHJTC01A GHJTC02A GHJTC03A GHJTF01A GHJTF02A GHJTF03A)

IN="${IN:-$PROJECT/host_depleted}"
OUT="${OUT:-$PROJECT/results/taxonomy/kraken2_bracken}"
DB="${KRAKEN2_DB:?Set KRAKEN2_DB to PlusPF 16-GB 20260626 database}"
BRACKEN_READLEN="${BRACKEN_READLEN:-125}"
mkdir -p "$OUT"

for s in "${SAMPLES[@]}"; do
  kraken2 --db "$DB" --threads "$THREADS" --paired \
    --report "$OUT/${s}.kraken2.report" \
    --output "$OUT/${s}.kraken2.out" \
    "$IN/${s}_hostdepleted_1.fastq.gz" "$IN/${s}_hostdepleted_2.fastq.gz"

  bracken -d "$DB" -i "$OUT/${s}.kraken2.report" \
    -o "$OUT/${s}.bracken.species.tsv" \
    -r "$BRACKEN_READLEN" -l S
done
