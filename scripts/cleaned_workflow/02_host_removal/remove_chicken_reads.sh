#!/usr/bin/env bash
set -euo pipefail
PROJECT="${PROJECT:-/data/poultry_metagenome}"
THREADS="${THREADS:-8}"
SAMPLES=(GHJTC01A GHJTC02A GHJTC03A GHJTF01A GHJTF02A GHJTF03A)

CLEAN="${CLEAN:-$PROJECT/clean}"
OUT="${OUT:-$PROJECT/host_depleted}"
REF="${CHICKEN_REF:?Set CHICKEN_REF to GRCg7b FASTA}"
INDEX="${CHICKEN_INDEX:-$PROJECT/reference/chicken/GRCg7b}"
mkdir -p "$OUT" "$(dirname "$INDEX")"

if [[ ! -f "${INDEX}.1.bt2" && ! -f "${INDEX}.1.bt2l" ]]; then
  bowtie2-build "$REF" "$INDEX"
fi

for s in "${SAMPLES[@]}"; do
  bowtie2 -x "$INDEX" \
    -1 "$CLEAN/${s}_1.fastq.gz" -2 "$CLEAN/${s}_2.fastq.gz" \
    --threads "$THREADS" \
    --un-conc-gz "$OUT/${s}_hostdepleted_%.fastq.gz" \
    -S /dev/null 2> "$OUT/${s}.bowtie2_host.log"
done
