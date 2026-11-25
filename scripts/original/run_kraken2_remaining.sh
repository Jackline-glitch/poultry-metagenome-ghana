#!/usr/bin/env bash
set -euo pipefail

BASE="/data/poultry_metagenome"
READS="${BASE}/host_removed_reads"
DB="/data/databases/kraken2/pluspf16_20260626"
OUT="${BASE}/results/taxonomy/kraken2"

mkdir -p "${OUT}/reports" "${OUT}/outputs" "${OUT}/logs"

samples=(
GHJTF01A
GHJTF02A
GHJTF03A
GHJTC02A
GHJTC03A
)

for sample in "${samples[@]}"
do
    echo "=============================================="
    echo "Kraken2: ${sample}"
    echo "Started: $(date)"
    echo "=============================================="

    kraken2 \
      --db "$DB" \
      --paired \
      --gzip-compressed \
      --threads 12 \
      --use-names \
      --report "${OUT}/reports/${sample}.report" \
      --output "${OUT}/outputs/${sample}.kraken" \
      "${READS}/${sample}_R1.host_removed.fastq.gz" \
      "${READS}/${sample}_R2.host_removed.fastq.gz" \
      2> "${OUT}/logs/${sample}.log"

    echo "Completed: ${sample}"
    echo
done

echo "=============================================="
echo "KRAKEN2 COMPLETED FOR ALL REMAINING SAMPLES"
echo "=============================================="
