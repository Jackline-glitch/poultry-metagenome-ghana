#!/usr/bin/env bash
set -euo pipefail

BASE="/data/poultry_metagenome"
READS="${BASE}/host_removed_reads"
DB="/data/databases/metaphlan"
INDEX="mpa_vJan25_CHOCOPhlAnSGB_202503"
OUT="${BASE}/results/taxonomy/metaphlan"

mkdir -p "${OUT}/profiles" "${OUT}/bowtie2" "${OUT}/logs"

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
    echo "MetaPhlAn: ${sample}"
    echo "Started: $(date)"
    echo "=============================================="

    metaphlan \
      "${READS}/${sample}_R1.host_removed.fastq.gz,${READS}/${sample}_R2.host_removed.fastq.gz" \
      --input_type fastq \
      --nproc 12 \
      --db_dir "$DB" \
      -x "$INDEX" \
      --mapout "${OUT}/bowtie2/${sample}.bowtie2.bz2" \
      -o "${OUT}/profiles/${sample}_profile.tsv" \
      2> "${OUT}/logs/${sample}.log"

    echo "Completed: ${sample}"
    echo
done

echo "=============================================="
echo "METAPHLAN COMPLETED FOR ALL REMAINING SAMPLES"
echo "=============================================="
