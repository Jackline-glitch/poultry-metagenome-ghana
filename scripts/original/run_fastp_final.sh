#!/usr/bin/env bash
set -euo pipefail

RAW="/data/poultry_metagenome/raw_data"
OUT="/data/poultry_metagenome/clean_reads"
LOG="/data/poultry_metagenome/logs"

mkdir -p "$OUT" "$LOG"

samples=(
GHJTF01A
GHJTF02A
GHJTF03A
GHJTC01A
GHJTC02A
GHJTC03A
)

for sample in "${samples[@]}"
do
    echo "=============================================="
    echo "Processing ${sample}"
    echo "Started: $(date)"
    echo "=============================================="

    fastp \
      --in1 "${RAW}/${sample}_1.fastq.gz" \
      --in2 "${RAW}/${sample}_2.fastq.gz" \
      --out1 "${OUT}/${sample}_R1.clean.fastq.gz" \
      --out2 "${OUT}/${sample}_R2.clean.fastq.gz" \
      --detect_adapter_for_pe \
      --trim_poly_g \
      --poly_g_min_len 10 \
      --qualified_quality_phred 20 \
      --unqualified_percent_limit 40 \
      --n_base_limit 5 \
      --max_len2 125 \
      --length_required 50 \
      --thread 8 \
      --html "${LOG}/${sample}_fastp.html" \
      --json "${LOG}/${sample}_fastp.json" \
      > "${LOG}/${sample}_fastp.log" 2>&1

    echo "Completed: ${sample}"
    echo
done

echo "=============================================="
echo "ALL SIX SAMPLES COMPLETED"
echo "=============================================="
