#!/usr/bin/env bash
set -euo pipefail
PROJECT="${PROJECT:-/data/poultry_metagenome}"
THREADS="${THREADS:-8}"
SAMPLES=(GHJTC01A GHJTC02A GHJTC03A GHJTF01A GHJTF02A GHJTF03A)

RAW="${RAW:-$PROJECT/raw}"
CLEAN="${CLEAN:-$PROJECT/clean}"
QC="${QC:-$PROJECT/results/qc}"
mkdir -p "$CLEAN" "$QC/raw_fastqc" "$QC/clean_fastqc"

fastqc -t "$THREADS" -o "$QC/raw_fastqc" "$RAW"/*.fastq.gz
multiqc -o "$QC/raw_multiqc" "$QC/raw_fastqc"

for s in "${SAMPLES[@]}"; do
  fastp \
    -i "$RAW/${s}_1.fastq.gz" -I "$RAW/${s}_2.fastq.gz" \
    -o "$CLEAN/${s}_1.fastq.gz" -O "$CLEAN/${s}_2.fastq.gz" \
    --qualified_quality_phred 20 \
    --unqualified_percent_limit 40 \
    --n_base_limit 5 \
    --length_required 50 \
    --detect_adapter_for_pe \
    --trim_poly_g --poly_g_min_len 10 \
    --thread "$THREADS" \
    --html "$QC/${s}.fastp.html" \
    --json "$QC/${s}.fastp.json"
done

fastqc -t "$THREADS" -o "$QC/clean_fastqc" "$CLEAN"/*.fastq.gz
multiqc -o "$QC/clean_multiqc" "$QC/clean_fastqc" "$QC"/*.fastp.json
