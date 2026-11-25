#!/usr/bin/env bash
set -euo pipefail
set -o pipefail

BASE="/data/poultry_metagenome"
CLEAN="${BASE}/clean_reads"
OUT="${BASE}/host_removed_reads"
LOG="${BASE}/host_removal/logs"
TMP="${BASE}/host_removal/tmp"
INDEX="${BASE}/host_removal/index/Gallus_gallus_GRCg7b"

mkdir -p "$OUT" "$LOG" "$TMP"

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
    echo "Host removal: ${sample}"
    echo "Started: $(date)"
    echo "=============================================="

    bowtie2 \
      --very-sensitive \
      -x "$INDEX" \
      -1 "${CLEAN}/${sample}_R1.clean.fastq.gz" \
      -2 "${CLEAN}/${sample}_R2.clean.fastq.gz" \
      -p 12 \
      2> "${LOG}/${sample}_bowtie2.log" \
    | samtools view \
        -u \
        -f 12 \
        -F 256 \
        - \
    | samtools sort \
        -n \
        -@ 4 \
        -T "${TMP}/${sample}" \
        - \
    | samtools fastq \
        -@ 4 \
        -1 "${OUT}/${sample}_R1.host_removed.fastq.gz" \
        -2 "${OUT}/${sample}_R2.host_removed.fastq.gz" \
        -0 /dev/null \
        -s /dev/null \
        -n \
        -

    echo "Completed: ${sample}"
    echo
done

echo "=============================================="
echo "HOST REMOVAL COMPLETED FOR ALL SIX SAMPLES"
echo "=============================================="
