#!/usr/bin/env bash
set -euo pipefail

cd /data/poultry_metagenome

READDIR="host_removed_reads"
OUTROOT="results/assembly/megahit"
LOGDIR="${OUTROOT}/logs"

mkdir -p "$OUTROOT" "$LOGDIR"

SAMPLES=(
    GHJTC01A
    GHJTC02A
    GHJTC03A
    GHJTF01A
    GHJTF02A
)

for SAMPLE in "${SAMPLES[@]}"
do
    R1="${READDIR}/${SAMPLE}_R1.host_removed.fastq.gz"
    R2="${READDIR}/${SAMPLE}_R2.host_removed.fastq.gz"
    OUTDIR="${OUTROOT}/${SAMPLE}"
    LOG="${LOGDIR}/${SAMPLE}.megahit.log"

    echo
    echo "===================================================="
    echo "STARTING: ${SAMPLE}"
    echo "TIME: $(date)"
    echo "===================================================="

    if [[ ! -f "$R1" || ! -f "$R2" ]]; then
        echo "ERROR: Missing reads for ${SAMPLE}"
        exit 1
    fi

    if [[ -s "${OUTDIR}/final.contigs.fa" ]]; then
        echo "${SAMPLE} already completed. Skipping."
        continue
    fi

    if [[ -d "$OUTDIR" ]]; then
        echo "ERROR: ${OUTDIR} already exists but no completed final.contigs.fa was found."
        echo "Inspect this directory manually before rerunning."
        exit 1
    fi

    set -o pipefail

    /usr/bin/time -v \
    megahit \
      -1 "$R1" \
      -2 "$R2" \
      -o "$OUTDIR" \
      --k-list 21,29,39,59,79,99,119 \
      --memory 0.80 \
      -t 18 \
    2>&1 | tee "$LOG"

    if [[ ! -s "${OUTDIR}/final.contigs.fa" ]]; then
        echo "ERROR: Assembly failed for ${SAMPLE}"
        exit 1
    fi

    echo
    echo "COMPLETED: ${SAMPLE}"
    echo "TIME: $(date)"
done

echo
echo "===================================================="
echo "ALL REMAINING ASSEMBLIES COMPLETED"
echo "TIME: $(date)"
echo "===================================================="
