#!/usr/bin/env bash

set -euo pipefail

PROJECT="/data/poultry_metagenome"
THREADS=18

INPUT_DIR="${PROJECT}/results/functional/humann/inputs"
PROFILE_DIR="${PROJECT}/results/functional/humann/metaphlan_pilot"
OUTPUT_DIR="${PROJECT}/results/functional/humann/output"
LOG_DIR="${PROJECT}/results/functional/humann/logs"

CHOCO="/data/databases/chocophlan"
UNIREF="/data/databases/humann"

MPA_DB="/data/databases/metaphlan_vJun23"
MPA_INDEX="mpa_vJun23_CHOCOPhlAnSGB_202403"

SEQKIT="/home/sakyi/miniconda3/bin/seqkit"

SAMPLES=(
    GHJTC03A
    GHJTF01A
    GHJTF02A
    GHJTF03A
)

mkdir -p "${INPUT_DIR}" "${PROFILE_DIR}" "${OUTPUT_DIR}" "${LOG_DIR}"

echo "============================================================"
echo "POULTRY METAGENOME HUMAnN BATCH"
echo "Started: $(date)"
echo "Threads per sample: ${THREADS}"
echo "Samples: ${SAMPLES[*]}"
echo "============================================================"

for SAMPLE in "${SAMPLES[@]}"
do
    echo
    echo "============================================================"
    echo "STARTING ${SAMPLE}"
    echo "$(date)"
    echo "============================================================"

    R1="${PROJECT}/host_removed_reads/${SAMPLE}_R1.host_removed.fastq.gz"
    R2="${PROJECT}/host_removed_reads/${SAMPLE}_R2.host_removed.fastq.gz"
    COMBINED="${INPUT_DIR}/${SAMPLE}.fastq.gz"

    PROFILE="${PROFILE_DIR}/${SAMPLE}_vJun23_profile.tsv"
    BT2OUT="${PROFILE_DIR}/${SAMPLE}_vJun23.bowtie2.bz2"
    MPA_LOG="${LOG_DIR}/${SAMPLE}_vJun23_metaphlan.log"

    SAMPLE_OUT="${OUTPUT_DIR}/${SAMPLE}"
    HUMANN_LOG="${LOG_DIR}/${SAMPLE}_humann.log"

    GENE="${SAMPLE_OUT}/${SAMPLE}_genefamilies.tsv"
    PATHAB="${SAMPLE_OUT}/${SAMPLE}_pathabundance.tsv"
    PATHCOV="${SAMPLE_OUT}/${SAMPLE}_pathcoverage.tsv"

    if [[ ! -s "${R1}" || ! -s "${R2}" ]]; then
        echo "ERROR: Missing host-removed reads for ${SAMPLE}"
        exit 1
    fi

    if [[ ! -s "${COMBINED}" ]]; then
        echo "[${SAMPLE}] Creating combined FASTQ..."
        cat "${R1}" "${R2}" > "${COMBINED}"
    else
        echo "[${SAMPLE}] Combined FASTQ already exists."
    fi

    echo "[${SAMPLE}] Checking gzip integrity..."
    gzip -t "${COMBINED}"

    echo "[${SAMPLE}] FASTQ statistics:"
    "${SEQKIT}" stats "${COMBINED}"

    if [[ -s "${PROFILE}" ]] && head -1 "${PROFILE}" | grep -q "${MPA_INDEX}"
    then
        echo "[${SAMPLE}] Valid MetaPhlAn vJun23 profile already exists."
    else
        echo "[${SAMPLE}] Running MetaPhlAn vJun23..."

        rm -f "${PROFILE}" "${BT2OUT}"

        metaphlan \
            "${R1},${R2}" \
            --input_type fastq \
            --nproc "${THREADS}" \
            --bowtie2db "${MPA_DB}" \
            --index "${MPA_INDEX}" \
            --bowtie2out "${BT2OUT}" \
            -o "${PROFILE}" \
            2> "${MPA_LOG}"
    fi

    if [[ -s "${GENE}" && -s "${PATHAB}" && -s "${PATHCOV}" ]]
    then
        echo "[${SAMPLE}] HUMAnN outputs already complete. Skipping."
        continue
    fi

    if [[ -d "${SAMPLE_OUT}" ]]; then
        echo "[${SAMPLE}] Removing incomplete HUMAnN output directory..."
        rm -rf "${SAMPLE_OUT}"
    fi

    mkdir -p "${SAMPLE_OUT}"

    echo "[${SAMPLE}] Running HUMAnN with ${THREADS} threads..."
    echo "[${SAMPLE}] Started: $(date)"

    /usr/bin/time -v humann \
        --input "${COMBINED}" \
        --output "${SAMPLE_OUT}" \
        --threads "${THREADS}" \
        --taxonomic-profile "${PROFILE}" \
        --nucleotide-database "${CHOCO}" \
        --protein-database "${UNIREF}" \
        > "${HUMANN_LOG}" 2>&1

    if [[ -s "${GENE}" && -s "${PATHAB}" && -s "${PATHCOV}" ]]
    then
        echo "[${SAMPLE}] HUMAnN SUCCESS"
        echo "[${SAMPLE}] Completed: $(date)"
        ls -lh "${GENE}" "${PATHAB}" "${PATHCOV}"
    else
        echo "ERROR: HUMAnN outputs missing for ${SAMPLE}"
        echo "Check ${HUMANN_LOG}"
        exit 1
    fi
done

echo
echo "============================================================"
echo "ALL FOUR REMAINING SAMPLES COMPLETED"
echo "$(date)"
echo "============================================================"
