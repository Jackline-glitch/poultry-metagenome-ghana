#!/usr/bin/env bash
set -euo pipefail

cd /data/poultry_metagenome

SAMPLES=(
    GHJTC01A
    GHJTC02A
    GHJTC03A
    GHJTF01A
    GHJTF02A
)

for SAMPLE in "${SAMPLES[@]}"
do
    echo
    echo "=================================================="
    echo "STARTING: ${SAMPLE}"
    echo "TIME: $(date)"
    echo "=================================================="

    CONTIGS="results/assembly/filtered/min500/${SAMPLE}.min500.fa"

    BASE="results/resistome/prodigal_rgi/${SAMPLE}"
    PROD="${BASE}/prodigal"
    RGI="${BASE}/rgi_final"

    mkdir -p "$PROD" "$RGI"

    PROTEINS="${PROD}/${SAMPLE}.proteins.faa"
    CLEAN="${PROD}/${SAMPLE}.proteins.rgi.faa"
    GENES="${PROD}/${SAMPLE}.genes.fna"
    GFF="${PROD}/${SAMPLE}.genes.gff"
    PRODLOG="${PROD}/${SAMPLE}.prodigal.log"

    RGIPREFIX="${RGI}/${SAMPLE}"
    RGILOG="${RGI}/${SAMPLE}.rgi.log"

    # --------------------------------------------------
    # 1. PRODIGAL
    # --------------------------------------------------

    if [[ ! -s "$PROTEINS" || ! -s "$GFF" ]]; then

        echo
        echo "===== PRODIGAL: ${SAMPLE} ====="

        /usr/bin/time -v \
        prodigal \
          -i "$CONTIGS" \
          -a "$PROTEINS" \
          -d "$GENES" \
          -f gff \
          -o "$GFF" \
          -p meta \
        2>&1 | tee "$PRODLOG"

    else
        echo "Prodigal outputs already exist. Skipping."
    fi

    # --------------------------------------------------
    # 2. PREPARE RGI-SAFE PROTEINS
    # --------------------------------------------------

    echo
    echo "===== CLEANING PROTEINS: ${SAMPLE} ====="

    SAMPLE="$SAMPLE" \
    PROTEINS="$PROTEINS" \
    CLEAN="$CLEAN" \
    python - <<'PY'
import os

inp = os.environ["PROTEINS"]
out = os.environ["CLEAN"]

records = 0
terminal_stops = 0
internal_stops = 0

header = None
seq = []

def write_record(fout, header, seq):
    global records, terminal_stops, internal_stops

    s = "".join(seq)
    records += 1

    if s.endswith("*"):
        terminal_stops += 1
        s = s[:-1]

    if "*" in s:
        internal_stops += 1

    clean_id = header.split()[0]
    fout.write(">" + clean_id + "\n")

    for i in range(0, len(s), 60):
        fout.write(s[i:i+60] + "\n")

with open(inp) as fin, open(out, "w") as fout:
    for line in fin:
        line = line.rstrip()

        if line.startswith(">"):
            if header is not None:
                write_record(fout, header, seq)

            header = line[1:]
            seq = []
        else:
            seq.append(line)

    if header is not None:
        write_record(fout, header, seq)

print("Proteins written:", records)
print("Terminal * removed:", terminal_stops)
print("Internal * remaining:", internal_stops)
PY

    # Stop if any protein still contains an asterisk
    if grep -v '^>' "$CLEAN" | grep -q '\*'; then
        echo "ERROR: internal * detected in ${CLEAN}"
        exit 1
    fi

    # --------------------------------------------------
    # 3. RGI PROTEIN MODE
    # --------------------------------------------------

    if [[ ! -s "${RGIPREFIX}.txt" ]]; then

        echo
        echo "===== RGI: ${SAMPLE} ====="

        set -o pipefail

        /usr/bin/time -v \
        rgi main \
          -i "$CLEAN" \
          -o "$RGIPREFIX" \
          -t protein \
          -a DIAMOND \
          -n 18 \
          --local \
          -d wgs \
          --clean \
        2>&1 | tee "$RGILOG"

    else
        echo "RGI final output already exists. Skipping."
    fi

    if [[ ! -s "${RGIPREFIX}.txt" ]]; then
        echo "ERROR: RGI output missing for ${SAMPLE}"
        exit 1
    fi

    echo
    echo "COMPLETED: ${SAMPLE}"
    echo "TIME: $(date)"
done

echo
echo "=================================================="
echo "ALL FIVE FINAL RESISTOME RUNS COMPLETE"
echo "TIME: $(date)"
echo "=================================================="
