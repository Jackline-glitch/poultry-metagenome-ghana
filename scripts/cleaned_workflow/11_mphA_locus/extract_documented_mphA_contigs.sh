#!/usr/bin/env bash
set -euo pipefail
PROJECT="${PROJECT:-/data/poultry_metagenome}"
OUT="${OUT:-$PROJECT/results/mphA_locus}"
mkdir -p "$OUT"

# Final locus-bearing contigs documented in the thesis.
declare -A CONTIGS=(
  [GHJTC01A]="k119_147060"
  [GHJTC02A]="k119_26443"
  [GHJTC03A]="k119_46536"
)

for s in GHJTC01A GHJTC02A GHJTC03A; do
  fasta="${PROJECT}/results/assembly/${s}/final.contigs.fa"
  contig="${CONTIGS[$s]}"
  seqkit grep -n -p "$contig" "$fasta" > "$OUT/${s}_${contig}.fa"
done

cat "$OUT"/GHJTC*_k119_*.fa > "$OUT/mphA_commercial_loci.fa"

# For pairwise conservation, use BLASTN after creating a local database or
# run pairwise alignments according to the exact original workstation script.
echo "Extracted focal commercial mph(A)-bearing contigs to $OUT"
