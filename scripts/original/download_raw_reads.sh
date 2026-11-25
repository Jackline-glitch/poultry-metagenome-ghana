#!/usr/bin/env bash
set -euo pipefail

OUT="/data/poultry_metagenome/raw_data"
cd "$OUT"

wget -c https://data.macrogen-europe.com/macroeu/NovaSeq01/20260908/EN00012613/GHJTC02A_1.fastq.gz
wget -c https://data.macrogen-europe.com/macroeu/NovaSeq01/20260908/EN00012613/GHJTC02A_2.fastq.gz
wget -c https://data.macrogen-europe.com/macroeu/NovaSeq01/20260908/EN00012613/GHJTC03A_1.fastq.gz
wget -c https://data.macrogen-europe.com/macroeu/NovaSeq01/20260908/EN00012613/GHJTC03A_2.fastq.gz
wget -c https://data.macrogen-europe.com/macroeu/NovaSeq01/20260908/EN00012613/GHJTF03A_1.fastq.gz
wget -c https://data.macrogen-europe.com/macroeu/NovaSeq01/20260908/EN00012613/GHJTF03A_2.fastq.gz
wget -c https://data.macrogen-europe.com/macroeu/NovaSeq01/20260908/EN00012613/GHJTF02A_1.fastq.gz
wget -c https://data.macrogen-europe.com/macroeu/NovaSeq01/20260908/EN00012613/GHJTF02A_2.fastq.gz
wget -c https://data.macrogen-europe.com/macroeu/NovaSeq01/20260908/EN00012613/GHJTC01A_1.fastq.gz
wget -c https://data.macrogen-europe.com/macroeu/NovaSeq01/20260908/EN00012613/GHJTC01A_2.fastq.gz
wget -c https://data.macrogen-europe.com/macroeu/NovaSeq01/20260908/EN00012613/GHJTF01A_1.fastq.gz
wget -c https://data.macrogen-europe.com/macroeu/NovaSeq01/20260908/EN00012613/GHJTF01A_2.fastq.gz

echo "All downloads completed."
