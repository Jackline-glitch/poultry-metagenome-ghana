# Source data

This directory contains compact machine-readable data required to reproduce the principal analytical tables and figures from the poultry shotgun-metagenomics thesis.

## Directory structure

- `qc/` — sample-level sequencing and quality-control source data
- `taxonomy/` — MetaPhlAn genus profiles, alpha diversity, PCoA, PERMANOVA and Figure 1 source data
- `nutritional_ecology/` — HUMAnN MetaCyc pathway data and Figure 2 source data
- `functional/` — finalized MetaCyc and CAZyme supplementary-table source data
- `assembly/` — assembly statistics
- `resistance_ecology/` — resistome, virulome, ARG-MGE linkage and mph(A)-mrx-mphR(A) locus source data
- `mobilome/` — mobilome source data
- `integrated/` — integrated production-system comparison data

The canonical plotting scripts are in `scripts/final_figures/`. They use repository-relative paths and can reproduce the final figures without access to the original workstation directory.

The archived scripts in `scripts/original/` remain unchanged and are retained for analytical provenance.

`SHA256SUMS.txt` contains checksums for the deposited TSV files.
