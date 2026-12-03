# Comparative shotgun metagenomics of free-range and commercial housed-layer poultry in Cape Coast, Ghana


**Zenodo DOI (v1.1.0):** [10.5281/zenodo.24788890](https://doi.org/10.5281/zenodo.24788890)

**Previous Zenodo release (v1.0.1):** `10.5281/zenodo.24752791`

**NCBI BioProject:** `PRJNA1568465`  
**SRA Study:** `SRP760135`


This repository is prepared to support reproducibility of the MPhil thesis:

**Comparative shotgun metagenomic characterisation of the faecal microbiome, functional potential and antimicrobial resistance ecology of free-range and commercial housed-layer poultry in Cape Coast, Ghana**

The study used six independent farm-level composite faecal metagenomes:
three household free-range farms (GHJTF01A, GHJTF02A, GHJTF03A) and three commercial housed-layer farms (GHJTC01A, GHJTC02A, GHJTC03A).

## Important provenance note

The repository distinguishes between two script sets:

1. `scripts/original/` — the exact scripts copied from the analysis workstation.
2. `scripts/cleaned_workflow/` — portable, documented wrappers reconstructed from the thesis Methods for reproducibility and public release.

The exact original scripts should be collected from the workstation using:

```bash
bash scripts/00_collect_original_scripts.sh /data/poultry_metagenome
```

This command copies the scripts without modifying them and generates SHA-256 checksums. Do not replace the original scripts with rewritten versions.

## Analysis overview

The analytical workflow included:

- FastQC/MultiQC raw-read quality assessment
- fastp trimming and quality filtering
- Bowtie2 removal of chicken host reads against *Gallus gallus* GRCg7b
- MetaPhlAn taxonomic profiling
- Kraken2/Bracken secondary taxonomic validation
- HUMAnN functional profiling, MetaCyc pathways, EC and KO regrouping
- MEGAHIT independent per-farm assembly
- Prodigal/dbCAN CAZyme analysis
- CARD/RGI broad resistome analysis
- ABRicate/ResFinder assembly-based acquired ARG screening
- KMA read-level ResFinder ARG quantification
- ABRicate/VFDB virulome analysis
- ISEScan insertion-sequence analysis
- IntegronFinder integron/attC analysis
- PlasmidFinder replicon screening
- geNomad plasmid/virus/provirus classification
- coordinate-based ARG–MGE linkage analysis
- targeted `mph(A)-mrx-mphR(A)` locus analysis
- exact 3-vs-3 permutation tests, Cliff's delta, Bray-Curtis/Jaccard ordination and PERMANOVA

## Reproducibility principle

The biological sampling unit is the **farm-level composite**, not the individual bird or sequencing read. Statistical analyses must therefore use `n = 3` independent farms per production system.

With three farms per group there are only 20 unique 3-vs-3 allocations. The minimum attainable two-sided exhaustive permutation P-value is therefore 0.10. Effect sizes, complete farm-level ordering and biological consistency should be reported alongside P-values.

## Raw data

Raw FASTQ files are deposited in the NCBI Sequence Read Archive under BioProject **PRJNA1568465** and SRA Study **SRP760135** and are not committed to GitHub. Sample-level BioSample and SRA run accessions are provided in `DATA_AVAILABILITY.md` and `metadata/ncbi_accessions.tsv`.

Large intermediate files, reference databases, Bowtie2 indexes and assemblies should also remain outside Git.

## Repository structure

```text
environment/              software and database versions
metadata/                 sample metadata
docs/                     code/data availability text
scripts/original/         exact scripts copied from workstation
scripts/cleaned_workflow/ portable documented workflow wrappers
source_data/              compact data used to recreate figures/tables
supplementary_tables/     final supplementary tables
results/                  lightweight final outputs only
```

## Before public release

1. Run `scripts/00_collect_original_scripts.sh`.
2. Review all scripts for passwords, tokens, personal paths and confidential farm information.
3. Replace absolute paths with configurable variables **only in cleaned copies**; preserve originals unchanged.
4. Raw sequence data deposited at NCBI SRA: PRJNA1568465 / SRP760135.
5. Add final GitHub URL to `CITATION.cff`.
6. Create a tagged release (e.g. `v1.0.0`).
7. Archive the release in Zenodo to obtain a DOI.

## Citation

See `CITATION.cff`.

## License

Code is released under the MIT License. Data tables may require separate licensing depending on the final repository policy.

## Manuscript supplementary material

[Manuscript 2: acquired resistome and virulome (Tables S1A–S8A)](supplementary_tables/manuscript2/README.md). This manuscript-specific supplement includes the complete Excel workbook and original TSV files. The thesis supplementary tables remain unchanged.

## Reproducing final thesis tables and figures

Set the root directory containing the original analysis outputs:

```bash
export POULTRY_PROJECT=/data/poultry_metagenome
```

Then activate the analysis environment containing the required Python packages and run:

```bash
bash scripts/run_final_artifacts.sh
```

The `scripts/original/` directory contains checksummed copies of the original workstation scripts and is retained for provenance. These files have not been modified.

The `scripts/final_tables/` and `scripts/final_figures/` directories contain portable copies of the scripts used to generate the final analytical outputs.

Internal historical identifiers such as `Commercial_caged` may remain where required for compatibility with existing analysis files. Public-facing labels use `Commercial housed-layer` to accurately describe the commercial production system sampled in this study.

## Release history

- **v1.1.0** — Manuscript 2 supplementary tables S1A–S8A (34 TSV files, indexed Excel workbook and checksums); previous thesis tables preserved. Zenodo DOI: `10.5281/zenodo.24788890`
- **v1.0.1** — corrected poultry age range to 12–18 months. Zenodo DOI: `10.5281/zenodo.24752791`
- **v1.0.0** — initial reproducibility release. Zenodo DOI: `10.5281/zenodo.24752031`
