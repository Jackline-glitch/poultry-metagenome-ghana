#!/usr/bin/env bash
set -euo pipefail

export POULTRY_PROJECT="${POULTRY_PROJECT:-/data/poultry_metagenome}"
PYTHON="${PYTHON:-python}"

echo "======================================================"
echo "Poultry metagenome final-artifact reconstruction"
echo "Project directory: ${POULTRY_PROJECT}"
echo "======================================================"

if [[ ! -d "${POULTRY_PROJECT}" ]]; then
    echo "ERROR: project directory not found: ${POULTRY_PROJECT}" >&2
    echo "Set it with:"
    echo "export POULTRY_PROJECT=/path/to/poultry_metagenome"
    exit 1
fi

echo
echo "=== FINAL TABLES ==="

for script in \
    build_table1_sample_qc.py \
    build_table2_taxonomy_diversity.py \
    build_table3_functional_nutritional_ecology.py \
    build_table4_assembly_stats.py \
    build_table5_resistome_virulome_mobilome.py \
    build_table6_integrated_comparison.py \
    build_table7_mphA_locus.py \
    build_supplementary_taxonomy_tables.py \
    build_tableS2_metacyc_pathway_comparison.py \
    build_tableS3_metacyc_taxa.py \
    build_tableS4_cazyme_substrate_profiles.py \
    build_tableS5_resistome.py \
    build_tableS6_virulome.py \
    build_tableS7_mobilome.py \
    build_tableS8_ARG_MGE_context.py
do
    echo
    echo "Running ${script}"
    "${PYTHON}" "scripts/final_tables/${script}"
done

echo
echo "=== FINAL FIGURES ==="

for script in \
    plot_taxonomy.py \
    plot_functional_nutritional_ecology.py \
    plot_resistance_ecology.py \
    plot_ARG_MGE_linkage.py \
    plot_mphA_locus.py
do
    echo
    echo "Running ${script}"
    "${PYTHON}" "scripts/final_figures/${script}"
done

echo
echo "======================================================"
echo "Final-artifact reconstruction completed."
echo "======================================================"
