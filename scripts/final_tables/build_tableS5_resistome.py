#!/usr/bin/env python3
import os

import csv
import math
import shutil
from pathlib import Path


# ============================================================
# PATHS
# ============================================================

PROJECT = Path(os.environ.get("POULTRY_PROJECT", "/data/poultry_metagenome"))

RESFINDER_PREVALENCE = (
    PROJECT /
    "results/resistome/analysis/"
    "ResFinder_gene_prevalence.tsv"
)

KMA_EFFECTS = (
    PROJECT /
    "results/resistome/analysis/"
    "KMA_ResFinder_ARG_abundance_effects.tsv"
)

KMA_CLASSES = (
    PROJECT /
    "results/resistome/analysis/"
    "KMA_ResFinder_resistance_class_effects.tsv"
)


SOURCE_A = (
    PROJECT /
    "results/final_thesis/source_data/resistance_ecology/"
    "TableS5A_ResFinder_acquired_ARG_repertoire_source_FINAL.tsv"
)

SOURCE_B = (
    PROJECT /
    "results/final_thesis/source_data/resistance_ecology/"
    "TableS5B_KMA_ARG_abundance_source_FINAL.tsv"
)

SOURCE_C = (
    PROJECT /
    "results/final_thesis/source_data/resistance_ecology/"
    "TableS5C_resistance_class_burden_source_FINAL.tsv"
)


TABLE_A = (
    PROJECT /
    "results/final_thesis/supplementary_tables/"
    "TableS5A_ResFinder_acquired_ARG_repertoire_FINAL.tsv"
)

TABLE_B = (
    PROJECT /
    "results/final_thesis/supplementary_tables/"
    "TableS5B_KMA_ARG_abundance_FINAL.tsv"
)

TABLE_C = (
    PROJECT /
    "results/final_thesis/supplementary_tables/"
    "TableS5C_resistance_class_burden_FINAL.tsv"
)


SAMPLES = [
    "GHJTC01A",
    "GHJTC02A",
    "GHJTC03A",
    "GHJTF01A",
    "GHJTF02A",
    "GHJTF03A",
]


# ============================================================
# HELPERS
# ============================================================

def read_tsv(path):

    with open(
        path,
        newline=""
    ) as f:

        return list(
            csv.DictReader(
                f,
                delimiter="\t"
            )
        )


def ordering_label(value):

    if value in {
        "Commercial_complete_order",
        "Commercial_gt_FR"
    }:
        return "Commercial > free-range"

    if value in {
        "Free_range_complete_order",
        "FR_gt_Commercial"
    }:
        return "Free-range > commercial"

    return "Overlap"


def category_label(value):

    mapping = {

        "Core_6_of_6":
            "Core (6/6 farms)",

        "Commercial_exclusive_3_of_3":
            "Commercial-exclusive (3/3)",

        "Free_range_exclusive_3_of_3":
            "Free-range-exclusive (3/3)",

        "Commercial_core_not_exclusive":
            "Commercial core, also detected in free-range",

        "Free_range_core_not_exclusive":
            "Free-range core, also detected in commercial",

        "Shared_prevalent":
            "Shared prevalent",

        "Singleton":
            "Singleton",

        "Other":
            "Other",
    }

    return mapping.get(
        value,
        value.replace("_", " ")
    )


def format_fold(value):

    text = str(value).strip()

    if text.lower() in {
        "inf",
        "infinity"
    }:
        return "∞"

    try:
        value = float(text)

        if math.isinf(value):
            return "∞"

        return f"{value:.2f}"

    except ValueError:
        return text


# ============================================================
# TABLE S5A
# Assembly-based ResFinder acquired ARG repertoire
# ============================================================

resfinder = read_tsv(
    RESFINDER_PREVALENCE
)

if len(resfinder) != 119:

    print(
        f"NOTICE: expected 119 genes, "
        f"found {len(resfinder)}"
    )


# Freeze exact source
shutil.copyfile(
    RESFINDER_PREVALENCE,
    SOURCE_A
)


fields_a = [
    "Gene",
    "Resistance phenotype(s)",
    "GHJTC01A detections",
    "GHJTC02A detections",
    "GHJTC03A detections",
    "GHJTF01A detections",
    "GHJTF02A detections",
    "GHJTF03A detections",
    "Commercial prevalence",
    "Free-range prevalence",
    "Overall prevalence",
    "Distribution category",
]


with open(
    TABLE_A,
    "w",
    newline=""
) as f:

    writer = csv.DictWriter(
        f,
        fieldnames=fields_a,
        delimiter="\t"
    )

    writer.writeheader()

    for row in resfinder:

        writer.writerow({

            "Gene":
                row["Gene"],

            "Resistance phenotype(s)":
                row["Resistance"],

            "GHJTC01A detections":
                row["GHJTC01A"],

            "GHJTC02A detections":
                row["GHJTC02A"],

            "GHJTC03A detections":
                row["GHJTC03A"],

            "GHJTF01A detections":
                row["GHJTF01A"],

            "GHJTF02A detections":
                row["GHJTF02A"],

            "GHJTF03A detections":
                row["GHJTF03A"],

            "Commercial prevalence":
                f"{row['Commercial_prevalence']}/3",

            "Free-range prevalence":
                f"{row['Free_range_prevalence']}/3",

            "Overall prevalence":
                f"{row['Total_prevalence']}/6",

            "Distribution category":
                category_label(
                    row["Category"]
                ),
        })


# ============================================================
# TABLE S5B
# Read-level KMA ARG abundance
# ============================================================

kma = read_tsv(
    KMA_EFFECTS
)

if len(kma) != 145:

    print(
        f"NOTICE: expected 145 KMA ARG targets, "
        f"found {len(kma)}"
    )


shutil.copyfile(
    KMA_EFFECTS,
    SOURCE_B
)


fields_b = [
    "Gene",
    "GHJTC01A",
    "GHJTC02A",
    "GHJTC03A",
    "GHJTF01A",
    "GHJTF02A",
    "GHJTF03A",
    "Commercial prevalence",
    "Free-range prevalence",
    "Commercial mean",
    "Free-range mean",
    "Commercial median",
    "Free-range median",
    "Mean difference C-FR",
    "C/FR fold",
    "Cliff's delta",
    "Exact P",
    "Farm-level ordering",
]


with open(
    TABLE_B,
    "w",
    newline=""
) as f:

    writer = csv.DictWriter(
        f,
        fieldnames=fields_b,
        delimiter="\t"
    )

    writer.writeheader()

    for row in kma:

        writer.writerow({

            "Gene":
                row["Gene"],

            "GHJTC01A":
                f"{float(row['GHJTC01A']):.4f}",

            "GHJTC02A":
                f"{float(row['GHJTC02A']):.4f}",

            "GHJTC03A":
                f"{float(row['GHJTC03A']):.4f}",

            "GHJTF01A":
                f"{float(row['GHJTF01A']):.4f}",

            "GHJTF02A":
                f"{float(row['GHJTF02A']):.4f}",

            "GHJTF03A":
                f"{float(row['GHJTF03A']):.4f}",

            "Commercial prevalence":
                f"{row['Commercial_prevalence']}/3",

            "Free-range prevalence":
                f"{row['Free_range_prevalence']}/3",

            "Commercial mean":
                f"{float(row['Commercial_mean']):.4f}",

            "Free-range mean":
                f"{float(row['Free_range_mean']):.4f}",

            "Commercial median":
                f"{float(row['Commercial_median']):.4f}",

            "Free-range median":
                f"{float(row['Free_range_median']):.4f}",

            "Mean difference C-FR":
                f"{float(row['Mean_difference_C_minus_FR']):+.4f}",

            "C/FR fold":
                format_fold(
                    row["Commercial_to_FR_fold"]
                ),

            "Cliff's delta":
                f"{float(row['Cliffs_delta']):+.2f}",

            "Exact P":
                f"{float(row['Exact_permutation_P']):.2f}",

            "Farm-level ordering":
                ordering_label(
                    row["Ordering"]
                ),
        })


# ============================================================
# TABLE S5C
# Resistance-class burden
# ============================================================

classes = read_tsv(
    KMA_CLASSES
)

shutil.copyfile(
    KMA_CLASSES,
    SOURCE_C
)


fields_c = [
    "Resistance class",
    "GHJTC01A",
    "GHJTC02A",
    "GHJTC03A",
    "GHJTF01A",
    "GHJTF02A",
    "GHJTF03A",
    "Commercial mean",
    "Free-range mean",
    "Difference C-FR",
    "C/FR fold",
    "Cliff's delta",
    "Exact P",
    "Farm-level ordering",
]


with open(
    TABLE_C,
    "w",
    newline=""
) as f:

    writer = csv.DictWriter(
        f,
        fieldnames=fields_c,
        delimiter="\t"
    )

    writer.writeheader()

    for row in classes:

        writer.writerow({

            "Resistance class":
                row["Resistance_class"],

            "GHJTC01A":
                f"{float(row['GHJTC01A']):.3f}",

            "GHJTC02A":
                f"{float(row['GHJTC02A']):.3f}",

            "GHJTC03A":
                f"{float(row['GHJTC03A']):.3f}",

            "GHJTF01A":
                f"{float(row['GHJTF01A']):.3f}",

            "GHJTF02A":
                f"{float(row['GHJTF02A']):.3f}",

            "GHJTF03A":
                f"{float(row['GHJTF03A']):.3f}",

            "Commercial mean":
                f"{float(row['Commercial_mean']):.3f}",

            "Free-range mean":
                f"{float(row['Free_range_mean']):.3f}",

            "Difference C-FR":
                f"{float(row['Difference_C_minus_FR']):+.3f}",

            "C/FR fold":
                format_fold(
                    row["Fold_C_over_FR"]
                ),

            "Cliff's delta":
                f"{float(row['Cliffs_delta']):+.2f}",

            "Exact P":
                f"{float(row['Exact_P']):.2f}",

            "Farm-level ordering":
                ordering_label(
                    row["Ordering"]
                ),
        })


# ============================================================
# SUMMARIES
# ============================================================

core = [
    x
    for x in resfinder
    if x["Category"] == "Core_6_of_6"
]

commercial_exclusive = [
    x
    for x in resfinder
    if x["Category"]
    == "Commercial_exclusive_3_of_3"
]

free_exclusive = [
    x
    for x in resfinder
    if x["Category"]
    == "Free_range_exclusive_3_of_3"
]

kma_complete_commercial = [
    x
    for x in kma
    if x["Ordering"]
    == "Commercial_complete_order"
]

kma_complete_free = [
    x
    for x in kma
    if x["Ordering"]
    == "Free_range_complete_order"
]


print(
    "===== TABLE S5 COMPLETE ====="
)

print()

print(
    f"S5A assembly-based ARG genes: "
    f"{len(resfinder)}"
)

print(
    "Core 6/6 genes: "
    + ", ".join(
        x["Gene"]
        for x in core
    )
)

print(
    "Commercial-exclusive 3/3: "
    + (
        ", ".join(
            x["Gene"]
            for x in commercial_exclusive
        )
        or "None"
    )
)

print(
    "Free-range-exclusive 3/3: "
    + (
        ", ".join(
            x["Gene"]
            for x in free_exclusive
        )
        or "None"
    )
)

print()

print(
    f"S5B read-level KMA ARG targets: "
    f"{len(kma)}"
)

print(
    f"Complete commercial > free-range ordering: "
    f"{len(kma_complete_commercial)}"
)

print(
    f"Complete free-range > commercial ordering: "
    f"{len(kma_complete_free)}"
)

print()

print(
    f"S5C resistance classes: "
    f"{len(classes)}"
)

print()

print("Tables:")
print(TABLE_A)
print(TABLE_B)
print(TABLE_C)
