#!/usr/bin/env python3
import os

import csv
import shutil
from pathlib import Path


# ============================================================
# PATHS
# ============================================================

PROJECT = Path(os.environ.get("POULTRY_PROJECT", "/data/poultry_metagenome"))

PREVALENCE = (
    PROJECT /
    "results/virulome/analysis/"
    "VFDB_gene_prevalence.tsv"
)

PRESENCE = (
    PROJECT /
    "results/virulome/analysis/"
    "VFDB_gene_presence_absence_matrix.tsv"
)

CATEGORY_COUNTS = (
    PROJECT /
    "results/virulome/analysis/"
    "VFDB_category_gene_counts.tsv"
)

CATEGORY_COMPARISON = (
    PROJECT /
    "results/virulome/analysis/"
    "VFDB_category_group_comparison.tsv"
)

RICHNESS = (
    PROJECT /
    "results/virulome/analysis/"
    "VFDB_sample_gene_richness.tsv"
)


SOURCE_A = (
    PROJECT /
    "results/final_thesis/source_data/resistance_ecology/"
    "TableS6A_VFDB_gene_profiles_source_FINAL.tsv"
)

SOURCE_B = (
    PROJECT /
    "results/final_thesis/source_data/resistance_ecology/"
    "TableS6B_VFDB_category_profiles_source_FINAL.tsv"
)

SOURCE_RICHNESS = (
    PROJECT /
    "results/final_thesis/source_data/resistance_ecology/"
    "TableS6_VFDB_sample_richness_source_FINAL.tsv"
)


TABLE_A = (
    PROJECT /
    "results/final_thesis/supplementary_tables/"
    "TableS6A_VFDB_gene_profiles_FINAL.tsv"
)

TABLE_B = (
    PROJECT /
    "results/final_thesis/supplementary_tables/"
    "TableS6B_VFDB_category_profiles_FINAL.tsv"
)


SAMPLES = [
    "GHJTC01A",
    "GHJTC02A",
    "GHJTC03A",
    "GHJTF01A",
    "GHJTF02A",
    "GHJTF03A",
]

COMMERCIAL = [
    "GHJTC01A",
    "GHJTC02A",
    "GHJTC03A",
]

FREE_RANGE = [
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


def classification_label(value):

    mapping = {

        "Core_6_of_6":
            "Core (6/6 farms)",

        "Commercial_core_not_exclusive":
            "Commercial core, also present in free-range",

        "Free_range_core_not_exclusive":
            "Free-range core, also present in commercial",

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


def cliffs_delta(cvals, fvals):

    greater = 0
    lower = 0

    for c in cvals:
        for f in fvals:

            if c > f:
                greater += 1

            elif c < f:
                lower += 1

    return (
        greater - lower
    ) / 9.0


def ordering(cvals, fvals):

    if min(cvals) > max(fvals):
        return "Commercial > free-range"

    if min(fvals) > max(cvals):
        return "Free-range > commercial"

    return "Overlap"


# ============================================================
# READ INPUTS
# ============================================================

prevalence_rows = read_tsv(
    PREVALENCE
)

presence_rows = read_tsv(
    PRESENCE
)

category_rows = read_tsv(
    CATEGORY_COUNTS
)

comparison_rows = read_tsv(
    CATEGORY_COMPARISON
)

richness_rows = read_tsv(
    RICHNESS
)


# ============================================================
# VALIDATE GENE COUNTS
# ============================================================

if len(prevalence_rows) != 108:

    raise RuntimeError(
        f"Expected 108 VFDB genes, "
        f"found {len(prevalence_rows)}"
    )


presence = {
    row["Gene"]: row
    for row in presence_rows
}

comparison = {
    row["Category"]: row
    for row in comparison_rows
}


for row in prevalence_rows:

    if row["Gene"] not in presence:

        raise RuntimeError(
            f"{row['Gene']} missing from presence/absence matrix"
        )


# ============================================================
# FREEZE SAMPLE RICHNESS SOURCE
# ============================================================

shutil.copyfile(
    RICHNESS,
    SOURCE_RICHNESS
)


# ============================================================
# TABLE S6A
# Complete gene-level VFDB profile
# ============================================================

gene_rows = []


for row in prevalence_rows:

    gene = row["Gene"]

    p = presence[
        gene
    ]

    gene_rows.append({

        "Gene":
            gene,

        "Virulence_factor":
            row["Virulence_factor"],

        "VF_ID":
            row["VF_ID"],

        "Category":
            row["Category"],

        "VFC_ID":
            row["VFC_ID"],

        **{
            sample:
                int(
                    float(
                        p[sample]
                    )
                )
            for sample in SAMPLES
        },

        "Commercial_prevalence":
            int(
                row[
                    "Commercial_prevalence"
                ]
            ),

        "Free_range_prevalence":
            int(
                row[
                    "Free_range_prevalence"
                ]
            ),

        "Total_prevalence":
            int(
                row[
                    "Total_prevalence"
                ]
            ),

        "Classification":
            row[
                "Classification"
            ],
    })


# Sort:
# core / highly prevalent genes first,
# then category and gene name
gene_rows.sort(
    key=lambda x: (
        -x["Total_prevalence"],
        x["Category"],
        x["Gene"]
    )
)


source_a_fields = [
    "Gene",
    "Virulence_factor",
    "VF_ID",
    "Category",
    "VFC_ID",
    *SAMPLES,
    "Commercial_prevalence",
    "Free_range_prevalence",
    "Total_prevalence",
    "Classification",
]


with open(
    SOURCE_A,
    "w",
    newline=""
) as f:

    writer = csv.DictWriter(
        f,
        fieldnames=source_a_fields,
        delimiter="\t"
    )

    writer.writeheader()

    writer.writerows(
        gene_rows
    )


table_a_fields = [
    "Gene",
    "Virulence factor",
    "VF ID",
    "Functional category",
    "GHJTC01A",
    "GHJTC02A",
    "GHJTC03A",
    "GHJTF01A",
    "GHJTF02A",
    "GHJTF03A",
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
        fieldnames=table_a_fields,
        delimiter="\t"
    )

    writer.writeheader()

    for row in gene_rows:

        writer.writerow({

            "Gene":
                row["Gene"],

            "Virulence factor":
                row["Virulence_factor"],

            "VF ID":
                row["VF_ID"],

            "Functional category":
                row["Category"],

            "GHJTC01A":
                row["GHJTC01A"],

            "GHJTC02A":
                row["GHJTC02A"],

            "GHJTC03A":
                row["GHJTC03A"],

            "GHJTF01A":
                row["GHJTF01A"],

            "GHJTF02A":
                row["GHJTF02A"],

            "GHJTF03A":
                row["GHJTF03A"],

            "Commercial prevalence":
                f"{row['Commercial_prevalence']}/3",

            "Free-range prevalence":
                f"{row['Free_range_prevalence']}/3",

            "Overall prevalence":
                f"{row['Total_prevalence']}/6",

            "Distribution category":
                classification_label(
                    row["Classification"]
                ),
        })


# ============================================================
# TABLE S6B
# Functional category profiles
# ============================================================

category_out = []


for row in category_rows:

    category = row[
        "Category"
    ]

    if category not in comparison:

        raise RuntimeError(
            f"{category} missing from category comparison"
        )

    comp = comparison[
        category
    ]

    cvals = [
        float(
            row[sample]
        )
        for sample in COMMERCIAL
    ]

    fvals = [
        float(
            row[sample]
        )
        for sample in FREE_RANGE
    ]

    delta = cliffs_delta(
        cvals,
        fvals
    )

    category_out.append({

        "Category":
            category,

        **{
            sample:
                int(
                    float(
                        row[sample]
                    )
                )
            for sample in SAMPLES
        },

        "Commercial_mean":
            float(
                comp[
                    "Commercial_mean"
                ]
            ),

        "Free_range_mean":
            float(
                comp[
                    "Free_range_mean"
                ]
            ),

        "Difference_C_minus_FR":
            float(
                comp[
                    "Difference_C_minus_FR"
                ]
            ),

        "Cliffs_delta_C_vs_FR":
            delta,

        "Exact_P":
            float(
                comp[
                    "Exact_P"
                ]
            ),

        "Ordering":
            ordering(
                cvals,
                fvals
            ),
    })


source_b_fields = [
    "Category",
    *SAMPLES,
    "Commercial_mean",
    "Free_range_mean",
    "Difference_C_minus_FR",
    "Cliffs_delta_C_vs_FR",
    "Exact_P",
    "Ordering",
]


with open(
    SOURCE_B,
    "w",
    newline=""
) as f:

    writer = csv.DictWriter(
        f,
        fieldnames=source_b_fields,
        delimiter="\t"
    )

    writer.writeheader()

    writer.writerows(
        category_out
    )


table_b_fields = [
    "Virulence category",
    "GHJTC01A",
    "GHJTC02A",
    "GHJTC03A",
    "GHJTF01A",
    "GHJTF02A",
    "GHJTF03A",
    "Commercial mean",
    "Free-range mean",
    "Difference C-FR",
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
        fieldnames=table_b_fields,
        delimiter="\t"
    )

    writer.writeheader()

    for row in category_out:

        writer.writerow({

            "Virulence category":
                row["Category"],

            "GHJTC01A":
                row["GHJTC01A"],

            "GHJTC02A":
                row["GHJTC02A"],

            "GHJTC03A":
                row["GHJTC03A"],

            "GHJTF01A":
                row["GHJTF01A"],

            "GHJTF02A":
                row["GHJTF02A"],

            "GHJTF03A":
                row["GHJTF03A"],

            "Commercial mean":
                f"{row['Commercial_mean']:.2f}",

            "Free-range mean":
                f"{row['Free_range_mean']:.2f}",

            "Difference C-FR":
                f"{row['Difference_C_minus_FR']:+.2f}",

            "Cliff's delta":
                f"{row['Cliffs_delta_C_vs_FR']:+.2f}",

            "Exact P":
                f"{row['Exact_P']:.2f}",

            "Farm-level ordering":
                row["Ordering"],
        })


# ============================================================
# SUMMARY CHECKS
# ============================================================

core = [
    row
    for row in gene_rows
    if row["Total_prevalence"] == 6
]

commercial_exclusive = [
    row
    for row in gene_rows
    if (
        row["Commercial_prevalence"] == 3
        and
        row["Free_range_prevalence"] == 0
    )
]

free_exclusive = [
    row
    for row in gene_rows
    if (
        row["Commercial_prevalence"] == 0
        and
        row["Free_range_prevalence"] == 3
    )
]


print(
    "===== TABLE S6 COMPLETE ====="
)

print()

print(
    f"VFDB genes: {len(gene_rows)}"
)

print(
    f"Core genes present in all 6 farms: "
    f"{len(core)}"
)

print(
    f"Commercial-exclusive genes present in 3/3 farms: "
    f"{len(commercial_exclusive)}"
)

print(
    f"Free-range-exclusive genes present in 3/3 farms: "
    f"{len(free_exclusive)}"
)

print()

print(
    "Sample-level VFDB richness:"
)

for row in richness_rows:

    print(
        f"{row['Sample']}\t"
        f"{row['Group']}\t"
        f"{row['VFDB_gene_richness']}"
    )


print()

print(
    "Category\tC_mean\tFR_mean\tDelta\tP\tOrdering"
)

for row in category_out:

    print(
        f"{row['Category']}\t"
        f"{row['Commercial_mean']:.2f}\t"
        f"{row['Free_range_mean']:.2f}\t"
        f"{row['Cliffs_delta_C_vs_FR']:+.2f}\t"
        f"{row['Exact_P']:.2f}\t"
        f"{row['Ordering']}"
    )


print()

print("Final tables:")
print(TABLE_A)
print(TABLE_B)
