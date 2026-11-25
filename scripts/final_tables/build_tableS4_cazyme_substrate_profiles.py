#!/usr/bin/env python3
import os

import csv
from pathlib import Path


# ============================================================
# PATHS
# ============================================================

PROJECT = Path(os.environ.get("POULTRY_PROJECT", "/data/poultry_metagenome"))

MATRIX = (
    PROJECT /
    "results/final_thesis/source_data/nutritional_ecology/"
    "nutritional_ecology_six_farm_matrix.tsv"
)

COMPARISON = (
    PROJECT /
    "results/final_thesis/source_data/nutritional_ecology/"
    "nutritional_ecology_group_comparison.tsv"
)

SOURCE_OUT = (
    PROJECT /
    "results/final_thesis/source_data/functional/"
    "TableS4_CAZyme_substrate_profiles_source_FINAL.tsv"
)

TABLE_OUT = (
    PROJECT /
    "results/final_thesis/supplementary_tables/"
    "TableS4_CAZyme_substrate_profiles_FINAL.tsv"
)


SAMPLES = [
    "GHJTC01A",
    "GHJTC02A",
    "GHJTC03A",
    "GHJTF01A",
    "GHJTF02A",
    "GHJTF03A",
]


FEATURES = [

    (
        "Plant_HC_per1000",
        "Plant-polysaccharide CAZyme composite (high-confidence)",
        "Composite"
    ),

    (
        "Plant_3tool_per1000",
        "Plant-polysaccharide CAZyme composite (strict three-tool)",
        "Composite"
    ),

    (
        "Beta_mannan_per1000",
        "β-mannan degradation potential",
        "Plant substrate"
    ),

    (
        "Cellulose_per1000",
        "Cellulose degradation potential",
        "Plant substrate"
    ),

    (
        "Xyloglucan_per1000",
        "Xyloglucan degradation potential",
        "Plant substrate"
    ),

    (
        "Pectin_per1000",
        "Pectin degradation potential",
        "Plant substrate"
    ),

    (
        "Xylan_per1000",
        "Xylan degradation potential",
        "Plant substrate"
    ),

    (
        "Host_glycan_per1000",
        "Host-glycan degradation potential",
        "Host-associated substrate"
    ),

    (
        "Alpha_glucan_per1000",
        "α-glucan degradation potential",
        "Glucan substrate"
    ),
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

    if value == "Commercial_gt_FR":
        return "Commercial > free-range"

    if value == "FR_gt_Commercial":
        return "Free-range > commercial"

    return "Overlap"


# ============================================================
# READ FINALIZED INPUTS
# ============================================================

matrix_rows = read_tsv(
    MATRIX
)

comparison_rows = read_tsv(
    COMPARISON
)


matrix = {
    row["Sample"]: row
    for row in matrix_rows
}

comparison = {
    row["Feature"]: row
    for row in comparison_rows
}


# ============================================================
# VALIDATE
# ============================================================

for sample in SAMPLES:

    if sample not in matrix:

        raise RuntimeError(
            f"{sample} missing from nutritional ecology matrix"
        )


for feature, _, _ in FEATURES:

    if feature not in comparison:

        raise RuntimeError(
            f"{feature} missing from group comparison table"
        )


# ============================================================
# BUILD SOURCE TABLE
# ============================================================

source_rows = []


for feature, label, category in FEATURES:

    comp = comparison[
        feature
    ]

    row = {

        "Feature":
            feature,

        "Category":
            category,

        "Description":
            label,
    }


    for sample in SAMPLES:

        row[
            sample
        ] = float(
            matrix[sample][feature]
        )


    row.update({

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
            float(
                comp[
                    "Cliffs_delta_C_vs_FR"
                ]
            ),

        "Exact_two_sided_P":
            float(
                comp[
                    "Exact_two_sided_P"
                ]
            ),

        "Direction":
            comp[
                "Direction"
            ],

        "Complete_ordering":
            comp[
                "Complete_ordering"
            ],
    })


    source_rows.append(
        row
    )


# ============================================================
# WRITE FROZEN SOURCE TABLE
# ============================================================

source_fields = [
    "Feature",
    "Category",
    "Description",
    *SAMPLES,
    "Commercial_mean",
    "Free_range_mean",
    "Difference_C_minus_FR",
    "Cliffs_delta_C_vs_FR",
    "Exact_two_sided_P",
    "Direction",
    "Complete_ordering",
]


SOURCE_OUT.parent.mkdir(
    parents=True,
    exist_ok=True
)


with open(
    SOURCE_OUT,
    "w",
    newline=""
) as f:

    writer = csv.DictWriter(
        f,
        fieldnames=source_fields,
        delimiter="\t"
    )

    writer.writeheader()

    writer.writerows(
        source_rows
    )


# ============================================================
# POLISHED SUPPLEMENTARY TABLE
# ============================================================

table_fields = [
    "CAZyme substrate category",
    "GHJTC01A",
    "GHJTC02A",
    "GHJTC03A",
    "GHJTF01A",
    "GHJTF02A",
    "GHJTF03A",
    "Commercial mean",
    "Free-range mean",
    "Cliff's delta",
    "Exact P",
    "Farm-level ordering",
]


with open(
    TABLE_OUT,
    "w",
    newline=""
) as f:

    writer = csv.DictWriter(
        f,
        fieldnames=table_fields,
        delimiter="\t"
    )

    writer.writeheader()


    for row in source_rows:

        writer.writerow({

            "CAZyme substrate category":
                row[
                    "Description"
                ],

            "GHJTC01A":
                f"{row['GHJTC01A']:.3f}",

            "GHJTC02A":
                f"{row['GHJTC02A']:.3f}",

            "GHJTC03A":
                f"{row['GHJTC03A']:.3f}",

            "GHJTF01A":
                f"{row['GHJTF01A']:.3f}",

            "GHJTF02A":
                f"{row['GHJTF02A']:.3f}",

            "GHJTF03A":
                f"{row['GHJTF03A']:.3f}",

            "Commercial mean":
                f"{row['Commercial_mean']:.3f}",

            "Free-range mean":
                f"{row['Free_range_mean']:.3f}",

            "Cliff's delta":
                f"{row['Cliffs_delta_C_vs_FR']:+.2f}",

            "Exact P":
                f"{row['Exact_two_sided_P']:.2f}",

            "Farm-level ordering":
                ordering_label(
                    row[
                        "Complete_ordering"
                    ]
                ),
        })


# ============================================================
# CONSOLE SUMMARY
# ============================================================

print(
    "===== TABLE S4 COMPLETE ====="
)

print()

print(
    "Feature\tC_mean\tFR_mean\tDelta\tP\tOrdering"
)

for row in source_rows:

    print(
        f"{row['Description']}\t"
        f"{row['Commercial_mean']:.3f}\t"
        f"{row['Free_range_mean']:.3f}\t"
        f"{row['Cliffs_delta_C_vs_FR']:+.2f}\t"
        f"{row['Exact_two_sided_P']:.2f}\t"
        f"{row['Complete_ordering']}"
    )


print()

print(
    "Frozen source:"
)

print(
    SOURCE_OUT
)

print()

print(
    "Final supplementary table:"
)

print(
    TABLE_OUT
)
