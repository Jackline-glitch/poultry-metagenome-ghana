#!/usr/bin/env python3

import csv
from collections import defaultdict
from pathlib import Path


# ============================================================
# PATHS
# ============================================================

PROJECT = Path("/data/poultry_metagenome")

SUMMARY_IN = (
    PROJECT /
    "results/final_thesis/tables/"
    "Table_Sx_top20_MetaCyc_pathways_top_contributing_taxa.tsv"
)

LONG_IN = (
    PROJECT /
    "results/final_thesis/source_data/functional_pathways/"
    "Table_Sx_top20_MetaCyc_pathway_taxon_contributions_long.tsv"
)

OUT = (
    PROJECT /
    "results/final_thesis/tables/"
    "Table_Sx_top20_MetaCyc_pathways_top_classified_taxa.tsv"
)


# ============================================================
# LOAD ORIGINAL SUMMARY
# ============================================================

summary = {}

with open(
    SUMMARY_IN,
    newline=""
) as f:

    reader = csv.DictReader(
        f,
        delimiter="\t"
    )

    for row in reader:

        summary[
            row["Pathway_ID"]
        ] = row


# ============================================================
# LOAD LONG-FORM TAXON CONTRIBUTIONS
# ============================================================

taxa = defaultdict(list)

with open(
    LONG_IN,
    newline=""
) as f:

    reader = csv.DictReader(
        f,
        delimiter="\t"
    )

    for row in reader:

        taxa[
            row["Pathway_ID"]
        ].append({
            "Taxon":
                row["Taxon"],

            "Overall_percent":
                float(
                    row[
                        "Overall_contribution_percent"
                    ]
                ),

            "Commercial_percent":
                float(
                    row[
                        "Commercial_contribution_percent"
                    ]
                ),

            "Free_range_percent":
                float(
                    row[
                        "Free_range_contribution_percent"
                    ]
                ),
        })


# ============================================================
# HELPERS
# ============================================================

def is_unclassified(name):

    x = (
        name
        .strip()
        .lower()
    )

    return x in {
        "unclassified",
        "unknown",
        "unassigned",
        "na",
    }


def unclassified_percent(
    rows,
    field
):

    return sum(
        row[field]
        for row in rows
        if is_unclassified(
            row["Taxon"]
        )
    )


def top_classified(
    rows,
    field,
    top_n=5
):

    classified = [
        row
        for row in rows
        if not is_unclassified(
            row["Taxon"]
        )
        and
        row[field] > 0
    ]

    classified.sort(
        key=lambda x: x[field],
        reverse=True
    )

    return classified[:top_n]


def format_taxa(
    rows,
    field
):

    if not rows:
        return "NA"

    return "; ".join(
        (
            f"{row['Taxon']} "
            f"({row[field]:.1f}%)"
        )
        for row in rows
    )


# ============================================================
# BUILD REFINED TABLE
# ============================================================

output_rows = []

sorted_pathways = sorted(
    summary.values(),
    key=lambda x: int(
        x["Rank"]
    )
)


for original in sorted_pathways:

    pid = original[
        "Pathway_ID"
    ]

    rows = taxa[
        pid
    ]


    overall_unclassified = (
        unclassified_percent(
            rows,
            "Overall_percent"
        )
    )

    commercial_unclassified = (
        unclassified_percent(
            rows,
            "Commercial_percent"
        )
    )

    free_unclassified = (
        unclassified_percent(
            rows,
            "Free_range_percent"
        )
    )


    overall_top = top_classified(
        rows,
        "Overall_percent"
    )

    commercial_top = top_classified(
        rows,
        "Commercial_percent"
    )

    free_top = top_classified(
        rows,
        "Free_range_percent"
    )


    classified_count = len([
        row
        for row in rows
        if not is_unclassified(
            row["Taxon"]
        )
    ])


    output_rows.append({

        "Rank":
            original["Rank"],

        "Pathway_ID":
            pid,

        "Pathway_description":
            original[
                "Pathway_description"
            ],

        "Mean_all_characterized_CPM":
            float(
                original[
                    "Mean_all_characterized_CPM"
                ]
            ),

        "Commercial_mean_characterized_CPM":
            float(
                original[
                    "Commercial_mean_characterized_CPM"
                ]
            ),

        "Free_range_mean_characterized_CPM":
            float(
                original[
                    "Free_range_mean_characterized_CPM"
                ]
            ),

        "Number_of_contributing_taxa":
            int(
                original[
                    "Number_of_contributing_taxa"
                ]
            ),

        "Number_of_classified_taxa":
            classified_count,

        "Unclassified_overall_percent":
            overall_unclassified,

        "Unclassified_commercial_percent":
            commercial_unclassified,

        "Unclassified_free_range_percent":
            free_unclassified,

        "Top_5_classified_taxa_overall":
            format_taxa(
                overall_top,
                "Overall_percent"
            ),

        "Top_5_classified_taxa_commercial":
            format_taxa(
                commercial_top,
                "Commercial_percent"
            ),

        "Top_5_classified_taxa_free_range":
            format_taxa(
                free_top,
                "Free_range_percent"
            ),
    })


# ============================================================
# WRITE OUTPUT
# ============================================================

fields = [

    "Rank",
    "Pathway_ID",
    "Pathway_description",

    "Mean_all_characterized_CPM",

    "Commercial_mean_characterized_CPM",
    "Free_range_mean_characterized_CPM",

    "Number_of_contributing_taxa",
    "Number_of_classified_taxa",

    "Unclassified_overall_percent",
    "Unclassified_commercial_percent",
    "Unclassified_free_range_percent",

    "Top_5_classified_taxa_overall",
    "Top_5_classified_taxa_commercial",
    "Top_5_classified_taxa_free_range",
]


with open(
    OUT,
    "w",
    newline=""
) as f:

    writer = csv.DictWriter(
        f,
        fieldnames=fields,
        delimiter="\t"
    )

    writer.writeheader()

    writer.writerows(
        output_rows
    )


# ============================================================
# CONSOLE PREVIEW
# ============================================================

print(
    "===== REFINED TABLE SX COMPLETE ====="
)

print()

for row in output_rows:

    print(
        f"{int(row['Rank']):2d}. "
        f"{row['Pathway_ID']:<25s} "
        f"unclassified: "
        f"{row['Unclassified_overall_percent']:.1f}%"
    )

    print(
        "    Overall classified:   ",
        row[
            "Top_5_classified_taxa_overall"
        ]
    )

    print(
        "    Commercial classified:",
        row[
            "Top_5_classified_taxa_commercial"
        ]
    )

    print(
        "    Free-range classified:",
        row[
            "Top_5_classified_taxa_free_range"
        ]
    )

    print()


print(
    "Output:"
)

print(
    OUT
)
