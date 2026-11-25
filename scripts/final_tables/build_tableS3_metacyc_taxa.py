#!/usr/bin/env python3

import csv
import shutil
from pathlib import Path
import os

PROJECT = Path(os.environ.get("POULTRY_PROJECT", "/data/poultry_metagenome"))

INPUT = (
    PROJECT /
    "results/final_thesis/tables/"
    "Table_Sx_top20_MetaCyc_pathways_top_classified_taxa_FINAL.tsv"
)

SOURCE_OUT = (
    PROJECT /
    "results/final_thesis/source_data/functional/"
    "TableS3_top20_MetaCyc_taxonomic_contributors_source_FINAL.tsv"
)

TABLE_OUT = (
    PROJECT /
    "results/final_thesis/supplementary_tables/"
    "TableS3_top20_MetaCyc_taxonomic_contributors_FINAL.tsv"
)


# ============================================================
# FREEZE ORIGINAL AS SOURCE
# ============================================================

shutil.copyfile(
    INPUT,
    SOURCE_OUT
)


# ============================================================
# READ EXISTING VALIDATED TABLE
# ============================================================

with open(
    INPUT,
    newline=""
) as f:

    rows = list(
        csv.DictReader(
            f,
            delimiter="\t"
        )
    )


if len(rows) != 20:
    raise RuntimeError(
        f"Expected 20 pathways, found {len(rows)}"
    )


# ============================================================
# POLISHED TABLE
# ============================================================

fields = [
    "Rank",
    "MetaCyc pathway",
    "Pathway description",
    "Overall mean (CPM)",
    "Commercial mean (CPM)",
    "Free-range mean (CPM)",
    "Contributing taxa (n)",
    "Classified taxa (n)",
    "Unclassified overall (%)",
    "Unclassified commercial (%)",
    "Unclassified free-range (%)",
    "Top 5 classified taxa overall",
    "Top 5 classified taxa commercial",
    "Top 5 classified taxa free-range",
]


with open(
    TABLE_OUT,
    "w",
    newline=""
) as f:

    writer = csv.DictWriter(
        f,
        fieldnames=fields,
        delimiter="\t"
    )

    writer.writeheader()

    for row in rows:

        writer.writerow({

            "Rank":
                row["Rank"],

            "MetaCyc pathway":
                row["Pathway_ID"],

            "Pathway description":
                row["Pathway_description"],

            "Overall mean (CPM)":
                row["Mean_all_characterized_CPM"],

            "Commercial mean (CPM)":
                row["Commercial_mean_characterized_CPM"],

            "Free-range mean (CPM)":
                row["Free_range_mean_characterized_CPM"],

            "Contributing taxa (n)":
                row["Number_of_contributing_taxa"],

            "Classified taxa (n)":
                row["Number_of_classified_taxa"],

            "Unclassified overall (%)":
                row["Unclassified_overall_percent"],

            "Unclassified commercial (%)":
                row["Unclassified_commercial_percent"],

            "Unclassified free-range (%)":
                row["Unclassified_free_range_percent"],

            "Top 5 classified taxa overall":
                row["Top_5_classified_taxa_overall"],

            "Top 5 classified taxa commercial":
                row["Top_5_classified_taxa_commercial"],

            "Top 5 classified taxa free-range":
                row["Top_5_classified_taxa_free_range"],
        })


print("===== TABLE S3 COMPLETE =====")
print()
print(f"Rows: {len(rows)}")
print()
print("Frozen source:")
print(SOURCE_OUT)
print()
print("Final supplementary table:")
print(TABLE_OUT)
