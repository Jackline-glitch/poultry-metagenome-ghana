#!/usr/bin/env python3

import csv
import re
from collections import defaultdict
from pathlib import Path


# ============================================================
# PATHS
# ============================================================

PROJECT = Path("/data/poultry_metagenome")

TOP20_FILE = (
    PROJECT /
    "results/final_thesis/source_data/functional_pathways/"
    "FigureS1_top20_shared_HUMAnN_MetaCyc_pathways_source.tsv"
)

STRATIFIED_FILE = (
    PROJECT /
    "results/functional/humann/split/pathabundance/"
    "humann_pathabundance_all_cpm_stratified.tsv"
)

OUTDIR = (
    PROJECT /
    "results/final_thesis/tables"
)

SOURCE_OUTDIR = (
    PROJECT /
    "results/final_thesis/source_data/functional_pathways"
)

OUTDIR.mkdir(
    parents=True,
    exist_ok=True
)

SOURCE_OUTDIR.mkdir(
    parents=True,
    exist_ok=True
)

SUMMARY_OUT = (
    OUTDIR /
    "Table_Sx_top20_MetaCyc_pathways_top_contributing_taxa.tsv"
)

LONG_OUT = (
    SOURCE_OUTDIR /
    "Table_Sx_top20_MetaCyc_pathway_taxon_contributions_long.tsv"
)

VALIDATION_OUT = (
    SOURCE_OUTDIR /
    "Table_Sx_top20_MetaCyc_taxon_validation.tsv"
)


# ============================================================
# STUDY DESIGN
# ============================================================

samples = [
    "GHJTC01A",
    "GHJTC02A",
    "GHJTC03A",
    "GHJTF01A",
    "GHJTF02A",
    "GHJTF03A",
]

commercial = samples[:3]
free_range = samples[3:]

sample_cols = {
    s: f"{s}_Abundance-CPM"
    for s in samples
}


# ============================================================
# HELPERS
# ============================================================

def pathway_id(text):
    """
    Extract MetaCyc ID from:
    PWY0-1586: description
    or
    PWY0-1586
    """
    return (
        text
        .split(":", 1)[0]
        .strip()
    )


def pathway_description(text):

    if ":" not in text:
        return ""

    return (
        text
        .split(":", 1)[1]
        .strip()
    )


def clean_taxon(taxon):
    """
    Convert HUMAnN/MetaPhlAn taxon strings such as:
    g__Escherichia.s__Escherichia_coli
    into:
    Escherichia coli

    More unusual labels are retained rather than discarded.
    """

    taxon = taxon.strip()

    if not taxon:
        return "Unclassified"


    species_match = re.search(
        r"s__([^|]+)",
        taxon
    )

    if species_match:

        species = (
            species_match
            .group(1)
            .replace("_", " ")
        )

        return species


    genus_match = re.search(
        r"g__([^.|]+)",
        taxon
    )

    if genus_match:

        return (
            genus_match
            .group(1)
            .replace("_", " ")
        )


    return (
        taxon
        .replace("g__", "")
        .replace("s__", "")
        .replace("_", " ")
    )


def summarize_top_taxa(
    taxon_data,
    target_samples,
    top_n=5
):
    """
    Returns:
    [(taxon, total, percent), ...]
    """

    totals = []

    grand_total = 0.0

    for taxon, values in taxon_data.items():

        total = sum(
            values[s]
            for s in target_samples
        )

        grand_total += total

        if total > 0:

            totals.append(
                [
                    taxon,
                    total,
                    0.0
                ]
            )


    totals.sort(
        key=lambda x: x[1],
        reverse=True
    )


    if grand_total > 0:

        for item in totals:

            item[2] = (
                item[1]
                /
                grand_total
                *
                100.0
            )


    return (
        totals[:top_n],
        grand_total
    )


def format_taxa(items):

    if not items:
        return "NA"

    return "; ".join(
        f"{taxon} ({percent:.1f}%)"
        for taxon, total, percent
        in items
    )


# ============================================================
# LOAD TOP-20 PATHWAYS
# ============================================================

top20 = []

with open(
    TOP20_FILE,
    newline=""
) as f:

    reader = csv.DictReader(
        f,
        delimiter="\t"
    )

    for row in reader:

        full_pathway = (
            row["Pathway"]
            .strip()
        )

        pid = pathway_id(
            full_pathway
        )

        top20.append({
            "Rank":
                int(row["Rank"]),

            "Pathway_ID":
                pid,

            "Pathway":
                full_pathway,

            "Description":
                pathway_description(
                    full_pathway
                ),

            "Mean_all_CPM":
                float(
                    row[
                        "Mean_all_CPM"
                    ]
                ),

            "Commercial_mean_CPM":
                float(
                    row[
                        "Commercial_mean_CPM"
                    ]
                ),

            "Free_range_mean_CPM":
                float(
                    row[
                        "Free_range_mean_CPM"
                    ]
                ),
        })


top20_ids = {
    row["Pathway_ID"]
    for row in top20
}


# ============================================================
# READ STRATIFIED HUMANN TABLE
# ============================================================

# pathway -> taxon -> sample -> CPM
contributions = {
    pid:
        defaultdict(
            lambda: {
                s: 0.0
                for s in samples
            }
        )
    for pid in top20_ids
}


raw_taxa = {
    pid: set()
    for pid in top20_ids
}


with open(
    STRATIFIED_FILE,
    newline=""
) as f:

    reader = csv.DictReader(
        f,
        delimiter="\t"
    )

    feature_col = (
        reader.fieldnames[0]
    )


    for row in reader:

        feature = (
            row[
                feature_col
            ].strip()
        )


        # Stratified rows contain pathway|taxon
        if "|" not in feature:
            continue


        pathway_part, taxon_part = (
            feature.split(
                "|",
                1
            )
        )


        pid = pathway_id(
            pathway_part
        )


        if pid not in top20_ids:
            continue


        taxon = clean_taxon(
            taxon_part
        )

        raw_taxa[
            pid
        ].add(
            taxon
        )


        for s in samples:

            contributions[
                pid
            ][taxon][s] += float(
                row[
                    sample_cols[s]
                ]
            )


# ============================================================
# CREATE SUMMARY TABLE
# ============================================================

summary_rows = []

validation_rows = []

long_rows = []


for row in sorted(
    top20,
    key=lambda x: x["Rank"]
):

    pid = row[
        "Pathway_ID"
    ]

    taxon_data = contributions[
        pid
    ]


    overall_top, overall_total = (
        summarize_top_taxa(
            taxon_data,
            samples,
            top_n=5
        )
    )


    commercial_top, commercial_total = (
        summarize_top_taxa(
            taxon_data,
            commercial,
            top_n=5
        )
    )


    free_top, free_total = (
        summarize_top_taxa(
            taxon_data,
            free_range,
            top_n=5
        )
    )


    summary_rows.append({

        "Rank":
            row["Rank"],

        "Pathway_ID":
            pid,

        "Pathway_description":
            row["Description"],

        "Mean_all_characterized_CPM":
            row["Mean_all_CPM"],

        "Commercial_mean_characterized_CPM":
            row["Commercial_mean_CPM"],

        "Free_range_mean_characterized_CPM":
            row["Free_range_mean_CPM"],

        "Number_of_contributing_taxa":
            len(
                raw_taxa[pid]
            ),

        "Top_5_taxa_overall":
            format_taxa(
                overall_top
            ),

        "Top_5_taxa_commercial":
            format_taxa(
                commercial_top
            ),

        "Top_5_taxa_free_range":
            format_taxa(
                free_top
            ),
    })


    validation_rows.append({

        "Rank":
            row["Rank"],

        "Pathway_ID":
            pid,

        "Found_in_stratified_table":
            (
                "Yes"
                if len(taxon_data) > 0
                else "No"
            ),

        "Number_of_taxa":
            len(
                raw_taxa[pid]
            ),

        "Total_stratified_CPM_all_samples":
            overall_total,

        "Total_stratified_CPM_commercial":
            commercial_total,

        "Total_stratified_CPM_free_range":
            free_total,
    })


    # --------------------------------------------------------
    # Long-format contribution table
    # --------------------------------------------------------

    overall_grand = sum(
        sum(
            values[s]
            for s in samples
        )
        for values in taxon_data.values()
    )

    commercial_grand = sum(
        sum(
            values[s]
            for s in commercial
        )
        for values in taxon_data.values()
    )

    free_grand = sum(
        sum(
            values[s]
            for s in free_range
        )
        for values in taxon_data.values()
    )


    taxa_sorted = sorted(
        taxon_data,
        key=lambda taxon:
            sum(
                taxon_data[taxon][s]
                for s in samples
            ),
        reverse=True
    )


    for taxon_rank, taxon in enumerate(
        taxa_sorted,
        start=1
    ):

        vals = taxon_data[
            taxon
        ]

        overall = sum(
            vals[s]
            for s in samples
        )

        comm = sum(
            vals[s]
            for s in commercial
        )

        fr = sum(
            vals[s]
            for s in free_range
        )


        long_rows.append({

            "Pathway_rank":
                row["Rank"],

            "Pathway_ID":
                pid,

            "Pathway_description":
                row["Description"],

            "Taxon_rank_within_pathway":
                taxon_rank,

            "Taxon":
                taxon,

            "Overall_stratified_CPM":
                overall,

            "Overall_contribution_percent":
                (
                    overall
                    /
                    overall_grand
                    *
                    100
                    if overall_grand > 0
                    else 0
                ),

            "Commercial_stratified_CPM":
                comm,

            "Commercial_contribution_percent":
                (
                    comm
                    /
                    commercial_grand
                    *
                    100
                    if commercial_grand > 0
                    else 0
                ),

            "Free_range_stratified_CPM":
                fr,

            "Free_range_contribution_percent":
                (
                    fr
                    /
                    free_grand
                    *
                    100
                    if free_grand > 0
                    else 0
                ),
        })


# ============================================================
# WRITE THESIS-READY SUMMARY TABLE
# ============================================================

summary_fields = [

    "Rank",
    "Pathway_ID",
    "Pathway_description",

    "Mean_all_characterized_CPM",

    "Commercial_mean_characterized_CPM",
    "Free_range_mean_characterized_CPM",

    "Number_of_contributing_taxa",

    "Top_5_taxa_overall",

    "Top_5_taxa_commercial",

    "Top_5_taxa_free_range",
]


with open(
    SUMMARY_OUT,
    "w",
    newline=""
) as f:

    writer = csv.DictWriter(
        f,
        fieldnames=summary_fields,
        delimiter="\t"
    )

    writer.writeheader()

    writer.writerows(
        summary_rows
    )


# ============================================================
# WRITE LONG-FORM SOURCE TABLE
# ============================================================

long_fields = [

    "Pathway_rank",
    "Pathway_ID",
    "Pathway_description",

    "Taxon_rank_within_pathway",
    "Taxon",

    "Overall_stratified_CPM",
    "Overall_contribution_percent",

    "Commercial_stratified_CPM",
    "Commercial_contribution_percent",

    "Free_range_stratified_CPM",
    "Free_range_contribution_percent",
]


with open(
    LONG_OUT,
    "w",
    newline=""
) as f:

    writer = csv.DictWriter(
        f,
        fieldnames=long_fields,
        delimiter="\t"
    )

    writer.writeheader()

    writer.writerows(
        long_rows
    )


# ============================================================
# WRITE VALIDATION TABLE
# ============================================================

validation_fields = [

    "Rank",
    "Pathway_ID",

    "Found_in_stratified_table",

    "Number_of_taxa",

    "Total_stratified_CPM_all_samples",
    "Total_stratified_CPM_commercial",
    "Total_stratified_CPM_free_range",
]


with open(
    VALIDATION_OUT,
    "w",
    newline=""
) as f:

    writer = csv.DictWriter(
        f,
        fieldnames=validation_fields,
        delimiter="\t"
    )

    writer.writeheader()

    writer.writerows(
        validation_rows
    )


# ============================================================
# CONSOLE SUMMARY
# ============================================================

print(
    "===== TOP-20 PATHWAY TAXON TABLE COMPLETE ====="
)

print()

missing = [
    row
    for row in validation_rows
    if row[
        "Found_in_stratified_table"
    ] != "Yes"
]

print(
    "Top-20 pathways:",
    len(top20)
)

print(
    "Found with taxonomic contributions:",
    len(top20) - len(missing)
)

print(
    "Missing:",
    len(missing)
)

print()


for row in summary_rows:

    print(
        f"{row['Rank']:2d}. "
        f"{row['Pathway_ID']:<25s} "
        f"taxa={row['Number_of_contributing_taxa']:4d}"
    )

    print(
        "    Overall:    ",
        row[
            "Top_5_taxa_overall"
        ]
    )

    print(
        "    Commercial: ",
        row[
            "Top_5_taxa_commercial"
        ]
    )

    print(
        "    Free-range: ",
        row[
            "Top_5_taxa_free_range"
        ]
    )

    print()


print(
    "Files:"
)

print(
    SUMMARY_OUT
)

print(
    LONG_OUT
)

print(
    VALIDATION_OUT
)
