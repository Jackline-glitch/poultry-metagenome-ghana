#!/usr/bin/env python3
import os

import csv
import itertools
import statistics
from pathlib import Path

PROJECT = Path(os.environ.get("POULTRY_PROJECT", "/data/poultry_metagenome"))

GENUS = (
    PROJECT /
    "results/taxonomy/metaphlan/group_summaries/"
    "genus_group_summary.tsv"
)

SPECIES = (
    PROJECT /
    "results/taxonomy/metaphlan/group_summaries/"
    "species_group_summary.tsv"
)

OUTDIR = (
    PROJECT /
    "results/final_thesis/supplementary_tables"
)

SOURCEDIR = (
    PROJECT /
    "results/final_thesis/source_data/taxonomy"
)

OUTDIR.mkdir(parents=True, exist_ok=True)
SOURCEDIR.mkdir(parents=True, exist_ok=True)

S1A = (
    OUTDIR /
    "TableS1A_top30_genera_FINAL.tsv"
)

S1B = (
    OUTDIR /
    "TableS1B_top20_species_FINAL.tsv"
)

SOURCE_A = (
    SOURCEDIR /
    "TableS1A_top30_genera_source_FINAL.tsv"
)

SOURCE_B = (
    SOURCEDIR /
    "TableS1B_top20_species_source_FINAL.tsv"
)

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

ALL_SAMPLES = (
    COMMERCIAL +
    FREE_RANGE
)


def read_tsv(path):

    with open(path, newline="") as f:

        return list(
            csv.DictReader(
                f,
                delimiter="\t"
            )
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


def exact_p(cvals, fvals):

    values = (
        list(cvals) +
        list(fvals)
    )

    observed = abs(
        statistics.mean(cvals)
        -
        statistics.mean(fvals)
    )

    extreme = 0
    total = 0

    idx = range(6)

    for combo in itertools.combinations(
        idx,
        3
    ):

        a_idx = set(combo)

        a = [
            values[i]
            for i in idx
            if i in a_idx
        ]

        b = [
            values[i]
            for i in idx
            if i not in a_idx
        ]

        diff = abs(
            statistics.mean(a)
            -
            statistics.mean(b)
        )

        if diff >= observed - 1e-12:
            extreme += 1

        total += 1

    return extreme / total


def clean_name(name):

    return (
        name
        .replace("_", " ")
        .strip()
    )


# ============================================================
# TABLE S1A — TOP 30 GENERA
# ============================================================

genus_rows = read_tsv(
    GENUS
)

genus_rows.sort(
    key=lambda r:
        float(
            r["Overall_mean"]
        ),
    reverse=True
)

top30 = genus_rows[:30]


source_fields_a = [
    "Rank",
    "Genus",
    *ALL_SAMPLES,
    "Commercial_mean_percent",
    "Free_range_mean_percent",
    "Overall_mean_percent",
    "Prevalence_commercial_n",
    "Prevalence_free_range_n",
    "Prevalence_all_n",
]

source_a_rows = []


for rank, row in enumerate(
    top30,
    start=1
):

    out = {
        "Rank":
            rank,

        "Genus":
            clean_name(
                row["taxon"]
            ),
    }

    for sample in ALL_SAMPLES:
        out[sample] = float(
            row[sample]
        )

    out[
        "Commercial_mean_percent"
    ] = float(
        row["Commercial_mean"]
    )

    out[
        "Free_range_mean_percent"
    ] = float(
        row["Free_range_mean"]
    )

    out[
        "Overall_mean_percent"
    ] = float(
        row["Overall_mean"]
    )

    out[
        "Prevalence_commercial_n"
    ] = int(
        row["Prevalence_commercial_n"]
    )

    out[
        "Prevalence_free_range_n"
    ] = int(
        row["Prevalence_free_n"]
    )

    out[
        "Prevalence_all_n"
    ] = int(
        row["Prevalence_all_n"]
    )

    source_a_rows.append(
        out
    )


with open(
    SOURCE_A,
    "w",
    newline=""
) as f:

    writer = csv.DictWriter(
        f,
        fieldnames=source_fields_a,
        delimiter="\t"
    )

    writer.writeheader()
    writer.writerows(
        source_a_rows
    )


table_fields_a = [
    "Rank",
    "Genus",
    "Commercial mean (%)",
    "Free-range mean (%)",
    "Overall mean (%)",
    "Commercial prevalence",
    "Free-range prevalence",
    "Overall prevalence",
]


with open(
    S1A,
    "w",
    newline=""
) as f:

    writer = csv.DictWriter(
        f,
        fieldnames=table_fields_a,
        delimiter="\t"
    )

    writer.writeheader()

    for row in source_a_rows:

        writer.writerow({

            "Rank":
                row["Rank"],

            "Genus":
                row["Genus"],

            "Commercial mean (%)":
                f"{row['Commercial_mean_percent']:.3f}",

            "Free-range mean (%)":
                f"{row['Free_range_mean_percent']:.3f}",

            "Overall mean (%)":
                f"{row['Overall_mean_percent']:.3f}",

            "Commercial prevalence":
                f"{row['Prevalence_commercial_n']}/3",

            "Free-range prevalence":
                f"{row['Prevalence_free_range_n']}/3",

            "Overall prevalence":
                f"{row['Prevalence_all_n']}/6",
        })


# ============================================================
# TABLE S1B — TOP 20 SPECIES
# ============================================================

species_rows = read_tsv(
    SPECIES
)

species_rows.sort(
    key=lambda r:
        float(
            r["Overall_mean"]
        ),
    reverse=True
)

top20 = species_rows[:20]


source_fields_b = [
    "Rank",
    "Species",
    *ALL_SAMPLES,
    "Commercial_mean_percent",
    "Free_range_mean_percent",
    "Overall_mean_percent",
    "Prevalence_commercial_n",
    "Prevalence_free_range_n",
    "Prevalence_all_n",
    "Cliffs_delta_C_vs_FR",
    "Exact_two_sided_P",
]

source_b_rows = []


for rank, row in enumerate(
    top20,
    start=1
):

    cvals = [
        float(row[s])
        for s in COMMERCIAL
    ]

    fvals = [
        float(row[s])
        for s in FREE_RANGE
    ]

    out = {

        "Rank":
            rank,

        "Species":
            clean_name(
                row["taxon"]
            ),
    }

    for sample in ALL_SAMPLES:

        out[sample] = float(
            row[sample]
        )

    out[
        "Commercial_mean_percent"
    ] = statistics.mean(
        cvals
    )

    out[
        "Free_range_mean_percent"
    ] = statistics.mean(
        fvals
    )

    out[
        "Overall_mean_percent"
    ] = statistics.mean(
        cvals + fvals
    )

    out[
        "Prevalence_commercial_n"
    ] = sum(
        x > 0
        for x in cvals
    )

    out[
        "Prevalence_free_range_n"
    ] = sum(
        x > 0
        for x in fvals
    )

    out[
        "Prevalence_all_n"
    ] = sum(
        x > 0
        for x in (
            cvals + fvals
        )
    )

    out[
        "Cliffs_delta_C_vs_FR"
    ] = cliffs_delta(
        cvals,
        fvals
    )

    out[
        "Exact_two_sided_P"
    ] = exact_p(
        cvals,
        fvals
    )

    source_b_rows.append(
        out
    )


with open(
    SOURCE_B,
    "w",
    newline=""
) as f:

    writer = csv.DictWriter(
        f,
        fieldnames=source_fields_b,
        delimiter="\t"
    )

    writer.writeheader()
    writer.writerows(
        source_b_rows
    )


table_fields_b = [
    "Rank",
    "Species",
    "Commercial mean (%)",
    "Free-range mean (%)",
    "Overall mean (%)",
    "Commercial prevalence",
    "Free-range prevalence",
    "Cliff's delta",
    "Exact P",
]


with open(
    S1B,
    "w",
    newline=""
) as f:

    writer = csv.DictWriter(
        f,
        fieldnames=table_fields_b,
        delimiter="\t"
    )

    writer.writeheader()

    for row in source_b_rows:

        writer.writerow({

            "Rank":
                row["Rank"],

            "Species":
                row["Species"],

            "Commercial mean (%)":
                f"{row['Commercial_mean_percent']:.3f}",

            "Free-range mean (%)":
                f"{row['Free_range_mean_percent']:.3f}",

            "Overall mean (%)":
                f"{row['Overall_mean_percent']:.3f}",

            "Commercial prevalence":
                f"{row['Prevalence_commercial_n']}/3",

            "Free-range prevalence":
                f"{row['Prevalence_free_range_n']}/3",

            "Cliff's delta":
                f"{row['Cliffs_delta_C_vs_FR']:+.2f}",

            "Exact P":
                f"{row['Exact_two_sided_P']:.2f}",
        })


# ============================================================
# CONSOLE
# ============================================================

print(
    "===== SUPPLEMENTARY TAXONOMY TABLES COMPLETE ====="
)

print()
print(
    "Table S1A:"
)
print(
    S1A
)

print()
print(
    "Table S1B:"
)
print(
    S1B
)
