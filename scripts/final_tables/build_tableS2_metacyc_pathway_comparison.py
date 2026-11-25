#!/usr/bin/env python3
import os

import csv
import itertools
import statistics
from pathlib import Path


# ============================================================
# PATHS
# ============================================================

PROJECT = Path(os.environ.get("POULTRY_PROJECT", "/data/poultry_metagenome"))

INPUT = (
    PROJECT /
    "results/functional/humann/analysis_ready/pathways/"
    "pathabundance_metacyc_characterized_cpm.tsv"
)

SOURCE_OUT = (
    PROJECT /
    "results/final_thesis/source_data/functional/"
    "TableS2_MetaCyc_pathway_comparison_source_FINAL.tsv"
)

TABLE_OUT = (
    PROJECT /
    "results/final_thesis/supplementary_tables/"
    "TableS2_MetaCyc_pathway_comparison_FINAL.tsv"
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


# ============================================================
# HELPERS
# ============================================================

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
    ) / (
        len(cvals) *
        len(fvals)
    )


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

    idx = range(6)

    extreme = 0
    total = 0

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

        difference = abs(
            statistics.mean(a)
            -
            statistics.mean(b)
        )

        if difference >= observed - 1e-12:
            extreme += 1

        total += 1

    return extreme / total


def complete_ordering(cvals, fvals):

    if min(cvals) > max(fvals):
        return "Commercial_gt_FR"

    if min(fvals) > max(cvals):
        return "FR_gt_Commercial"

    return "Overlap"


def direction(delta):

    if delta > 0:
        return "Commercial"

    if delta < 0:
        return "Free-range"

    return "None"


def split_pathway(text):

    text = text.strip()

    if ": " in text:

        pathway_id, name = text.split(
            ": ",
            1
        )

        return (
            pathway_id.strip(),
            name.strip()
        )

    return (
        text,
        text
    )


# ============================================================
# READ HUMANN TABLE
# ============================================================

with open(
    INPUT,
    newline=""
) as f:

    reader = csv.DictReader(
        f,
        delimiter="\t"
    )

    fieldnames = reader.fieldnames

    if not fieldnames:
        raise RuntimeError(
            "Input HUMAnN pathway table has no header."
        )

    pathway_col = fieldnames[0]

    sample_columns = {}

    for sample in ALL_SAMPLES:

        matches = [
            col
            for col in fieldnames
            if col.startswith(
                sample
            )
        ]

        if len(matches) != 1:

            raise RuntimeError(
                f"{sample}: expected one HUMAnN column, "
                f"found {matches}"
            )

        sample_columns[
            sample
        ] = matches[0]


    output = []

    for row in reader:

        pathway_text = (
            row[pathway_col]
            .lstrip("#")
            .strip()
        )

        if not pathway_text:
            continue

        pathway_id, pathway_name = (
            split_pathway(
                pathway_text
            )
        )

        values = {
            sample:
                float(
                    row[
                        sample_columns[
                            sample
                        ]
                    ]
                )
            for sample in ALL_SAMPLES
        }

        cvals = [
            values[s]
            for s in COMMERCIAL
        ]

        fvals = [
            values[s]
            for s in FREE_RANGE
        ]

        commercial_mean = (
            statistics.mean(
                cvals
            )
        )

        free_mean = (
            statistics.mean(
                fvals
            )
        )

        overall_mean = (
            statistics.mean(
                cvals + fvals
            )
        )

        delta = cliffs_delta(
            cvals,
            fvals
        )

        p = exact_p(
            cvals,
            fvals
        )

        ordering = complete_ordering(
            cvals,
            fvals
        )

        output.append({

            "Pathway_ID":
                pathway_id,

            "Pathway_name":
                pathway_name,

            **values,

            "Commercial_mean_CPM":
                commercial_mean,

            "Free_range_mean_CPM":
                free_mean,

            "Overall_mean_CPM":
                overall_mean,

            "Commercial_prevalence_n":
                sum(
                    x > 0
                    for x in cvals
                ),

            "Free_range_prevalence_n":
                sum(
                    x > 0
                    for x in fvals
                ),

            "Overall_prevalence_n":
                sum(
                    x > 0
                    for x in (
                        cvals + fvals
                    )
                ),

            "Cliffs_delta_C_vs_FR":
                delta,

            "Exact_two_sided_P":
                p,

            "Direction":
                direction(
                    delta
                ),

            "Complete_ordering":
                ordering,
        })


# ============================================================
# SORT
#
# Primary:
#   exact P
#
# Then:
#   absolute Cliff's delta
#
# Then:
#   overall abundance
#
# This does NOT imply statistical significance.
# ============================================================

output.sort(
    key=lambda x: (
        x[
            "Exact_two_sided_P"
        ],
        -abs(
            x[
                "Cliffs_delta_C_vs_FR"
            ]
        ),
        -x[
            "Overall_mean_CPM"
        ]
    )
)


# ============================================================
# ADD RANK
# ============================================================

for rank, row in enumerate(
    output,
    start=1
):

    row[
        "Comparison_rank"
    ] = rank


# ============================================================
# WRITE FULL SOURCE TABLE
# ============================================================

SOURCE_OUT.parent.mkdir(
    parents=True,
    exist_ok=True
)

source_fields = [
    "Comparison_rank",
    "Pathway_ID",
    "Pathway_name",
    *ALL_SAMPLES,
    "Commercial_mean_CPM",
    "Free_range_mean_CPM",
    "Overall_mean_CPM",
    "Commercial_prevalence_n",
    "Free_range_prevalence_n",
    "Overall_prevalence_n",
    "Cliffs_delta_C_vs_FR",
    "Exact_two_sided_P",
    "Direction",
    "Complete_ordering",
]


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
        output
    )


# ============================================================
# POLISHED SUPPLEMENTARY TABLE
# ============================================================

table_fields = [
    "Rank",
    "MetaCyc pathway",
    "Pathway name",
    "Commercial mean (CPM)",
    "Free-range mean (CPM)",
    "Overall mean (CPM)",
    "Commercial prevalence",
    "Free-range prevalence",
    "Overall prevalence",
    "Cliff's delta",
    "Exact P",
    "Direction",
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

    for row in output:

        ordering = (
            "Commercial > free-range"
            if row[
                "Complete_ordering"
            ] == "Commercial_gt_FR"

            else
            "Free-range > commercial"
            if row[
                "Complete_ordering"
            ] == "FR_gt_Commercial"

            else
            "Overlap"
        )

        writer.writerow({

            "Rank":
                row[
                    "Comparison_rank"
                ],

            "MetaCyc pathway":
                row[
                    "Pathway_ID"
                ],

            "Pathway name":
                row[
                    "Pathway_name"
                ],

            "Commercial mean (CPM)":
                f"{row['Commercial_mean_CPM']:.2f}",

            "Free-range mean (CPM)":
                f"{row['Free_range_mean_CPM']:.2f}",

            "Overall mean (CPM)":
                f"{row['Overall_mean_CPM']:.2f}",

            "Commercial prevalence":
                f"{row['Commercial_prevalence_n']}/3",

            "Free-range prevalence":
                f"{row['Free_range_prevalence_n']}/3",

            "Overall prevalence":
                f"{row['Overall_prevalence_n']}/6",

            "Cliff's delta":
                f"{row['Cliffs_delta_C_vs_FR']:+.2f}",

            "Exact P":
                f"{row['Exact_two_sided_P']:.2f}",

            "Direction":
                row[
                    "Direction"
                ],

            "Farm-level ordering":
                ordering,
        })


# ============================================================
# SUMMARY
# ============================================================

complete_c = sum(
    row[
        "Complete_ordering"
    ] == "Commercial_gt_FR"
    for row in output
)

complete_f = sum(
    row[
        "Complete_ordering"
    ] == "FR_gt_Commercial"
    for row in output
)

p01 = sum(
    abs(
        row[
            "Exact_two_sided_P"
        ] - 0.10
    ) < 1e-12
    for row in output
)


print(
    "===== TABLE S2 COMPLETE ====="
)

print()

print(
    f"Characterized MetaCyc pathways: {len(output)}"
)

print(
    f"Exact P=0.10 pathways: {p01}"
)

print(
    f"Complete commercial > free-range ordering: {complete_c}"
)

print(
    f"Complete free-range > commercial ordering: {complete_f}"
)

print()

print(
    "First 20 rows after ranking:"
)

print(
    "Rank\tPathway\tC_mean\tFR_mean\tDelta\tP\tOrdering"
)

for row in output[:20]:

    print(
        f"{row['Comparison_rank']}\t"
        f"{row['Pathway_ID']}\t"
        f"{row['Commercial_mean_CPM']:.2f}\t"
        f"{row['Free_range_mean_CPM']:.2f}\t"
        f"{row['Cliffs_delta_C_vs_FR']:+.2f}\t"
        f"{row['Exact_two_sided_P']:.2f}\t"
        f"{row['Complete_ordering']}"
    )

print()

print(
    "Source:"
)

print(
    SOURCE_OUT
)

print()

print(
    "Supplementary table:"
)

print(
    TABLE_OUT
)
