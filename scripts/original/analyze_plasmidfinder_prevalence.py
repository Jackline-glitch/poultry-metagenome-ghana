#!/usr/bin/env python3

import csv
import itertools
import statistics
from pathlib import Path
from collections import defaultdict

samples = [
    ("GHJTC01A", "Commercial"),
    ("GHJTC02A", "Commercial"),
    ("GHJTC03A", "Commercial"),
    ("GHJTF01A", "Free_range"),
    ("GHJTF02A", "Free_range"),
    ("GHJTF03A", "Free_range"),
]

sample_names = [x[0] for x in samples]
commercial = sample_names[:3]
free_range = sample_names[3:]

indir = Path(
    "results/mobilome/plasmidfinder"
)

outdir = Path(
    "results/mobilome/analysis"
)

outdir.mkdir(
    parents=True,
    exist_ok=True
)

best = {}

# ------------------------------------------------------------
# Read hits and retain best exact replicon hit per sample
# ------------------------------------------------------------

for sample, group in samples:

    infile = indir / \
        f"{sample}.plasmidfinder.tsv"

    with open(infile, newline="") as f:

        reader = csv.DictReader(
            f,
            delimiter="\t"
        )

        for r in reader:

            gene = r["GENE"].strip()

            if not gene:
                continue

            coverage = float(
                r["%COVERAGE"]
            )

            identity = float(
                r["%IDENTITY"]
            )

            rec = {
                "Sample": sample,
                "Group": group,
                "Replicon": gene,
                "Sequence":
                    r["SEQUENCE"],
                "Start":
                    r["START"],
                "End":
                    r["END"],
                "Strand":
                    r["STRAND"],
                "Coverage":
                    coverage,
                "Identity":
                    identity,
                "Accession":
                    r["ACCESSION"],
                "Product":
                    r["PRODUCT"],
            }

            key = (
                sample,
                gene
            )

            if key not in best:

                best[key] = rec

            else:

                old = best[key]

                new_rank = (
                    coverage,
                    identity
                )

                old_rank = (
                    old["Coverage"],
                    old["Identity"]
                )

                if new_rank > old_rank:
                    best[key] = rec


# ------------------------------------------------------------
# Master best-hit table
# ------------------------------------------------------------

master_file = (
    outdir /
    "PlasmidFinder_best_replicon_hits.tsv"
)

fields = [
    "Sample",
    "Group",
    "Replicon",
    "Sequence",
    "Start",
    "End",
    "Strand",
    "Coverage",
    "Identity",
    "Accession",
    "Product",
]

with open(
    master_file,
    "w",
    newline=""
) as f:

    w = csv.DictWriter(
        f,
        fieldnames=fields,
        delimiter="\t"
    )

    w.writeheader()

    for key in sorted(best):

        w.writerow({
            k: best[key][k]
            for k in fields
        })


# ------------------------------------------------------------
# Presence / absence matrix
# ------------------------------------------------------------

replicons = sorted(
    set(
        r["Replicon"]
        for r in best.values()
    )
)

matrix_file = (
    outdir /
    "PlasmidFinder_presence_absence_matrix.tsv"
)

with open(
    matrix_file,
    "w",
    newline=""
) as f:

    w = csv.writer(
        f,
        delimiter="\t"
    )

    w.writerow(
        ["Replicon"] +
        sample_names
    )

    for rep in replicons:

        row = [rep]

        for sample in sample_names:

            row.append(
                1
                if (sample, rep) in best
                else 0
            )

        w.writerow(row)


# ------------------------------------------------------------
# Prevalence classification
# ------------------------------------------------------------

records = []

for rep in replicons:

    cprev = sum(
        (s, rep) in best
        for s in commercial
    )

    fprev = sum(
        (s, rep) in best
        for s in free_range
    )

    total = cprev + fprev

    if total == 6:

        cls = "Core_6_of_6"

    elif cprev == 3 and fprev == 0:

        cls = \
            "Commercial_exclusive_3_of_3"

    elif fprev == 3 and cprev == 0:

        cls = \
            "Free_range_exclusive_3_of_3"

    elif cprev == 3:

        cls = \
            "Commercial_core_not_exclusive"

    elif fprev == 3:

        cls = \
            "Free_range_core_not_exclusive"

    elif total == 1:

        cls = "Singleton"

    elif cprev >= 2 and fprev >= 2:

        cls = "Shared_prevalent"

    else:

        cls = "Other"

    example = next(
        best[(s, rep)]
        for s in sample_names
        if (s, rep) in best
    )

    records.append({
        "Replicon": rep,
        "Commercial_prevalence":
            cprev,
        "Free_range_prevalence":
            fprev,
        "Total_prevalence":
            total,
        "Classification":
            cls,
        "Accession":
            example["Accession"],
        "Product":
            example["Product"],
    })


prev_file = (
    outdir /
    "PlasmidFinder_replicon_prevalence.tsv"
)

prev_fields = [
    "Replicon",
    "Commercial_prevalence",
    "Free_range_prevalence",
    "Total_prevalence",
    "Classification",
    "Accession",
    "Product",
]

with open(
    prev_file,
    "w",
    newline=""
) as f:

    w = csv.DictWriter(
        f,
        fieldnames=prev_fields,
        delimiter="\t"
    )

    w.writeheader()
    w.writerows(records)


# ------------------------------------------------------------
# Sample richness
# ------------------------------------------------------------

richness = {}

for sample in sample_names:

    richness[sample] = sum(
        (sample, rep) in best
        for rep in replicons
    )


# Exact 3-vs-3 permutation
def exact_perm(values):

    observed = abs(
        statistics.mean(
            values[s]
            for s in commercial
        )
        -
        statistics.mean(
            values[s]
            for s in free_range
        )
    )

    extreme = 0
    total = 0

    for chosen in itertools.combinations(
        sample_names,
        3
    ):

        chosen = set(chosen)

        a = [
            values[s]
            for s in sample_names
            if s in chosen
        ]

        b = [
            values[s]
            for s in sample_names
            if s not in chosen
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


# ------------------------------------------------------------
# Console output
# ------------------------------------------------------------

print(
    "===== PLASMID REPLICON SUMMARY ====="
)

print()

print(
    "Total distinct replicon markers:",
    len(replicons)
)

print()

for sample, group in samples:

    print(
        f"{sample:10s} "
        f"{group:11s} "
        f"richness={richness[sample]}"
    )

print()

print(
    "Commercial mean richness = "
    f"{statistics.mean(richness[s] for s in commercial):.2f}"
)

print(
    "Free-range mean richness = "
    f"{statistics.mean(richness[s] for s in free_range):.2f}"
)

print(
    "Exact two-sided richness P = "
    f"{exact_perm(richness):.3f}"
)

print()

counts = defaultdict(int)

for r in records:
    counts[r["Classification"]] += 1

print(
    "===== PREVALENCE CLASSES ====="
)

for cls in sorted(counts):

    print(
        f"{cls:35s} "
        f"{counts[cls]}"
    )


print()
print(
    "===== COMMERCIAL-EXCLUSIVE 3/3 ====="
)

rows = [
    r for r in records
    if r["Classification"] ==
    "Commercial_exclusive_3_of_3"
]

if rows:

    for r in rows:
        print(
            r["Replicon"]
        )

else:
    print("None")


print()
print(
    "===== FREE-RANGE-EXCLUSIVE 3/3 ====="
)

rows = [
    r for r in records
    if r["Classification"] ==
    "Free_range_exclusive_3_of_3"
]

if rows:

    for r in rows:
        print(
            r["Replicon"]
        )

else:
    print("None")


print()
print(
    "===== CORE 6/6 ====="
)

rows = [
    r for r in records
    if r["Classification"] ==
    "Core_6_of_6"
]

if rows:

    for r in rows:
        print(
            r["Replicon"]
        )

else:
    print("None")


print()
print("Files written:")
print(master_file)
print(matrix_file)
print(prev_file)
