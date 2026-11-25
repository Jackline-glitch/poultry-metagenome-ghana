#!/usr/bin/env python3

import csv
import itertools
import math
import statistics
from pathlib import Path

samples = [
    ("GHJTC01A", "Commercial"),
    ("GHJTC02A", "Commercial"),
    ("GHJTC03A", "Commercial"),
    ("GHJTF01A", "Free_range"),
    ("GHJTF02A", "Free_range"),
    ("GHJTF03A", "Free_range"),
]

commercial = [x[0] for x in samples[:3]]
free_range = [x[0] for x in samples[3:]]
sample_names = [x[0] for x in samples]

infile = Path(
    "results/resistome/analysis/"
    "KMA_ResFinder_depth_per_million_pairs.tsv"
)

outfile = Path(
    "results/resistome/analysis/"
    "KMA_ResFinder_ARG_abundance_effects.tsv"
)

# ------------------------------------------------------------
# Exact two-sided permutation test
# ------------------------------------------------------------

def exact_perm(values):

    observed = abs(
        statistics.mean(values[s] for s in commercial)
        -
        statistics.mean(values[s] for s in free_range)
    )

    extreme = 0
    total = 0

    for chosen in itertools.combinations(sample_names, 3):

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
            statistics.mean(a) -
            statistics.mean(b)
        )

        if diff >= observed - 1e-12:
            extreme += 1

        total += 1

    return extreme / total

# ------------------------------------------------------------
# Cliff's delta
# ------------------------------------------------------------

def cliffs_delta(a, b):

    gt = 0
    lt = 0

    for x in a:
        for y in b:
            if x > y:
                gt += 1
            elif x < y:
                lt += 1

    return (gt - lt) / (len(a) * len(b))

# ------------------------------------------------------------
# Load matrix
# ------------------------------------------------------------

records = []

with open(infile, newline="") as f:

    reader = csv.DictReader(
        f,
        delimiter="\t"
    )

    for r in reader:

        gene = r["Gene"]

        values = {
            s: float(r[s])
            for s in sample_names
        }

        cvals = [
            values[s]
            for s in commercial
        ]

        fvals = [
            values[s]
            for s in free_range
        ]

        cmean = statistics.mean(cvals)
        fmean = statistics.mean(fvals)

        cmedian = statistics.median(cvals)
        fmedian = statistics.median(fvals)

        delta_mean = cmean - fmean

        cp = sum(x > 0 for x in cvals)
        fp = sum(x > 0 for x in fvals)

        # Fold difference without arbitrary pseudocount
        if fmean > 0:
            fold = cmean / fmean
        elif cmean > 0:
            fold = math.inf
        else:
            fold = 1.0

        if min(cvals) > max(fvals):
            ordering = "Commercial_complete_order"
        elif max(cvals) < min(fvals):
            ordering = "Free_range_complete_order"
        else:
            ordering = "Overlap"

        rec = {
            "Gene": gene,

            "Commercial_prevalence": cp,
            "Free_range_prevalence": fp,

            "Commercial_mean": cmean,
            "Free_range_mean": fmean,

            "Commercial_median": cmedian,
            "Free_range_median": fmedian,

            "Mean_difference_C_minus_FR":
                delta_mean,

            "Commercial_to_FR_fold":
                fold,

            "Cliffs_delta":
                cliffs_delta(cvals, fvals),

            "Exact_permutation_P":
                exact_perm(values),

            "Ordering":
                ordering,
        }

        for s in sample_names:
            rec[s] = values[s]

        records.append(rec)

# ------------------------------------------------------------
# Write comprehensive table
# ------------------------------------------------------------

fields = [
    "Gene",
    "Commercial_prevalence",
    "Free_range_prevalence",
    "Commercial_mean",
    "Free_range_mean",
    "Commercial_median",
    "Free_range_median",
    "Mean_difference_C_minus_FR",
    "Commercial_to_FR_fold",
    "Cliffs_delta",
    "Exact_permutation_P",
    "Ordering",
] + sample_names

records.sort(
    key=lambda x:
    abs(x["Mean_difference_C_minus_FR"]),
    reverse=True
)

with open(outfile, "w", newline="") as f:

    w = csv.DictWriter(
        f,
        fieldnames=fields,
        delimiter="\t"
    )

    w.writeheader()

    for r in records:

        row = r.copy()

        if math.isinf(
            row["Commercial_to_FR_fold"]
        ):
            row["Commercial_to_FR_fold"] = "Inf"

        w.writerow(row)

# ------------------------------------------------------------
# Console report
# ------------------------------------------------------------

print(
    "===== TOP ARG ABUNDANCE DRIVERS ====="
)

print()

print(
    "Gene\tC_prev\tFR_prev\t"
    "C_mean\tFR_mean\tDelta\t"
    "Fold\tCliffs_delta\tP\tOrdering"
)

for r in records[:20]:

    fold = r["Commercial_to_FR_fold"]

    if math.isinf(fold):
        foldtext = "Inf"
    else:
        foldtext = f"{fold:.2f}"

    print(
        f"{r['Gene']}\t"
        f"{r['Commercial_prevalence']}/3\t"
        f"{r['Free_range_prevalence']}/3\t"
        f"{r['Commercial_mean']:.3f}\t"
        f"{r['Free_range_mean']:.3f}\t"
        f"{r['Mean_difference_C_minus_FR']:.3f}\t"
        f"{foldtext}\t"
        f"{r['Cliffs_delta']:.3f}\t"
        f"{r['Exact_permutation_P']:.3f}\t"
        f"{r['Ordering']}"
    )

print()
print(
    "===== COMPLETE COMMERCIAL > FREE-RANGE ORDERING ====="
)

ordered_c = [
    r for r in records
    if r["Ordering"] ==
    "Commercial_complete_order"
]

print(
    "Number of genes:",
    len(ordered_c)
)

for r in ordered_c:
    print(
        f"{r['Gene']:20s} "
        f"Cmean={r['Commercial_mean']:.3f} "
        f"FRmean={r['Free_range_mean']:.3f} "
        f"delta={r['Mean_difference_C_minus_FR']:.3f} "
        f"P={r['Exact_permutation_P']:.3f}"
    )

print()
print(
    "===== COMPLETE FREE-RANGE > COMMERCIAL ORDERING ====="
)

ordered_f = [
    r for r in records
    if r["Ordering"] ==
    "Free_range_complete_order"
]

print(
    "Number of genes:",
    len(ordered_f)
)

for r in ordered_f:
    print(
        f"{r['Gene']:20s} "
        f"Cmean={r['Commercial_mean']:.3f} "
        f"FRmean={r['Free_range_mean']:.3f} "
        f"delta={r['Mean_difference_C_minus_FR']:.3f} "
        f"P={r['Exact_permutation_P']:.3f}"
    )

print()
print(
    "===== TARGET ARG mph(A) ====="
)

for r in records:
    if r["Gene"] == "mph(A)":
        print(
            f"Commercial mean = "
            f"{r['Commercial_mean']:.3f}"
        )
        print(
            f"Free-range mean = "
            f"{r['Free_range_mean']:.3f}"
        )
        print(
            f"Fold = "
            f"{r['Commercial_to_FR_fold']:.2f}"
        )
        print(
            f"Cliff's delta = "
            f"{r['Cliffs_delta']:.3f}"
        )
        print(
            f"Exact P = "
            f"{r['Exact_permutation_P']:.3f}"
        )

print()
print(
    "Output:",
    outfile
)
