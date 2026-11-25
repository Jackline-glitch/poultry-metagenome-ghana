#!/usr/bin/env python3

import csv
import itertools
import statistics
from pathlib import Path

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

infile = Path(
    "results/cazyme/analysis/"
    "dbCAN_substrate_per_1000_proteins.tsv"
)

outfile = Path(
    "results/cazyme/analysis/"
    "dbCAN_substrate_group_comparison.tsv"
)


def exact_perm(vals):

    obs = abs(
        statistics.mean(vals[s] for s in commercial)
        -
        statistics.mean(vals[s] for s in free_range)
    )

    extreme = 0
    total = 0

    for comb in itertools.combinations(samples, 3):

        a = set(comb)

        x = [
            vals[s]
            for s in samples
            if s in a
        ]

        y = [
            vals[s]
            for s in samples
            if s not in a
        ]

        diff = abs(
            statistics.mean(x)
            -
            statistics.mean(y)
        )

        if diff >= obs - 1e-12:
            extreme += 1

        total += 1

    return extreme / total


def cliffs_delta(vals):

    greater = 0
    lower = 0

    for c in commercial:
        for f in free_range:

            if vals[c] > vals[f]:
                greater += 1

            elif vals[c] < vals[f]:
                lower += 1

    return (greater - lower) / 9


records = []

with open(infile, newline="") as f:

    reader = csv.DictReader(
        f,
        delimiter="\t"
    )

    for r in reader:

        substrate = r["Substrate"]

        vals = {
            s: float(r[s])
            for s in samples
        }

        cmean = statistics.mean(
            vals[s] for s in commercial
        )

        fmean = statistics.mean(
            vals[s] for s in free_range
        )

        cprev = sum(
            vals[s] > 0
            for s in commercial
        )

        fprev = sum(
            vals[s] > 0
            for s in free_range
        )

        if min(vals[s] for s in commercial) > \
           max(vals[s] for s in free_range):

            ordering = "Commercial_gt_FR"

        elif min(vals[s] for s in free_range) > \
             max(vals[s] for s in commercial):

            ordering = "FR_gt_Commercial"

        else:
            ordering = "Overlap"

        if cprev == 3 and fprev == 0:

            prevalence = "Commercial_3_of_3_FR_0_of_3"

        elif fprev == 3 and cprev == 0:

            prevalence = "FR_3_of_3_Commercial_0_of_3"

        elif cprev == 3 and fprev == 3:

            prevalence = "Present_6_of_6"

        else:

            prevalence = "Other"

        records.append({
            "Substrate": substrate,
            "Commercial_mean_per_1000":
                cmean,
            "Free_range_mean_per_1000":
                fmean,
            "Difference_C_minus_FR":
                cmean - fmean,
            "Commercial_prevalence":
                cprev,
            "Free_range_prevalence":
                fprev,
            "Cliffs_delta":
                cliffs_delta(vals),
            "Exact_two_sided_P":
                exact_perm(vals),
            "Complete_ordering":
                ordering,
            "Prevalence_class":
                prevalence,
        })


# ------------------------------------------------------------
# Benjamini-Hochberg adjustment
# ------------------------------------------------------------

ordered = sorted(
    range(len(records)),
    key=lambda i:
        records[i]["Exact_two_sided_P"]
)

m = len(records)
prev_q = 1.0

for rank_from_end, idx in enumerate(
    reversed(ordered),
    start=1
):

    rank = m - rank_from_end + 1

    p = records[idx]["Exact_two_sided_P"]

    q = min(
        prev_q,
        p * m / rank
    )

    records[idx]["BH_FDR"] = min(q, 1.0)

    prev_q = q


fields = [
    "Substrate",
    "Commercial_mean_per_1000",
    "Free_range_mean_per_1000",
    "Difference_C_minus_FR",
    "Commercial_prevalence",
    "Free_range_prevalence",
    "Cliffs_delta",
    "Exact_two_sided_P",
    "BH_FDR",
    "Complete_ordering",
    "Prevalence_class",
]

with open(outfile, "w", newline="") as f:

    writer = csv.DictWriter(
        f,
        fieldnames=fields,
        delimiter="\t"
    )

    writer.writeheader()
    writer.writerows(records)


# ------------------------------------------------------------
# Console output
# ------------------------------------------------------------

print("===== ALL dbCAN SUBSTRATE TERMS =====")
print()

for r in sorted(
    records,
    key=lambda x: (
        x["Exact_two_sided_P"],
        -abs(x["Cliffs_delta"]),
        -abs(x["Difference_C_minus_FR"])
    )
):

    print(
        f"{r['Substrate']:<35s} "
        f"C={r['Commercial_mean_per_1000']:.4f}  "
        f"FR={r['Free_range_mean_per_1000']:.4f}  "
        f"delta={r['Cliffs_delta']:+.3f}  "
        f"P={r['Exact_two_sided_P']:.3f}  "
        f"{r['Complete_ordering']}"
    )


print()
print("===== COMPLETE 3-vs-3 ORDERING =====")
print()

ordered_features = [
    r for r in records
    if r["Complete_ordering"] != "Overlap"
]

if not ordered_features:

    print("None")

else:

    for r in ordered_features:

        print(
            f"{r['Substrate']:<35s} "
            f"{r['Complete_ordering']:<20s} "
            f"C={r['Commercial_mean_per_1000']:.4f}  "
            f"FR={r['Free_range_mean_per_1000']:.4f}  "
            f"P={r['Exact_two_sided_P']:.3f}"
        )


print()
print("===== 3/3 GROUP-EXCLUSIVE SUBSTRATE TERMS =====")
print()

exclusive = [
    r for r in records
    if r["Prevalence_class"].startswith(
        ("Commercial_3", "FR_3")
    )
]

if not exclusive:

    print("None")

else:

    for r in exclusive:

        print(
            f"{r['Substrate']:<35s} "
            f"{r['Prevalence_class']}"
        )


print()
print("Output:", outfile)
