#!/usr/bin/env python3

import csv
import itertools
import re
import statistics
from pathlib import Path
from collections import defaultdict, Counter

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

targets = [
    "beta-mannan",
    "cellulose",
    "xyloglucan",
    "pectin",
    "xylan",
]

root = Path("results/cazyme/dbcan")
metrics_file = Path(
    "results/cazyme/analysis/dbCAN_sample_metrics.tsv"
)

outfile = Path(
    "results/cazyme/analysis/"
    "plant_substrate_CAZyme_family_comparison.tsv"
)

FAMILY_RE = re.compile(
    r'(?:GH|GT|PL|CE|AA|CBM)[0-9]+'
)

# ---------------------------------------------------------
# Total predicted proteins
# ---------------------------------------------------------

protein_n = {}

with open(metrics_file, newline="") as f:
    reader = csv.DictReader(f, delimiter="\t")
    for r in reader:
        protein_n[r["Sample"]] = int(
            r["Total_predicted_proteins"]
        )


# ---------------------------------------------------------
# Count family-supporting proteins
# target -> family -> sample -> count
# ---------------------------------------------------------

counts = defaultdict(
    lambda: defaultdict(Counter)
)

for sample in samples:

    overview = (
        root /
        sample /
        "overview.tsv"
    )

    with open(overview, newline="") as f:

        reader = csv.DictReader(
            f,
            delimiter="\t"
        )

        for r in reader:

            rec = r["Recommend Results"].strip()
            substrate = r["Substrate"].strip().lower()

            # high-confidence/recommended only
            if rec in ("", "-"):
                continue

            families = sorted(
                set(FAMILY_RE.findall(rec))
            )

            if not families:
                continue

            for target in targets:

                if target not in substrate:
                    continue

                for fam in families:
                    counts[target][fam][sample] += 1


def exact_perm(vals):

    observed = abs(
        statistics.mean(
            vals[s] for s in commercial
        )
        -
        statistics.mean(
            vals[s] for s in free_range
        )
    )

    extreme = 0
    total = 0

    for comb in itertools.combinations(
        samples, 3
    ):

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

        if diff >= observed - 1e-12:
            extreme += 1

        total += 1

    return extreme / total


def cliffs_delta(vals):

    gt = 0
    lt = 0

    for c in commercial:
        for f in free_range:

            if vals[c] > vals[f]:
                gt += 1

            elif vals[c] < vals[f]:
                lt += 1

    return (gt - lt) / 9


records = []

for target in targets:

    for fam in sorted(counts[target]):

        vals = {
            s:
                counts[target][fam][s]
                / protein_n[s]
                * 1000
            for s in samples
        }

        cmean = statistics.mean(
            vals[s] for s in commercial
        )

        fmean = statistics.mean(
            vals[s] for s in free_range
        )

        total_count = sum(
            counts[target][fam][s]
            for s in samples
        )

        prevalence = sum(
            counts[target][fam][s] > 0
            for s in samples
        )

        if min(vals[s] for s in free_range) > \
           max(vals[s] for s in commercial):

            ordering = "FR_gt_Commercial"

        elif min(vals[s] for s in commercial) > \
             max(vals[s] for s in free_range):

            ordering = "Commercial_gt_FR"

        else:
            ordering = "Overlap"

        records.append({
            "Substrate": target,
            "Family": fam,
            "Total_supporting_proteins":
                total_count,
            "Prevalence_6":
                prevalence,
            "Commercial_mean_per_1000":
                cmean,
            "Free_range_mean_per_1000":
                fmean,
            "Fold_FR_over_C":
                (
                    fmean / cmean
                    if cmean > 0
                    else "Inf"
                ),
            "Cliffs_delta":
                cliffs_delta(vals),
            "Exact_two_sided_P":
                exact_perm(vals),
            "Complete_ordering":
                ordering,
        })


fields = [
    "Substrate",
    "Family",
    "Total_supporting_proteins",
    "Prevalence_6",
    "Commercial_mean_per_1000",
    "Free_range_mean_per_1000",
    "Fold_FR_over_C",
    "Cliffs_delta",
    "Exact_two_sided_P",
    "Complete_ordering",
]

with open(outfile, "w", newline="") as f:

    writer = csv.DictWriter(
        f,
        fieldnames=fields,
        delimiter="\t"
    )

    writer.writeheader()
    writer.writerows(records)


print("===== COMPLETE FAMILY-LEVEL 3-vs-3 ORDERING =====")
print()

ordered = [
    r for r in records
    if r["Complete_ordering"] != "Overlap"
]

ordered.sort(
    key=lambda x: (
        x["Substrate"],
        x["Exact_two_sided_P"],
        -x["Total_supporting_proteins"]
    )
)

if not ordered:
    print("None")
else:
    for r in ordered:
        print(
            f"{r['Substrate']:<13s} "
            f"{r['Family']:<8s} "
            f"C={r['Commercial_mean_per_1000']:.4f}  "
            f"FR={r['Free_range_mean_per_1000']:.4f}  "
            f"delta={r['Cliffs_delta']:+.3f}  "
            f"P={r['Exact_two_sided_P']:.3f}  "
            f"n={r['Total_supporting_proteins']}"
        )


print()
print("===== TOP SUPPORTING FAMILIES BY SUBSTRATE =====")
print()

for target in targets:

    print(f"--- {target} ---")

    subset = [
        r for r in records
        if r["Substrate"] == target
    ]

    subset.sort(
        key=lambda x:
            x["Total_supporting_proteins"],
        reverse=True
    )

    for r in subset[:10]:

        fold = r["Fold_FR_over_C"]

        if isinstance(fold, float):
            fold_text = f"{fold:.2f}"
        else:
            fold_text = fold

        print(
            f"{r['Family']:<8s} "
            f"n={r['Total_supporting_proteins']:<4d} "
            f"prev={r['Prevalence_6']}/6  "
            f"C={r['Commercial_mean_per_1000']:.4f}  "
            f"FR={r['Free_range_mean_per_1000']:.4f}  "
            f"FR/C={fold_text}"
        )

    print()


print("Output:")
print(outfile)
