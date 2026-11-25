#!/usr/bin/env python3

import csv
from collections import defaultdict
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

analysis = Path("results/resistome/analysis")

count_file = analysis / "CARD_ARO_hit_count_matrix.tsv"
annotation_file = analysis / "CARD_ARO_annotations.tsv"

# -------------------------------------------------------
# Read annotations
# -------------------------------------------------------

annotations = {}

with open(annotation_file, newline="") as f:
    reader = csv.DictReader(f, delimiter="\t")

    for r in reader:
        annotations[r["ARO"]] = r

# -------------------------------------------------------
# Read count matrix
# -------------------------------------------------------

records = []

with open(count_file, newline="") as f:
    reader = csv.DictReader(f, delimiter="\t")

    for r in reader:

        aro = r["ARO"]

        counts = {
            s: int(r[s])
            for s in samples
        }

        present = {
            s: int(counts[s] > 0)
            for s in samples
        }

        c_prev = sum(present[s] for s in commercial)
        f_prev = sum(present[s] for s in free_range)
        total_prev = c_prev + f_prev

        # Classification
        if total_prev == 6:
            category = "Core_6_of_6"

        elif c_prev == 3 and f_prev == 0:
            category = "Commercial_exclusive_3_of_3"

        elif c_prev == 0 and f_prev == 3:
            category = "Free_range_exclusive_3_of_3"

        elif c_prev == 3 and f_prev < 3:
            category = "Commercial_core_not_exclusive"

        elif f_prev == 3 and c_prev < 3:
            category = "Free_range_core_not_exclusive"

        elif total_prev >= 4:
            category = "Shared_prevalent"

        elif total_prev == 1:
            category = "Singleton"

        else:
            category = "Other"

        ann = annotations.get(aro, {})

        record = {
            "ARO": aro,
            "Best_Hit_ARO": ann.get("Best_Hit_ARO", ""),
            "Model_type": ann.get("Model_type", ""),
            "Drug_Class": ann.get("Drug_Class", ""),
            "Resistance_Mechanism":
                ann.get("Resistance_Mechanism", ""),
            "AMR_Gene_Family":
                ann.get("AMR_Gene_Family", ""),
            "Commercial_prevalence": c_prev,
            "Free_range_prevalence": f_prev,
            "Total_prevalence": total_prev,
            "Category": category,
        }

        for s in samples:
            record[s] = counts[s]

        records.append(record)

# -------------------------------------------------------
# Write full prevalence table
# -------------------------------------------------------

out = analysis / "CARD_ARO_prevalence_classification.tsv"

fields = [
    "ARO",
    "Best_Hit_ARO",
    "Model_type",
    "Drug_Class",
    "Resistance_Mechanism",
    "AMR_Gene_Family",
    "Commercial_prevalence",
    "Free_range_prevalence",
    "Total_prevalence",
    "Category",
] + samples

with open(out, "w", newline="") as f:
    writer = csv.DictWriter(
        f,
        fieldnames=fields,
        delimiter="\t"
    )

    writer.writeheader()
    writer.writerows(records)

# -------------------------------------------------------
# Write category-specific tables
# -------------------------------------------------------

categories = [
    "Core_6_of_6",
    "Commercial_exclusive_3_of_3",
    "Free_range_exclusive_3_of_3",
    "Commercial_core_not_exclusive",
    "Free_range_core_not_exclusive",
]

for category in categories:

    subset = [
        r for r in records
        if r["Category"] == category
    ]

    outfile = analysis / f"CARD_{category}.tsv"

    with open(outfile, "w", newline="") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=fields,
            delimiter="\t"
        )

        writer.writeheader()
        writer.writerows(subset)

# -------------------------------------------------------
# Summary
# -------------------------------------------------------

summary = defaultdict(int)

for r in records:
    summary[r["Category"]] += 1

print("===== CARD RESISTOME PREVALENCE SUMMARY =====")
print("Total unique AROs:", len(records))

for category in sorted(summary):
    print(f"{category}: {summary[category]}")

print()
print("Commercial-exclusive 3/3:",
      summary["Commercial_exclusive_3_of_3"])

print("Free-range-exclusive 3/3:",
      summary["Free_range_exclusive_3_of_3"])

print("Core across all six:",
      summary["Core_6_of_6"])

