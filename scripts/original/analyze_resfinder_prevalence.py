#!/usr/bin/env python3

import csv
import re
from collections import defaultdict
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

root = Path("results/resistome/abricate_resfinder")
outdir = Path("results/resistome/analysis")
outdir.mkdir(parents=True, exist_ok=True)

hits = []
gene_counts = defaultdict(lambda: defaultdict(int))
annotations = {}

for sample, group in samples:

    path = root / f"{sample}.resfinder.tsv"

    with open(path, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")

        for r in reader:

            raw_gene = r["GENE"]

            # Collapse ResFinder database sequence suffix:
            # mph(A)_2 -> mph(A)
            # tet(44)_1 -> tet(44)
            # blaTEM-116_1 -> blaTEM-116
            gene = re.sub(r"_\d+$", "", raw_gene)

            hit = {
                "Sample": sample,
                "Group": group,
                "Gene": gene,
                "Raw_Gene": raw_gene,
                "Contig": r["SEQUENCE"],
                "Start": r["START"],
                "End": r["END"],
                "Strand": r["STRAND"],
                "Coverage": r["%COVERAGE"],
                "Identity": r["%IDENTITY"],
                "Accession": r["ACCESSION"],
                "Product": r["PRODUCT"],
                "Resistance": r.get("RESISTANCE", ""),
            }

            hits.append(hit)
            gene_counts[gene][sample] += 1

            annotations.setdefault(gene, {
                "Product": r["PRODUCT"],
                "Resistance": r.get("RESISTANCE", "")
            })

# --------------------------------------------------
# Master hit table
# --------------------------------------------------

master = outdir / "ResFinder_master_hits.tsv"

with open(master, "w", newline="") as f:
    fields = [
        "Sample","Group","Gene","Raw_Gene","Contig",
        "Start","End","Strand","Coverage","Identity",
        "Accession","Product","Resistance"
    ]

    w = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
    w.writeheader()
    w.writerows(hits)

# --------------------------------------------------
# Prevalence classification
# --------------------------------------------------

records = []

for gene in sorted(gene_counts):

    cp = sum(gene_counts[gene][s] > 0 for s in commercial)
    fp = sum(gene_counts[gene][s] > 0 for s in free_range)
    tp = cp + fp

    if tp == 6:
        category = "Core_6_of_6"
    elif cp == 3 and fp == 0:
        category = "Commercial_exclusive_3_of_3"
    elif cp == 0 and fp == 3:
        category = "Free_range_exclusive_3_of_3"
    elif cp == 3 and fp < 3:
        category = "Commercial_core_not_exclusive"
    elif fp == 3 and cp < 3:
        category = "Free_range_core_not_exclusive"
    elif tp >= 4:
        category = "Shared_prevalent"
    elif tp == 1:
        category = "Singleton"
    else:
        category = "Other"

    rec = {
        "Gene": gene,
        "Product": annotations[gene]["Product"],
        "Resistance": annotations[gene]["Resistance"],
        "Commercial_prevalence": cp,
        "Free_range_prevalence": fp,
        "Total_prevalence": tp,
        "Category": category,
    }

    for sample, group in samples:
        rec[sample] = gene_counts[gene][sample]

    records.append(rec)

fields = [
    "Gene","Product","Resistance",
    "Commercial_prevalence",
    "Free_range_prevalence",
    "Total_prevalence",
    "Category",
] + [x[0] for x in samples]

outfile = outdir / "ResFinder_gene_prevalence.tsv"

with open(outfile, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
    w.writeheader()
    w.writerows(records)

# --------------------------------------------------
# Category files
# --------------------------------------------------

for category in [
    "Core_6_of_6",
    "Commercial_exclusive_3_of_3",
    "Free_range_exclusive_3_of_3"
]:
    subset = [r for r in records if r["Category"] == category]

    path = outdir / f"ResFinder_{category}.tsv"

    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(subset)

# --------------------------------------------------
# Print summary
# --------------------------------------------------

cats = defaultdict(int)

for r in records:
    cats[r["Category"]] += 1

print("===== RESFINDER PREVALENCE SUMMARY =====")
print("Unique acquired ARGs:", len(records))

for k in sorted(cats):
    print(f"{k}: {cats[k]}")

print()
print("===== COMMERCIAL 3/3 vs 0/3 =====")
for r in records:
    if r["Category"] == "Commercial_exclusive_3_of_3":
        print(r["Gene"])

print()
print("===== FREE-RANGE 3/3 vs 0/3 =====")
for r in records:
    if r["Category"] == "Free_range_exclusive_3_of_3":
        print(r["Gene"])
