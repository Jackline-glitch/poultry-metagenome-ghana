#!/usr/bin/env python3

import csv
import re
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

commercial = [x[0] for x in samples[:3]]
free_range = [x[0] for x in samples[3:]]
sample_names = [x[0] for x in samples]

indir = Path("results/virulome/abricate_vfdb")
outdir = Path("results/virulome/analysis")
outdir.mkdir(parents=True, exist_ok=True)

best = {}
all_hits = []

def parse_product(product):
    """
    Example:
    (fimH) FimH protein precursor
    [Type 1 fimbriae (VF0221) - Adherence (VFC0001)]
    [Escherichia coli CFT073]
    """

    factor = ""
    category = ""
    vf_id = ""
    vfc_id = ""

    m = re.search(
        r'\[([^\[\]]+?)\s+\((VF\d+)\)\s+-\s+'
        r'([^\[\]]+?)\s+\((VFC\d+)\)\]',
        product
    )

    if m:
        factor = m.group(1).strip()
        vf_id = m.group(2).strip()
        category = m.group(3).strip()
        vfc_id = m.group(4).strip()

    return factor, vf_id, category, vfc_id


# --------------------------------------------------
# Read and collapse duplicate gene hits within sample
# --------------------------------------------------

for sample, group in samples:

    infile = indir / f"{sample}.vfdb.tsv"

    with open(infile, newline="") as f:

        reader = csv.DictReader(f, delimiter="\t")

        for r in reader:

            gene = r["GENE"].strip()

            if not gene:
                continue

            coverage = float(r["%COVERAGE"])
            identity = float(r["%IDENTITY"])

            factor, vf_id, category, vfc_id = \
                parse_product(r["PRODUCT"])

            rec = {
                "Sample": sample,
                "Group": group,
                "Gene": gene,
                "Sequence": r["SEQUENCE"],
                "Start": r["START"],
                "End": r["END"],
                "Strand": r["STRAND"],
                "Coverage": coverage,
                "Identity": identity,
                "Accession": r["ACCESSION"],
                "Product": r["PRODUCT"],
                "Virulence_factor": factor,
                "VF_ID": vf_id,
                "Category": category,
                "VFC_ID": vfc_id,
            }

            all_hits.append(rec)

            key = (sample, gene)

            if key not in best:
                best[key] = rec
            else:
                old = best[key]

                new_rank = (
                    rec["Coverage"],
                    rec["Identity"]
                )

                old_rank = (
                    old["Coverage"],
                    old["Identity"]
                )

                if new_rank > old_rank:
                    best[key] = rec


# --------------------------------------------------
# Master best-hit table
# --------------------------------------------------

master_file = outdir / "VFDB_best_gene_hits.tsv"

fields = [
    "Sample",
    "Group",
    "Gene",
    "Sequence",
    "Start",
    "End",
    "Strand",
    "Coverage",
    "Identity",
    "Accession",
    "Virulence_factor",
    "VF_ID",
    "Category",
    "VFC_ID",
    "Product",
]

with open(master_file, "w", newline="") as f:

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


# --------------------------------------------------
# Gene presence / absence matrix
# --------------------------------------------------

genes = sorted(
    set(r["Gene"] for r in best.values())
)

matrix_file = outdir / \
    "VFDB_gene_presence_absence_matrix.tsv"

with open(matrix_file, "w", newline="") as f:

    w = csv.writer(f, delimiter="\t")

    w.writerow(
        ["Gene"] + sample_names
    )

    for gene in genes:

        row = [gene]

        for sample in sample_names:
            row.append(
                1 if (sample, gene) in best else 0
            )

        w.writerow(row)


# --------------------------------------------------
# Gene prevalence classification
# --------------------------------------------------

prevalence_records = []

for gene in genes:

    cprev = sum(
        (s, gene) in best
        for s in commercial
    )

    fprev = sum(
        (s, gene) in best
        for s in free_range
    )

    total = cprev + fprev

    if total == 6:
        classification = "Core_6_of_6"

    elif cprev == 3 and fprev == 0:
        classification = "Commercial_exclusive_3_of_3"

    elif fprev == 3 and cprev == 0:
        classification = "Free_range_exclusive_3_of_3"

    elif cprev == 3:
        classification = "Commercial_core_not_exclusive"

    elif fprev == 3:
        classification = "Free_range_core_not_exclusive"

    elif total == 1:
        classification = "Singleton"

    elif cprev >= 2 and fprev >= 2:
        classification = "Shared_prevalent"

    else:
        classification = "Other"

    example = next(
        best[(s, gene)]
        for s in sample_names
        if (s, gene) in best
    )

    prevalence_records.append({
        "Gene": gene,
        "Commercial_prevalence": cprev,
        "Free_range_prevalence": fprev,
        "Total_prevalence": total,
        "Classification": classification,
        "Virulence_factor":
            example["Virulence_factor"],
        "VF_ID":
            example["VF_ID"],
        "Category":
            example["Category"],
        "VFC_ID":
            example["VFC_ID"],
    })


prevalence_file = outdir / \
    "VFDB_gene_prevalence.tsv"

prev_fields = [
    "Gene",
    "Commercial_prevalence",
    "Free_range_prevalence",
    "Total_prevalence",
    "Classification",
    "Virulence_factor",
    "VF_ID",
    "Category",
    "VFC_ID",
]

with open(prevalence_file, "w", newline="") as f:

    w = csv.DictWriter(
        f,
        fieldnames=prev_fields,
        delimiter="\t"
    )

    w.writeheader()
    w.writerows(
        sorted(
            prevalence_records,
            key=lambda x: (
                x["Classification"],
                x["Gene"]
            )
        )
    )


# --------------------------------------------------
# Category counts per sample
# Unique genes only
# --------------------------------------------------

category_counts = defaultdict(
    lambda: defaultdict(int)
)

for (sample, gene), rec in best.items():

    category = rec["Category"]

    if not category:
        category = "Unclassified"

    category_counts[category][sample] += 1

category_file = outdir / \
    "VFDB_category_gene_counts.tsv"

with open(category_file, "w", newline="") as f:

    w = csv.writer(f, delimiter="\t")

    w.writerow(
        ["Category"] + sample_names
    )

    for category in sorted(category_counts):

        w.writerow(
            [category] +
            [
                category_counts[category][s]
                for s in sample_names
            ]
        )


# --------------------------------------------------
# Write classification-specific files
# --------------------------------------------------

classes = sorted(
    set(
        r["Classification"]
        for r in prevalence_records
    )
)

for cls in classes:

    outfile = outdir / f"VFDB_{cls}.tsv"

    rows = [
        r for r in prevalence_records
        if r["Classification"] == cls
    ]

    with open(outfile, "w", newline="") as f:

        w = csv.DictWriter(
            f,
            fieldnames=prev_fields,
            delimiter="\t"
        )

        w.writeheader()
        w.writerows(rows)


# --------------------------------------------------
# Console summary
# --------------------------------------------------

print("===== VFDB PREVALENCE SUMMARY =====")
print()

print(
    "Total unique virulence genes across dataset:",
    len(genes)
)

print()

counts = defaultdict(int)

for r in prevalence_records:
    counts[r["Classification"]] += 1

for cls in sorted(counts):
    print(
        f"{cls:35s} {counts[cls]}"
    )

print()
print(
    "===== COMMERCIAL-EXCLUSIVE 3/3 ====="
)

commercial_exclusive = [
    r for r in prevalence_records
    if r["Classification"] ==
    "Commercial_exclusive_3_of_3"
]

if commercial_exclusive:
    for r in commercial_exclusive:
        print(
            f"{r['Gene']:20s} "
            f"{r['Category']:30s} "
            f"{r['Virulence_factor']}"
        )
else:
    print("None")

print()
print(
    "===== FREE-RANGE-EXCLUSIVE 3/3 ====="
)

free_exclusive = [
    r for r in prevalence_records
    if r["Classification"] ==
    "Free_range_exclusive_3_of_3"
]

if free_exclusive:
    for r in free_exclusive:
        print(
            f"{r['Gene']:20s} "
            f"{r['Category']:30s} "
            f"{r['Virulence_factor']}"
        )
else:
    print("None")

print()
print(
    "===== CORE 6/6 ====="
)

core = [
    r for r in prevalence_records
    if r["Classification"] ==
    "Core_6_of_6"
]

for r in core:
    print(
        f"{r['Gene']:20s} "
        f"{r['Category']:30s} "
        f"{r['Virulence_factor']}"
    )

print()
print("Files written:")
print(master_file)
print(matrix_file)
print(prevalence_file)
print(category_file)
