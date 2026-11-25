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

root = Path("results/resistome/kma_resfinder")
outdir = Path("results/resistome/analysis")
outdir.mkdir(parents=True, exist_ok=True)

MIN_ID = 90.0
MIN_COV = 80.0

best = {}
all_filtered = []

for sample, group in samples:

    infile = root / sample / f"{sample}.res"

    with open(infile) as f:
        reader = csv.DictReader(f, delimiter="\t")

        for r in reader:

            tid = float(r["Template_Identity"])
            tcov = float(r["Template_Coverage"])
            depth = float(r["Depth"])

            if tid < MIN_ID or tcov < MIN_COV:
                continue

            template = r["#Template"]

            parts = template.split("~~~")

            raw_gene = parts[1] if len(parts) >= 2 else template

            # Database-copy suffix:
            # mph(A)_1 -> mph(A)
            # sul2_2 -> sul2
            # blaTEM-116_1 -> blaTEM-116
            gene = re.sub(r"_\d+$", "", raw_gene)

            rec = {
                "Sample": sample,
                "Group": group,
                "Gene": gene,
                "Raw_template_gene": raw_gene,
                "Template": template,
                "Template_Identity": tid,
                "Template_Coverage": tcov,
                "Depth": depth,
                "Score": float(r["Score"]),
                "q_value": r["q_value"],
                "p_value": r["p_value"],
            }

            all_filtered.append(rec)

            key = (sample, gene)

            # Keep strongest representative for duplicate references
            if key not in best:
                best[key] = rec
            else:
                old = best[key]

                new_rank = (
                    rec["Depth"],
                    rec["Template_Coverage"],
                    rec["Template_Identity"]
                )

                old_rank = (
                    old["Depth"],
                    old["Template_Coverage"],
                    old["Template_Identity"]
                )

                if new_rank > old_rank:
                    best[key] = rec

# -----------------------
# Best-hit table
# -----------------------

bestfile = outdir / "KMA_ResFinder_best_gene_hits.tsv"

fields = [
    "Sample","Group","Gene","Raw_template_gene",
    "Template_Identity","Template_Coverage",
    "Depth","Score","Template","q_value","p_value"
]

with open(bestfile, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
    w.writeheader()

    for key in sorted(best):
        w.writerow({k: best[key][k] for k in fields})

# -----------------------
# Matrices
# -----------------------

genes = sorted(set(r["Gene"] for r in best.values()))

depthfile = outdir / "KMA_ResFinder_gene_depth_matrix.tsv"
presencefile = outdir / "KMA_ResFinder_gene_presence_absence_matrix.tsv"

with open(depthfile, "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["Gene"] + [s for s,g in samples])

    for gene in genes:
        row = [gene]
        for sample, group in samples:
            rec = best.get((sample, gene))
            row.append(rec["Depth"] if rec else 0)
        w.writerow(row)

with open(presencefile, "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["Gene"] + [s for s,g in samples])

    for gene in genes:
        row = [gene]
        for sample, group in samples:
            row.append(1 if (sample, gene) in best else 0)
        w.writerow(row)

# -----------------------
# Sample summary
# -----------------------

print("===== FILTERED KMA RESFINDER SUMMARY =====")
print(f"Thresholds: identity >= {MIN_ID}%, coverage >= {MIN_COV}%")
print()

for sample, group in samples:

    recs = [r for (s,g),r in best.items() if s == sample]

    print(
        f"{sample:10s} {group:11s} "
        f"genes={len(recs):3d} "
        f"total_best_depth={sum(r['Depth'] for r in recs):.2f}"
    )

print()
print("Unique genes across dataset:", len(genes))

print()
print("===== KEY TARGETS =====")

for gene in ["mph(A)", "blaTEM-116"]:
    print()
    print(gene)

    for sample, group in samples:
        r = best.get((sample, gene))

        if r:
            print(
                f"  {sample} {group:11s} "
                f"depth={r['Depth']:.2f} "
                f"id={r['Template_Identity']:.2f}% "
                f"cov={r['Template_Coverage']:.2f}%"
            )
        else:
            print(f"  {sample} {group:11s} absent")
