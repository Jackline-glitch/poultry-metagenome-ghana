#!/usr/bin/env python3

import csv
import itertools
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

sample_names = [x[0] for x in samples]
commercial = sample_names[:3]
free_range = sample_names[3:]

resdir = Path("results/resistome/abricate_resfinder")
context_file = Path(
    "results/mobilome/analysis/"
    "ResFinder_geNomad_plasmid_context.tsv"
)

outdir = Path("results/mobilome/analysis")

# ------------------------------------------------------------
# Load geNomad plasmid-linked ARG records
# ------------------------------------------------------------

plasmid_records = {s: [] for s in sample_names}

with open(context_file, newline="") as f:
    reader = csv.DictReader(f, delimiter="\t")

    for r in reader:
        plasmid_records[r["Sample"]].append(r)


rows = []

for sample, group in samples:

    resfile = resdir / f"{sample}.resfinder.tsv"

    all_args = []

    with open(resfile, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")

        for r in reader:
            all_args.append(r)

    p = plasmid_records[sample]

    total_hits = len(all_args)
    plasmid_hits = len(p)

    total_unique_genes = len(
        set(r["GENE"] for r in all_args)
    )

    plasmid_unique_genes = len(
        set(r["ARG"] for r in p)
    )

    total_arg_contigs = len(
        set(r["SEQUENCE"] for r in all_args)
    )

    plasmid_arg_contigs = len(
        set(r["Contig"] for r in p)
    )

    proportion = (
        plasmid_hits / total_hits
        if total_hits else 0
    )

    rows.append({
        "Sample": sample,
        "Group": group,
        "Total_ResFinder_hits": total_hits,
        "Plasmid_ARG_hits": plasmid_hits,
        "Fraction_ARG_hits_on_plasmid_contigs":
            proportion,
        "Total_unique_ARG_labels":
            total_unique_genes,
        "Unique_ARG_labels_on_plasmid_contigs":
            plasmid_unique_genes,
        "Total_ARG_bearing_contigs":
            total_arg_contigs,
        "ARG_bearing_plasmid_contigs":
            plasmid_arg_contigs,
    })


outfile = (
    outdir /
    "geNomad_plasmid_ARG_sample_summary.tsv"
)

with open(outfile, "w", newline="") as f:

    writer = csv.DictWriter(
        f,
        fieldnames=rows[0].keys(),
        delimiter="\t"
    )

    writer.writeheader()
    writer.writerows(rows)


print("===== PLASMID-ASSOCIATED ARG SUMMARY =====")
print()

for r in rows:

    print(
        f"{r['Sample']:10s} "
        f"total_ARG_hits={r['Total_ResFinder_hits']:3d}  "
        f"plasmid_ARG_hits={r['Plasmid_ARG_hits']:3d}  "
        f"fraction={r['Fraction_ARG_hits_on_plasmid_contigs']:.3f}  "
        f"ARG_plasmid_contigs={r['ARG_bearing_plasmid_contigs']:3d}"
    )


# ------------------------------------------------------------
# Exact 3-vs-3 comparison of fraction plasmid-associated
# ------------------------------------------------------------

vals = {
    r["Sample"]:
        r["Fraction_ARG_hits_on_plasmid_contigs"]
    for r in rows
}

obs = abs(
    statistics.mean(vals[s] for s in commercial)
    -
    statistics.mean(vals[s] for s in free_range)
)

extreme = 0
total = 0

for combination in itertools.combinations(
    sample_names, 3
):

    a = set(combination)

    x = [
        vals[s]
        for s in sample_names
        if s in a
    ]

    y = [
        vals[s]
        for s in sample_names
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


print()
print("===== GROUP COMPARISON =====")

print(
    "Commercial mean fraction = "
    f"{statistics.mean(vals[s] for s in commercial):.3f}"
)

print(
    "Free-range mean fraction = "
    f"{statistics.mean(vals[s] for s in free_range):.3f}"
)

print(
    "Exact two-sided P = "
    f"{extreme/total:.3f}"
)

print()
print("Output:", outfile)
