#!/usr/bin/env python3

import csv
import itertools
import statistics
from pathlib import Path

samples = [
    ("GHJTC01A", "Commercial", 15428031),
    ("GHJTC02A", "Commercial", 16711158),
    ("GHJTC03A", "Commercial", 17333496),
    ("GHJTF01A", "Free_range", 15176450),
    ("GHJTF02A", "Free_range", 17564604),
    ("GHJTF03A", "Free_range", 19085394),
]

sample_names = [x[0] for x in samples]

matrix_file = Path(
    "results/resistome/analysis/"
    "KMA_ResFinder_gene_depth_matrix.tsv"
)

outdir = Path("results/resistome/analysis")
outdir.mkdir(parents=True, exist_ok=True)

# --------------------------------------------------
# Load KMA depth matrix
# --------------------------------------------------

genes = []
depth = {}

with open(matrix_file, newline="") as f:
    reader = csv.DictReader(f, delimiter="\t")

    for r in reader:
        gene = r["Gene"]
        genes.append(gene)

        for sample in sample_names:
            depth[(gene, sample)] = float(r[sample])

# --------------------------------------------------
# Sample totals
# --------------------------------------------------

total_depth = {}
richness = {}

for sample, group, pairs in samples:

    vals = [depth[(gene, sample)] for gene in genes]

    total_depth[sample] = sum(vals)
    richness[sample] = sum(v > 0 for v in vals)

# --------------------------------------------------
# Library-size-normalized matrix
# KMA depth per million host-depleted read pairs
# --------------------------------------------------

norm_file = outdir / \
    "KMA_ResFinder_depth_per_million_pairs.tsv"

with open(norm_file, "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")

    w.writerow(["Gene"] + sample_names)

    for gene in genes:
        row = [gene]

        for sample, group, pairs in samples:
            million_pairs = pairs / 1_000_000
            value = depth[(gene, sample)] / million_pairs
            row.append(f"{value:.8f}")

        w.writerow(row)

# --------------------------------------------------
# Within-resistome relative abundance matrix
# Values sum to 1 in each sample
# --------------------------------------------------

relative_file = outdir / \
    "KMA_ResFinder_relative_abundance_matrix.tsv"

with open(relative_file, "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")

    w.writerow(["Gene"] + sample_names)

    for gene in genes:
        row = [gene]

        for sample, group, pairs in samples:
            if total_depth[sample] > 0:
                value = depth[(gene, sample)] / total_depth[sample]
            else:
                value = 0

            row.append(f"{value:.10f}")

        w.writerow(row)

# --------------------------------------------------
# Sample-level metrics
# --------------------------------------------------

metrics = []

for sample, group, pairs in samples:

    million_pairs = pairs / 1_000_000

    normalized_total = \
        total_depth[sample] / million_pairs

    metrics.append({
        "Sample": sample,
        "Group": group,
        "Host_removed_pairs": pairs,
        "ARG_richness": richness[sample],
        "Total_KMA_depth": total_depth[sample],
        "Total_depth_per_million_pairs":
            normalized_total
    })

metrics_file = outdir / \
    "KMA_ResFinder_sample_metrics.tsv"

with open(metrics_file, "w", newline="") as f:

    fields = [
        "Sample",
        "Group",
        "Host_removed_pairs",
        "ARG_richness",
        "Total_KMA_depth",
        "Total_depth_per_million_pairs",
    ]

    w = csv.DictWriter(
        f,
        fieldnames=fields,
        delimiter="\t"
    )

    w.writeheader()

    for r in metrics:
        w.writerow(r)

# --------------------------------------------------
# Exact two-sided 3-vs-3 permutation test
# --------------------------------------------------

def exact_perm(values):

    commercial = sample_names[:3]
    observed = abs(
        statistics.mean(values[s] for s in commercial)
        -
        statistics.mean(
            values[s] for s in sample_names[3:]
        )
    )

    extreme = 0
    total = 0

    for chosen in itertools.combinations(sample_names, 3):

        chosen = set(chosen)

        a = [values[s] for s in sample_names if s in chosen]
        b = [values[s] for s in sample_names if s not in chosen]

        diff = abs(
            statistics.mean(a) -
            statistics.mean(b)
        )

        total += 1

        if diff >= observed - 1e-12:
            extreme += 1

    return extreme / total

normalized_totals = {
    r["Sample"]: r["Total_depth_per_million_pairs"]
    for r in metrics
}

richness_values = {
    r["Sample"]: r["ARG_richness"]
    for r in metrics
}

# --------------------------------------------------
# Print report
# --------------------------------------------------

print("===== NORMALIZED RESISTOME METRICS =====")
print()

for r in metrics:

    print(
        f"{r['Sample']:10s} "
        f"{r['Group']:11s} "
        f"richness={r['ARG_richness']:3d} "
        f"total_depth={r['Total_KMA_depth']:.2f} "
        f"depth_per_M_pairs="
        f"{r['Total_depth_per_million_pairs']:.2f}"
    )

commercial_norm = [
    normalized_totals[s]
    for s in sample_names[:3]
]

free_norm = [
    normalized_totals[s]
    for s in sample_names[3:]
]

commercial_rich = [
    richness_values[s]
    for s in sample_names[:3]
]

free_rich = [
    richness_values[s]
    for s in sample_names[3:]
]

print()
print("===== GROUP SUMMARY =====")

print(
    "Normalized ARG depth:"
)
print(
    f"  Commercial mean = "
    f"{statistics.mean(commercial_norm):.2f}"
)
print(
    f"  Free-range mean = "
    f"{statistics.mean(free_norm):.2f}"
)
print(
    f"  Fold difference = "
    f"{statistics.mean(commercial_norm) / statistics.mean(free_norm):.2f}"
)
print(
    f"  Exact two-sided permutation P = "
    f"{exact_perm(normalized_totals):.3f}"
)

print()

print(
    "ARG richness:"
)
print(
    f"  Commercial mean = "
    f"{statistics.mean(commercial_rich):.2f}"
)
print(
    f"  Free-range mean = "
    f"{statistics.mean(free_rich):.2f}"
)
print(
    f"  Exact two-sided permutation P = "
    f"{exact_perm(richness_values):.3f}"
)

print()
print("Files written:")
print(metrics_file)
print(norm_file)
print(relative_file)
