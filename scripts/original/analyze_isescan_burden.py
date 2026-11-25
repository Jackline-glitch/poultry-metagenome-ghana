#!/usr/bin/env python3

import csv
import itertools
import statistics
from pathlib import Path
from collections import Counter, defaultdict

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

assembly_dir = Path(
    "results/assembly/filtered/min1000"
)

isescan_dir = Path(
    "results/mobilome/isescan_min1000"
)

outdir = Path(
    "results/mobilome/analysis"
)

outdir.mkdir(
    parents=True,
    exist_ok=True
)

# ------------------------------------------------------------
# FASTA total length
# ------------------------------------------------------------

def fasta_stats(path):

    nseq = 0
    total_bp = 0
    current_len = 0

    with open(path) as f:

        for line in f:

            if line.startswith(">"):

                if nseq > 0:
                    total_bp += current_len

                nseq += 1
                current_len = 0

            else:
                current_len += len(
                    line.strip()
                )

        if nseq > 0:
            total_bp += current_len

    return nseq, total_bp


# ------------------------------------------------------------
# Exact 3-vs-3 permutation test
# ------------------------------------------------------------

def exact_perm(values):

    obs = abs(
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

        if diff >= obs - 1e-12:
            extreme += 1

        total += 1

    return extreme / total


def cliffs_delta(a, b):

    gt = 0
    lt = 0

    for x in a:
        for y in b:

            if x > y:
                gt += 1
            elif x < y:
                lt += 1

    return (
        gt - lt
    ) / (
        len(a) * len(b)
    )


# ------------------------------------------------------------
# Parse assemblies and ISEScan
# ------------------------------------------------------------

records = []
family_counts = defaultdict(Counter)
all_families = set()

for sample, group in samples:

    fasta = (
        assembly_dir /
        f"{sample}.min1000.fa"
    )

    tsv = (
        isescan_dir /
        sample /
        "min1000" /
        f"{sample}.min1000.fa.tsv"
    )

    if not fasta.exists():
        raise FileNotFoundError(
            fasta
        )

    if not tsv.exists():
        raise FileNotFoundError(
            tsv
        )

    ncontigs, assembly_bp = \
        fasta_stats(fasta)

    is_count = 0
    is_bp = 0
    families = set()

    with open(tsv, newline="") as f:

        reader = csv.DictReader(
            f,
            delimiter="\t"
        )

        for r in reader:

            family = r["family"].strip()

            is_len = int(
                float(r["isLen"])
            )

            is_count += 1
            is_bp += is_len

            families.add(
                family
            )

            family_counts[sample][
                family
            ] += 1

            all_families.add(
                family
            )

    assembly_mb = (
        assembly_bp / 1_000_000
    )

    density = (
        is_count / assembly_mb
    )

    pct_is = (
        100 * is_bp / assembly_bp
    )

    records.append({
        "Sample": sample,
        "Group": group,
        "Contigs_ge_1kb":
            ncontigs,
        "Assembly_bp":
            assembly_bp,
        "Assembly_Mb":
            assembly_mb,
        "Complete_IS":
            is_count,
        "IS_bp":
            is_bp,
        "IS_copies_per_Mb":
            density,
        "Percent_assembly_IS":
            pct_is,
        "IS_family_richness":
            len(families),
    })


# ------------------------------------------------------------
# Write sample metrics
# ------------------------------------------------------------

metrics_file = (
    outdir /
    "ISEScan_sample_metrics.tsv"
)

fields = [
    "Sample",
    "Group",
    "Contigs_ge_1kb",
    "Assembly_bp",
    "Assembly_Mb",
    "Complete_IS",
    "IS_bp",
    "IS_copies_per_Mb",
    "Percent_assembly_IS",
    "IS_family_richness",
]

with open(
    metrics_file,
    "w",
    newline=""
) as f:

    w = csv.DictWriter(
        f,
        fieldnames=fields,
        delimiter="\t"
    )

    w.writeheader()
    w.writerows(records)


# ------------------------------------------------------------
# Family matrices
# ------------------------------------------------------------

families = sorted(
    all_families
)

raw_matrix = (
    outdir /
    "ISEScan_family_copy_matrix.tsv"
)

norm_matrix = (
    outdir /
    "ISEScan_family_copies_per_Mb.tsv"
)

assembly_mb_lookup = {
    r["Sample"]: r["Assembly_Mb"]
    for r in records
}

with open(
    raw_matrix,
    "w",
    newline=""
) as f:

    w = csv.writer(
        f,
        delimiter="\t"
    )

    w.writerow(
        ["Family"] + sample_names
    )

    for fam in families:

        w.writerow(
            [fam] +
            [
                family_counts[s][fam]
                for s in sample_names
            ]
        )


with open(
    norm_matrix,
    "w",
    newline=""
) as f:

    w = csv.writer(
        f,
        delimiter="\t"
    )

    w.writerow(
        ["Family"] + sample_names
    )

    for fam in families:

        w.writerow(
            [fam] +
            [
                family_counts[s][fam]
                /
                assembly_mb_lookup[s]
                for s in sample_names
            ]
        )


# ------------------------------------------------------------
# Group comparisons
# ------------------------------------------------------------

metrics = {}

for key in [
    "Complete_IS",
    "IS_copies_per_Mb",
    "Percent_assembly_IS",
    "IS_family_richness",
]:

    metrics[key] = {
        r["Sample"]: r[key]
        for r in records
    }


print(
    "===== ISESCAN SAMPLE METRICS ====="
)

print()

print(
    "Sample\tGroup\tAssembly_Mb\t"
    "IS_count\tIS_per_Mb\t"
    "Pct_IS\tFamily_richness"
)

for r in records:

    print(
        f"{r['Sample']}\t"
        f"{r['Group']}\t"
        f"{r['Assembly_Mb']:.2f}\t"
        f"{r['Complete_IS']}\t"
        f"{r['IS_copies_per_Mb']:.3f}\t"
        f"{r['Percent_assembly_IS']:.4f}\t"
        f"{r['IS_family_richness']}"
    )


print()
print(
    "===== GROUP COMPARISONS ====="
)

for key, values in metrics.items():

    cvals = [
        values[s]
        for s in commercial
    ]

    fvals = [
        values[s]
        for s in free_range
    ]

    cmean = statistics.mean(
        cvals
    )

    fmean = statistics.mean(
        fvals
    )

    delta = cliffs_delta(
        cvals,
        fvals
    )

    p = exact_perm(
        values
    )

    print()
    print(key)

    print(
        f"  Commercial mean = "
        f"{cmean:.4f}"
    )

    print(
        f"  Free-range mean = "
        f"{fmean:.4f}"
    )

    print(
        f"  Cliff's delta = "
        f"{delta:.3f}"
    )

    print(
        f"  Exact two-sided P = "
        f"{p:.3f}"
    )


# ------------------------------------------------------------
# Overall dominant IS families
# ------------------------------------------------------------

overall = Counter()

for sample in sample_names:
    overall.update(
        family_counts[sample]
    )

print()
print(
    "===== DOMINANT IS FAMILIES ====="
)

print()

print(
    "Family\tTotal_copies\t"
    "Commercial_copies\t"
    "Free_range_copies"
)

for fam, total in overall.most_common(20):

    ctotal = sum(
        family_counts[s][fam]
        for s in commercial
    )

    ftotal = sum(
        family_counts[s][fam]
        for s in free_range
    )

    print(
        f"{fam}\t"
        f"{total}\t"
        f"{ctotal}\t"
        f"{ftotal}"
    )


print()
print(
    "Total distinct IS families:",
    len(families)
)

print()
print("Files written:")
print(metrics_file)
print(raw_matrix)
print(norm_matrix)
