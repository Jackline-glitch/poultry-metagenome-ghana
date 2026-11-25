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

outdir = Path("results/mobilome/analysis")
outdir.mkdir(parents=True, exist_ok=True)


def fasta_bp(path):
    total = 0
    with open(path) as f:
        for line in f:
            if not line.startswith(">"):
                total += len(line.strip())
    return total


def read_summary(path):
    lines = [
        line for line in open(path)
        if line.strip() and not line.startswith("#")
    ]

    reader = csv.DictReader(
        lines,
        delimiter="\t"
    )

    calin = complete = in0 = positive = 0

    for r in reader:
        c = int(r["CALIN"])
        x = int(r["complete"])
        i = int(r["In0"])

        calin += c
        complete += x
        in0 += i

        if c + x + i > 0:
            positive += 1

    return calin, complete, in0, positive


def read_integrons(path):
    lines = [
        line for line in open(path)
        if line.strip() and not line.startswith("#")
    ]

    reader = csv.DictReader(
        lines,
        delimiter="\t"
    )

    counts = {
        "complete": 0,
        "CALIN": 0,
        "In0": 0
    }

    for r in reader:
        if r["type_elt"] != "attC":
            continue

        typ = r["type"]

        if typ in counts:
            counts[typ] += 1

    return counts


rows = []

for sample, group in samples:

    fasta = Path(
        f"results/assembly/filtered/min1000/"
        f"{sample}.min1000.fa"
    )

    base = Path(
        f"results/mobilome/integronfinder/{sample}/"
        f"Results_Integron_Finder_{sample}.min1000"
    )

    summary = base / f"{sample}.min1000.summary"
    integrons = base / f"{sample}.min1000.integrons"

    bp = fasta_bp(fasta)
    mb = bp / 1_000_000

    calin, complete, in0, positive = \
        read_summary(summary)

    attc = read_integrons(integrons)

    total_attc = sum(attc.values())

    row = {
        "Sample": sample,
        "Group": group,
        "Assembly_bp": bp,
        "Assembly_Mb": mb,

        "CALIN": calin,
        "Complete_integrons": complete,
        "In0": in0,
        "IntI_bearing_structures": complete + in0,
        "Positive_contigs": positive,

        "CALIN_attC": attc["CALIN"],
        "Complete_attC": attc["complete"],
        "In0_attC": attc["In0"],
        "Total_attC": total_attc,

        "CALIN_per_Mb":
            calin / mb,

        "Complete_integrons_per_Mb":
            complete / mb,

        "In0_per_Mb":
            in0 / mb,

        "IntI_bearing_per_Mb":
            (complete + in0) / mb,

        "CALIN_attC_per_Mb":
            attc["CALIN"] / mb,

        "Complete_attC_per_Mb":
            attc["complete"] / mb,

        "Total_attC_per_Mb":
            total_attc / mb,
    }

    rows.append(row)


sample_file = (
    outdir /
    "IntegronFinder_sample_metrics.tsv"
)

with open(sample_file, "w", newline="") as f:

    writer = csv.DictWriter(
        f,
        fieldnames=rows[0].keys(),
        delimiter="\t"
    )

    writer.writeheader()
    writer.writerows(rows)


values = {
    metric: {
        r["Sample"]: r[metric]
        for r in rows
    }
    for metric in [
        "CALIN_per_Mb",
        "Complete_integrons_per_Mb",
        "In0_per_Mb",
        "IntI_bearing_per_Mb",
        "CALIN_attC_per_Mb",
        "Complete_attC_per_Mb",
        "Total_attC_per_Mb",
    ]
}


def exact_perm(vals):

    obs = abs(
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

    for combination in itertools.combinations(
        sample_names, 3
    ):

        group_a = set(combination)

        a = [
            vals[s]
            for s in sample_names
            if s in group_a
        ]

        b = [
            vals[s]
            for s in sample_names
            if s not in group_a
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


comparison = []

for metric, vals in values.items():

    cmean = statistics.mean(
        vals[s] for s in commercial
    )

    fmean = statistics.mean(
        vals[s] for s in free_range
    )

    comparison.append({
        "Metric": metric,
        "Commercial_mean": cmean,
        "Free_range_mean": fmean,
        "Difference_C_minus_FR":
            cmean - fmean,
        "Cliffs_delta":
            cliffs_delta(vals),
        "Exact_two_sided_P":
            exact_perm(vals),
    })


group_file = (
    outdir /
    "IntegronFinder_group_comparison.tsv"
)

with open(group_file, "w", newline="") as f:

    writer = csv.DictWriter(
        f,
        fieldnames=comparison[0].keys(),
        delimiter="\t"
    )

    writer.writeheader()
    writer.writerows(comparison)


print("===== SAMPLE METRICS =====")
print()

for r in rows:

    print(
        f"{r['Sample']:10s} "
        f"Mb={r['Assembly_Mb']:.2f}  "
        f"complete={r['Complete_integrons']:2d} "
        f"({r['Complete_integrons_per_Mb']:.4f}/Mb)  "
        f"In0={r['In0']:2d} "
        f"({r['In0_per_Mb']:.4f}/Mb)  "
        f"CALIN={r['CALIN']:3d} "
        f"({r['CALIN_per_Mb']:.4f}/Mb)  "
        f"attC={r['Total_attC']:3d} "
        f"({r['Total_attC_per_Mb']:.4f}/Mb)"
    )


print()
print("===== COMMERCIAL vs FREE-RANGE =====")
print()

for r in comparison:

    print(
        f"{r['Metric']:28s} "
        f"C={r['Commercial_mean']:.4f}  "
        f"FR={r['Free_range_mean']:.4f}  "
        f"delta={r['Cliffs_delta']:.3f}  "
        f"P={r['Exact_two_sided_P']:.3f}"
    )


print()
print("Files written:")
print(sample_file)
print(group_file)
