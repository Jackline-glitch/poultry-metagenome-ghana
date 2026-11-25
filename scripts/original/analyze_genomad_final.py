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


rows = []

for sample, group in samples:

    assembly = Path(
        f"results/assembly/filtered/min1000/"
        f"{sample}.min1000.fa"
    )

    base = Path(
        f"results/mobilome/genomad/{sample}"
    )

    virus_file = (
        base /
        f"{sample}.min1000_summary/"
        f"{sample}.min1000_virus_summary.tsv"
    )

    plasmid_file = (
        base /
        f"{sample}.min1000_summary/"
        f"{sample}.min1000_plasmid_summary.tsv"
    )

    raw_provirus_file = (
        base /
        f"{sample}.min1000_find_proviruses/"
        f"{sample}.min1000_provirus.tsv"
    )

    assembly_bp = fasta_bp(assembly)
    assembly_mb = assembly_bp / 1_000_000

    # ---------------------------------------------------------
    # Raw provirus edge status
    # ---------------------------------------------------------
    edge_status = {}

    with open(raw_provirus_file, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")

        for r in reader:
            edge_status[r["seq_name"]] = r["in_seq_edge"]

    # ---------------------------------------------------------
    # Final virus calls
    # ---------------------------------------------------------
    viruses = 0
    virus_bp = 0

    free_viruses = 0
    free_virus_bp = 0

    proviruses = 0
    provirus_bp = 0

    provirus_edge = 0
    provirus_internal = 0
    provirus_unmatched = 0

    with open(virus_file, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")

        for r in reader:

            length = int(r["length"])

            viruses += 1
            virus_bp += length

            if r["topology"] == "Provirus":

                proviruses += 1
                provirus_bp += length

                status = edge_status.get(
                    r["seq_name"]
                )

                if status == "True":
                    provirus_edge += 1

                elif status == "False":
                    provirus_internal += 1

                else:
                    provirus_unmatched += 1

            else:

                free_viruses += 1
                free_virus_bp += length

    # ---------------------------------------------------------
    # Final plasmid calls
    # ---------------------------------------------------------
    plasmids = 0
    plasmid_bp = 0

    with open(plasmid_file, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")

        for r in reader:

            plasmids += 1
            plasmid_bp += int(r["length"])

    row = {
        "Sample": sample,
        "Group": group,

        "Assembly_bp": assembly_bp,
        "Assembly_Mb": assembly_mb,

        "Virus_sequences": viruses,
        "Virus_bp": virus_bp,

        "Nonintegrated_virus_sequences":
            free_viruses,
        "Nonintegrated_virus_bp":
            free_virus_bp,

        "Proviruses": proviruses,
        "Provirus_bp": provirus_bp,
        "Internal_proviruses":
            provirus_internal,
        "Edge_proviruses":
            provirus_edge,
        "Unmatched_proviruses":
            provirus_unmatched,

        "Plasmid_sequences": plasmids,
        "Plasmid_bp": plasmid_bp,

        "Virus_sequences_per_Mb":
            viruses / assembly_mb,

        "Virus_bp_per_Mb":
            virus_bp / assembly_mb,

        "Nonintegrated_virus_per_Mb":
            free_viruses / assembly_mb,

        "Proviruses_per_Mb":
            proviruses / assembly_mb,

        "Provirus_bp_per_Mb":
            provirus_bp / assembly_mb,

        "Internal_proviruses_per_Mb":
            provirus_internal / assembly_mb,

        "Plasmid_sequences_per_Mb":
            plasmids / assembly_mb,

        "Plasmid_bp_per_Mb":
            plasmid_bp / assembly_mb,
    }

    rows.append(row)


sample_file = (
    outdir /
    "geNomad_sample_metrics.tsv"
)

with open(sample_file, "w", newline="") as f:

    writer = csv.DictWriter(
        f,
        fieldnames=rows[0].keys(),
        delimiter="\t"
    )

    writer.writeheader()
    writer.writerows(rows)


metrics = [
    "Virus_sequences_per_Mb",
    "Virus_bp_per_Mb",
    "Nonintegrated_virus_per_Mb",
    "Proviruses_per_Mb",
    "Provirus_bp_per_Mb",
    "Internal_proviruses_per_Mb",
    "Plasmid_sequences_per_Mb",
    "Plasmid_bp_per_Mb",
]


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

    for combination in itertools.combinations(
        sample_names,
        3
    ):

        a_names = set(combination)

        a = [
            vals[s]
            for s in sample_names
            if s in a_names
        ]

        b = [
            vals[s]
            for s in sample_names
            if s not in a_names
        ]

        diff = abs(
            statistics.mean(a)
            -
            statistics.mean(b)
        )

        if diff >= observed - 1e-12:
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

for metric in metrics:

    vals = {
        r["Sample"]: r[metric]
        for r in rows
    }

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
    "geNomad_group_comparison.tsv"
)

with open(group_file, "w", newline="") as f:

    writer = csv.DictWriter(
        f,
        fieldnames=comparison[0].keys(),
        delimiter="\t"
    )

    writer.writeheader()
    writer.writerows(comparison)


print("===== FINAL geNomad SAMPLE METRICS =====")
print()

for r in rows:

    print(
        f"{r['Sample']:10s} "
        f"Mb={r['Assembly_Mb']:.2f}  "
        f"virus={r['Virus_sequences']:4d} "
        f"({r['Virus_sequences_per_Mb']:.3f}/Mb)  "
        f"provirus={r['Proviruses']:2d} "
        f"({r['Proviruses_per_Mb']:.4f}/Mb)  "
        f"internal={r['Internal_proviruses']:2d}  "
        f"edge={r['Edge_proviruses']:2d}  "
        f"plasmid={r['Plasmid_sequences']:4d} "
        f"({r['Plasmid_sequences_per_Mb']:.3f}/Mb)"
    )

print()
print("===== COMMERCIAL vs FREE-RANGE =====")
print()

for r in comparison:

    print(
        f"{r['Metric']:30s} "
        f"C={r['Commercial_mean']:.4f}  "
        f"FR={r['Free_range_mean']:.4f}  "
        f"delta={r['Cliffs_delta']:.3f}  "
        f"P={r['Exact_two_sided_P']:.3f}"
    )

print()
print("Files written:")
print(sample_file)
print(group_file)
