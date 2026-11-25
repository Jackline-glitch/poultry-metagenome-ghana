#!/usr/bin/env python3
import os

import csv
from pathlib import Path

PROJECT = Path(os.environ.get("POULTRY_PROJECT", "/data/poultry_metagenome"))

INPUT = (
    PROJECT /
    "results/assembly/quast/all_samples_min1000/"
    "transposed_report.tsv"
)

METADATA = (
    PROJECT /
    "metadata/sample_metadata.tsv"
)

SOURCE_OUT = (
    PROJECT /
    "results/final_thesis/source_data/assembly/"
    "Table4_assembly_statistics_source.tsv"
)

TABLE_OUT = (
    PROJECT /
    "results/final_thesis/tables/"
    "Table4_metagenome_assembly_statistics.tsv"
)

FINAL_SOURCE = (
    PROJECT /
    "results/final_thesis/source_data/assembly/"
    "Table4_assembly_statistics_source_FINAL.tsv"
)

FINAL_TABLE = (
    PROJECT /
    "results/final_thesis/tables/"
    "Table4_metagenome_assembly_statistics_FINAL.tsv"
)

SAMPLES = [
    "GHJTC01A",
    "GHJTC02A",
    "GHJTC03A",
    "GHJTF01A",
    "GHJTF02A",
    "GHJTF03A",
]


def read_tsv(path):
    with open(path, newline="") as f:
        return list(
            csv.DictReader(
                f,
                delimiter="\t"
            )
        )


# ============================================================
# METADATA
# ============================================================

metadata = {
    row["SampleID"]: row
    for row in read_tsv(METADATA)
}


# ============================================================
# QUAST
# ============================================================

quast = {
    row["Assembly"]: row
    for row in read_tsv(INPUT)
}


# ============================================================
# VALIDATE
# ============================================================

for sample in SAMPLES:

    if sample not in quast:
        raise RuntimeError(
            f"{sample} missing from QUAST report"
        )

    if sample not in metadata:
        raise RuntimeError(
            f"{sample} missing from metadata"
        )


# ============================================================
# BUILD SOURCE TABLE
# ============================================================

source_rows = []

for sample in SAMPLES:

    q = quast[sample]
    m = metadata[sample]

    contigs = int(
        q["# contigs (>= 1000 bp)"]
    )

    total_length = int(
        q["Total length (>= 1000 bp)"]
    )

    largest = int(
        q["Largest contig"]
    )

    n50 = int(
        q["N50"]
    )

    l50 = int(
        q["L50"]
    )

    gc = float(
        q["GC (%)"]
    )

    aun = float(
        q["auN"]
    )

    source_rows.append({

        "SampleID":
            sample,

        "ManagementSystem":
            m["ManagementSystem"],

        "Contigs_ge_1kb":
            contigs,

        "Assembly_size_bp":
            total_length,

        "Assembly_size_Mb":
            total_length / 1e6,

        "Largest_contig_bp":
            largest,

        "Largest_contig_kb":
            largest / 1000,

        "N50_bp":
            n50,

        "N50_kb":
            n50 / 1000,

        "L50":
            l50,

        "auN":
            aun,

        "GC_percent":
            gc,

        "Ns_per_100kb":
            float(
                q["# N's per 100 kbp"]
            ),
    })


SOURCE_OUT.parent.mkdir(
    parents=True,
    exist_ok=True
)

with open(
    SOURCE_OUT,
    "w",
    newline=""
) as f:

    writer = csv.DictWriter(
        f,
        fieldnames=list(
            source_rows[0].keys()
        ),
        delimiter="\t"
    )

    writer.writeheader()
    writer.writerows(
        source_rows
    )


# ============================================================
# POLISHED THESIS TABLE
# ============================================================

fields = [
    "Sample",
    "Production system",
    "Contigs >=1 kb",
    "Assembly size (Mb)",
    "Largest contig (kb)",
    "N50 (kb)",
    "L50",
    "GC (%)",
]


with open(
    TABLE_OUT,
    "w",
    newline=""
) as f:

    writer = csv.DictWriter(
        f,
        fieldnames=fields,
        delimiter="\t"
    )

    writer.writeheader()

    for row in source_rows:

        system = (
            "Commercial housed-layer"
            if row["ManagementSystem"]
            == "Commercial_caged"
            else "Free-range"
        )

        writer.writerow({

            "Sample":
                row["SampleID"],

            "Production system":
                system,

            "Contigs >=1 kb":
                f"{row['Contigs_ge_1kb']:,}",

            "Assembly size (Mb)":
                f"{row['Assembly_size_Mb']:.2f}",

            "Largest contig (kb)":
                f"{row['Largest_contig_kb']:.2f}",

            "N50 (kb)":
                f"{row['N50_kb']:.3f}",

            "L50":
                f"{row['L50']:,}",

            "GC (%)":
                f"{row['GC_percent']:.2f}",
        })


# ============================================================
# FREEZE
# ============================================================

FINAL_SOURCE.write_text(
    SOURCE_OUT.read_text()
)

FINAL_TABLE.write_text(
    TABLE_OUT.read_text()
)


# ============================================================
# CONSOLE
# ============================================================

print(
    "===== TABLE 4 COMPLETE ====="
)

print()

print(
    "Sample\tContigs_ge1kb\tAssembly_Mb\t"
    "Largest_kb\tN50_kb\tL50\tGC_percent"
)

for row in source_rows:

    print(
        f"{row['SampleID']}\t"
        f"{row['Contigs_ge_1kb']}\t"
        f"{row['Assembly_size_Mb']:.2f}\t"
        f"{row['Largest_contig_kb']:.2f}\t"
        f"{row['N50_kb']:.3f}\t"
        f"{row['L50']}\t"
        f"{row['GC_percent']:.2f}"
    )

print()
print("Frozen source:")
print(FINAL_SOURCE)

print()
print("Frozen thesis table:")
print(FINAL_TABLE)
