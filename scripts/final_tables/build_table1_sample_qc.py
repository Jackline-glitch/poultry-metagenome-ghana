#!/usr/bin/env python3
import os

import csv
import re
from pathlib import Path
from collections import defaultdict

PROJECT = Path(os.environ.get("POULTRY_PROJECT", "/data/poultry_metagenome"))

METADATA = PROJECT / "metadata/sample_metadata.tsv"
RAW_STATS = PROJECT / "qc/raw_seqkit_stats.tsv"
CLEAN_STATS = PROJECT / "qc/clean_seqkit_stats.tsv"
HOST_STATS = PROJECT / "qc/host_removed_seqkit_stats.tsv"
HOST_LOG_DIR = PROJECT / "host_removal/logs"

SOURCE_OUT = (
    PROJECT /
    "results/final_thesis/source_data/qc/"
    "Table1_sample_QC_source.tsv"
)

TABLE_OUT = (
    PROJECT /
    "results/final_thesis/tables/"
    "Table1_sample_characteristics_and_QC.tsv"
)

SAMPLES = [
    "GHJTC01A",
    "GHJTC02A",
    "GHJTC03A",
    "GHJTF01A",
    "GHJTF02A",
    "GHJTF03A",
]


# ============================================================
# HELPERS
# ============================================================

def read_tsv(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def extract_sample_from_path(filepath):
    name = Path(filepath).name
    m = re.search(r"(GHJT[CF]\d{2}A)", name)
    if not m:
        raise ValueError(f"Could not identify sample from: {filepath}")
    return m.group(1)


def mate_from_path(filepath):
    name = Path(filepath).name

    if (
        "_1.fastq" in name
        or "_R1." in name
        or "_R1_" in name
    ):
        return "R1"

    if (
        "_2.fastq" in name
        or "_R2." in name
        or "_R2_" in name
    ):
        return "R2"

    raise ValueError(f"Could not identify mate from: {filepath}")


def load_seqkit(path):
    data = defaultdict(dict)

    for row in read_tsv(path):
        sample = extract_sample_from_path(row["file"])
        mate = mate_from_path(row["file"])

        data[sample][mate] = {
            "num_seqs": int(row["num_seqs"]),
            "sum_len": int(row["sum_len"]),
            "avg_len": float(row["avg_len"]),
            "Q20": float(row["Q20(%)"]),
            "Q30": float(row["Q30(%)"]),
            "AvgQual": float(row["AvgQual"]),
            "GC": float(row["GC(%)"]),
        }

    return data


def verify_paired_counts(data, stage):
    for sample in SAMPLES:
        if sample not in data:
            raise RuntimeError(
                f"{sample} missing from {stage}"
            )

        if "R1" not in data[sample] or "R2" not in data[sample]:
            raise RuntimeError(
                f"{sample}: both mates not present in {stage}"
            )

        r1 = data[sample]["R1"]["num_seqs"]
        r2 = data[sample]["R2"]["num_seqs"]

        if r1 != r2:
            raise RuntimeError(
                f"{sample}: R1/R2 count mismatch in {stage}: "
                f"{r1} versus {r2}"
            )


def parse_bowtie2_alignment_rate(sample):
    logfile = (
        HOST_LOG_DIR /
        f"{sample}_bowtie2.log"
    )

    if not logfile.exists():
        raise FileNotFoundError(
            f"Missing Bowtie2 log: {logfile}"
        )

    text = logfile.read_text(
        errors="replace"
    )

    matches = re.findall(
        r"([0-9]+(?:\.[0-9]+)?)%\s+overall alignment rate",
        text
    )

    if not matches:
        raise RuntimeError(
            f"Could not parse overall alignment rate from {logfile}"
        )

    return float(matches[-1])


# ============================================================
# LOAD METADATA
# ============================================================

metadata = {}

for row in read_tsv(METADATA):
    metadata[row["SampleID"]] = row


for sample in SAMPLES:
    if sample not in metadata:
        raise RuntimeError(
            f"{sample} missing from metadata"
        )


# ============================================================
# LOAD READ STATISTICS
# ============================================================

raw = load_seqkit(RAW_STATS)
clean = load_seqkit(CLEAN_STATS)
host = load_seqkit(HOST_STATS)

verify_paired_counts(
    raw,
    "raw SeqKit statistics"
)

verify_paired_counts(
    clean,
    "clean SeqKit statistics"
)

verify_paired_counts(
    host,
    "host-removed SeqKit statistics"
)


# ============================================================
# BUILD SOURCE DATA
# ============================================================

source_rows = []

for sample in SAMPLES:

    m = metadata[sample]

    raw_pairs = raw[sample]["R1"]["num_seqs"]
    clean_pairs = clean[sample]["R1"]["num_seqs"]
    host_pairs = host[sample]["R1"]["num_seqs"]

    trim_retained = (
        100.0 * clean_pairs / raw_pairs
    )

    host_stage_retained = (
        100.0 * host_pairs / clean_pairs
    )

    final_retained = (
        100.0 * host_pairs / raw_pairs
    )

    host_alignment = (
        parse_bowtie2_alignment_rate(sample)
    )

    raw_bases = (
        raw[sample]["R1"]["sum_len"]
        +
        raw[sample]["R2"]["sum_len"]
    )

    clean_bases = (
        clean[sample]["R1"]["sum_len"]
        +
        clean[sample]["R2"]["sum_len"]
    )

    host_bases = (
        host[sample]["R1"]["sum_len"]
        +
        host[sample]["R2"]["sum_len"]
    )

    source_rows.append({
        "SampleID": sample,
        "ManagementSystem": m["ManagementSystem"],
        "BirdType": m["BirdType"],
        "Diet": m["Diet"],
        "AntimicrobialExposure": m["AntimicrobialExposure"],
        "SampleUnit": m["SampleUnit"],

        "Raw_read_pairs": raw_pairs,
        "Post_trimming_read_pairs": clean_pairs,
        "Host_removed_read_pairs": host_pairs,

        "Raw_total_bases": raw_bases,
        "Post_trimming_total_bases": clean_bases,
        "Host_removed_total_bases": host_bases,

        "Host_alignment_percent": host_alignment,

        "Trimming_retention_percent": trim_retained,
        "Host_stage_retention_percent": host_stage_retained,
        "Final_retention_percent": final_retained,

        "Clean_R1_Q30_percent":
            clean[sample]["R1"]["Q30"],

        "Clean_R2_Q30_percent":
            clean[sample]["R2"]["Q30"],

        "Host_removed_R1_Q30_percent":
            host[sample]["R1"]["Q30"],

        "Host_removed_R2_Q30_percent":
            host[sample]["R2"]["Q30"],

        "Host_removed_R1_avg_length_bp":
            host[sample]["R1"]["avg_len"],

        "Host_removed_R2_avg_length_bp":
            host[sample]["R2"]["avg_len"],
    })


# ============================================================
# WRITE FULL SOURCE TABLE
# ============================================================

source_fields = list(
    source_rows[0].keys()
)

with open(
    SOURCE_OUT,
    "w",
    newline=""
) as f:

    writer = csv.DictWriter(
        f,
        fieldnames=source_fields,
        delimiter="\t"
    )

    writer.writeheader()
    writer.writerows(source_rows)


# ============================================================
# POLISHED THESIS TABLE
# ============================================================

def display_system(x):
    if x == "Commercial_caged":
        return "Commercial housed-layer"
    if x == "Free-range":
        return "Free-range"
    return x.replace("_", " ")


def display_bird(x):
    return x.replace("_", " ")


def display_diet(x):
    return x.replace("_", " ")


def display_exposure(x):
    if x.lower() == "yes":
        return "Yes"
    if x.lower() == "no":
        return "No"
    return x


table_fields = [
    "Sample",
    "Production system",
    "Bird type",
    "Diet",
    "Antimicrobial exposure",
    "Sample unit",
    "Raw read pairs (million)",
    "Post-trimming read pairs (million)",
    "Host-removed read pairs (million)",
    "Host alignment (%)",
    "Trimming retention (%)",
    "Final retention (%)",
]


with open(
    TABLE_OUT,
    "w",
    newline=""
) as f:

    writer = csv.DictWriter(
        f,
        fieldnames=table_fields,
        delimiter="\t"
    )

    writer.writeheader()

    for row in source_rows:

        writer.writerow({
            "Sample":
                row["SampleID"],

            "Production system":
                display_system(
                    row["ManagementSystem"]
                ),

            "Bird type":
                display_bird(
                    row["BirdType"]
                ),

            "Diet":
                display_diet(
                    row["Diet"]
                ),

            "Antimicrobial exposure":
                display_exposure(
                    row["AntimicrobialExposure"]
                ),

            "Sample unit":
                "Farm-level composite",

            "Raw read pairs (million)":
                f"{row['Raw_read_pairs']/1e6:.2f}",

            "Post-trimming read pairs (million)":
                f"{row['Post_trimming_read_pairs']/1e6:.2f}",

            "Host-removed read pairs (million)":
                f"{row['Host_removed_read_pairs']/1e6:.2f}",

            "Host alignment (%)":
                f"{row['Host_alignment_percent']:.2f}",

            "Trimming retention (%)":
                f"{row['Trimming_retention_percent']:.2f}",

            "Final retention (%)":
                f"{row['Final_retention_percent']:.2f}",
        })


# ============================================================
# CONSOLE SUMMARY
# ============================================================

print(
    "===== TABLE 1 COMPLETE ====="
)

print()

print(
    "Sample\tRaw_M_pairs\tClean_M_pairs\t"
    "Host_removed_M_pairs\tHost_align_%\t"
    "Trim_retained_%\tFinal_retained_%"
)

for row in source_rows:

    print(
        f"{row['SampleID']}\t"
        f"{row['Raw_read_pairs']/1e6:.2f}\t"
        f"{row['Post_trimming_read_pairs']/1e6:.2f}\t"
        f"{row['Host_removed_read_pairs']/1e6:.2f}\t"
        f"{row['Host_alignment_percent']:.2f}\t"
        f"{row['Trimming_retention_percent']:.2f}\t"
        f"{row['Final_retention_percent']:.2f}"
    )


print()

print(
    "Source table:"
)

print(
    SOURCE_OUT
)

print()

print(
    "Thesis table:"
)

print(
    TABLE_OUT
)
