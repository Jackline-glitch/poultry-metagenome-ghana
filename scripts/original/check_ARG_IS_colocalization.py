#!/usr/bin/env python3

import csv
from pathlib import Path
from collections import defaultdict

samples = [
    "GHJTC01A",
    "GHJTC02A",
    "GHJTC03A",
    "GHJTF01A",
    "GHJTF02A",
    "GHJTF03A",
]

resfinder_dir = Path(
    "results/resistome/abricate_resfinder"
)

isescan_dir = Path(
    "results/mobilome/isescan_min1000"
)

assembly_dir = Path(
    "results/assembly/filtered/min1000"
)

outdir = Path(
    "results/mobilome/analysis"
)

outdir.mkdir(
    parents=True,
    exist_ok=True
)


def fasta_lengths(path):

    lengths = {}
    name = None
    size = 0

    with open(path) as f:

        for line in f:

            if line.startswith(">"):

                if name is not None:
                    lengths[name] = size

                name = line[1:].split()[0]
                size = 0

            else:
                size += len(line.strip())

        if name is not None:
            lengths[name] = size

    return lengths


def interval_distance(a1, a2, b1, b2):

    a_start = min(a1, a2)
    a_end = max(a1, a2)

    b_start = min(b1, b2)
    b_end = max(b1, b2)

    if a_end < b_start:
        return b_start - a_end

    if b_end < a_start:
        return a_start - b_end

    return 0


records = []

print(
    "===== ARG–INSERTION-SEQUENCE SAME-CONTIG ANALYSIS ====="
)

print()

for sample in samples:

    rfile = (
        resfinder_dir /
        f"{sample}.resfinder.tsv"
    )

    isfile = (
        isescan_dir /
        sample /
        "min1000" /
        f"{sample}.min1000.fa.tsv"
    )

    afile = (
        assembly_dir /
        f"{sample}.min1000.fa"
    )

    lengths = fasta_lengths(
        afile
    )

    # ------------------------------------------------
    # Load IS elements
    # ------------------------------------------------

    is_by_contig = defaultdict(list)

    with open(
        isfile,
        newline=""
    ) as f:

        reader = csv.DictReader(
            f,
            delimiter="\t"
        )

        for r in reader:

            is_by_contig[
                r["seqID"]
            ].append({
                "family":
                    r["family"],
                "cluster":
                    r["cluster"],
                "start":
                    int(r["isBegin"]),
                "end":
                    int(r["isEnd"]),
                "length":
                    int(r["isLen"]),
                "strand":
                    r["strand"],
            })

    # ------------------------------------------------
    # Load ARGs
    # ------------------------------------------------

    args = []

    with open(
        rfile,
        newline=""
    ) as f:

        reader = csv.DictReader(
            f,
            delimiter="\t"
        )

        for r in reader:

            args.append({
                "gene":
                    r["GENE"],
                "contig":
                    r["SEQUENCE"],
                "start":
                    int(r["START"]),
                "end":
                    int(r["END"]),
                "coverage":
                    float(r["%COVERAGE"]),
                "identity":
                    float(r["%IDENTITY"]),
            })

    same_contig_args = 0

    for arg in args:

        contig = arg["contig"]

        if contig not in is_by_contig:
            continue

        same_contig_args += 1

        for isel in is_by_contig[contig]:

            dist = interval_distance(
                arg["start"],
                arg["end"],
                isel["start"],
                isel["end"],
            )

            records.append({
                "Sample":
                    sample,
                "Contig":
                    contig,
                "Contig_length":
                    lengths.get(
                        contig,
                        ""
                    ),
                "ARG":
                    arg["gene"],
                "ARG_start":
                    arg["start"],
                "ARG_end":
                    arg["end"],
                "ARG_coverage":
                    arg["coverage"],
                "ARG_identity":
                    arg["identity"],
                "IS_family":
                    isel["family"],
                "IS_cluster":
                    isel["cluster"],
                "IS_start":
                    isel["start"],
                "IS_end":
                    isel["end"],
                "IS_length":
                    isel["length"],
                "IS_strand":
                    isel["strand"],
                "ARG_IS_distance_bp":
                    dist,
            })

    print(
        f"{sample}: "
        f"{same_contig_args} ARG hit(s) "
        f"occur on contigs containing "
        f"complete IS elements"
    )


# ------------------------------------------------------------
# Output all pairings
# ------------------------------------------------------------

outfile = (
    outdir /
    "ResFinder_ISEScan_same_contig.tsv"
)

fields = [
    "Sample",
    "Contig",
    "Contig_length",
    "ARG",
    "ARG_start",
    "ARG_end",
    "ARG_coverage",
    "ARG_identity",
    "IS_family",
    "IS_cluster",
    "IS_start",
    "IS_end",
    "IS_length",
    "IS_strand",
    "ARG_IS_distance_bp",
]

with open(
    outfile,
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
# mph(A) specifically
# ------------------------------------------------------------

print()
print(
    "===== mph(A)–IS GENOMIC CONTEXT ====="
)

for sample in samples:

    mph_records = [
        r
        for r in records
        if r["Sample"] == sample
        and r["ARG"].startswith("mph(A)")
    ]

    # Find mph(A) even if no IS on contig
    rfile = (
        resfinder_dir /
        f"{sample}.resfinder.tsv"
    )

    mph_hits = []

    with open(
        rfile,
        newline=""
    ) as f:

        reader = csv.DictReader(
            f,
            delimiter="\t"
        )

        for r in reader:

            if r["GENE"].startswith(
                "mph(A)"
            ):

                mph_hits.append(
                    r
                )

    if not mph_hits:

        print(
            f"{sample}: mph(A) not assembled"
        )

        continue

    for mph in mph_hits:

        contig = mph["SEQUENCE"]

        candidates = [
            r
            for r in mph_records
            if r["Contig"] == contig
        ]

        print()
        print(
            f"{sample}: mph(A) "
            f"contig={contig}"
        )

        print(
            f"  ARG coordinates="
            f"{mph['START']}-"
            f"{mph['END']}"
        )

        if contig in lengths:

            print(
                f"  contig length="
                f"{lengths[contig]} bp"
            )

        if not candidates:

            print(
                "  complete IS on same contig: NONE"
            )

        else:

            candidates.sort(
                key=lambda x:
                x[
                    "ARG_IS_distance_bp"
                ]
            )

            for r in candidates:

                relation = (
                    "OVERLAP"
                    if r[
                        "ARG_IS_distance_bp"
                    ] == 0
                    else
                    f"{r['ARG_IS_distance_bp']} bp away"
                )

                print(
                    f"  {r['IS_family']} "
                    f"({r['IS_cluster']}) "
                    f"{r['IS_start']}-"
                    f"{r['IS_end']} "
                    f"=> {relation}"
                )


# ------------------------------------------------------------
# Closest ARG–IS pairs <=10 kb
# ------------------------------------------------------------

print()
print(
    "===== ARG–IS PAIRS WITHIN 10 kb ====="
)

nearby = [
    r
    for r in records
    if r["ARG_IS_distance_bp"]
       <= 10000
]

nearby.sort(
    key=lambda r: (
        r["Sample"],
        r["ARG_IS_distance_bp"]
    )
)

for r in nearby:

    print(
        f"{r['Sample']:10s} "
        f"{r['ARG']:20s} "
        f"{r['IS_family']:12s} "
        f"distance="
        f"{r['ARG_IS_distance_bp']} bp "
        f"contig={r['Contig']}"
    )

print()
print(
    "Total ARG–IS pairs within 10 kb:",
    len(nearby)
)

print()
print(
    "Output:",
    outfile
)
