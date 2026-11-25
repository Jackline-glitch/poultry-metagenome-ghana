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

plasmid_dir = Path("results/mobilome/plasmidfinder")
resfinder_dir = Path("results/resistome/abricate_resfinder")
assembly_dir = Path("results/assembly/filtered/min500")
outdir = Path("results/mobilome/analysis")
outdir.mkdir(parents=True, exist_ok=True)

def fasta_lengths(path):
    lengths = {}
    name = None
    n = 0

    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                if name is not None:
                    lengths[name] = n
                name = line[1:].split()[0]
                n = 0
            else:
                n += len(line.strip())

        if name is not None:
            lengths[name] = n

    return lengths


records = []

print("===== PLASMID REPLICON–ARG SAME-CONTIG LINKAGES =====")
print()

for sample in samples:

    pfile = plasmid_dir / f"{sample}.plasmidfinder.tsv"
    rfile = resfinder_dir / f"{sample}.resfinder.tsv"
    afile = assembly_dir / f"{sample}.min500.fa"

    lengths = fasta_lengths(afile)

    plasmids = defaultdict(list)
    args = defaultdict(list)

    # Load PlasmidFinder hits
    with open(pfile, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")

        for r in reader:
            plasmids[r["SEQUENCE"]].append({
                "replicon": r["GENE"],
                "start": int(r["START"]),
                "end": int(r["END"]),
                "coverage": float(r["%COVERAGE"]),
                "identity": float(r["%IDENTITY"]),
            })

    # Load ResFinder hits
    with open(rfile, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")

        for r in reader:
            args[r["SEQUENCE"]].append({
                "gene": r["GENE"],
                "start": int(r["START"]),
                "end": int(r["END"]),
                "coverage": float(r["%COVERAGE"]),
                "identity": float(r["%IDENTITY"]),
            })

    shared_contigs = sorted(
        set(plasmids) & set(args)
    )

    print(
        f"{sample}: "
        f"{len(shared_contigs)} contig(s) with both "
        f"PlasmidFinder and ResFinder hits"
    )

    for contig in shared_contigs:

        print()
        print(
            f"  {contig} "
            f"(length={lengths.get(contig, 'NA')} bp)"
        )

        for p in plasmids[contig]:
            print(
                f"    REPLICON: {p['replicon']} "
                f"{p['start']}-{p['end']} "
                f"cov={p['coverage']:.2f}% "
                f"id={p['identity']:.2f}%"
            )

        for a in args[contig]:
            print(
                f"    ARG:      {a['gene']} "
                f"{a['start']}-{a['end']} "
                f"cov={a['coverage']:.2f}% "
                f"id={a['identity']:.2f}%"
            )

        for p in plasmids[contig]:
            p_mid = (p["start"] + p["end"]) / 2

            for a in args[contig]:
                a_mid = (a["start"] + a["end"]) / 2

                distance = abs(
                    p_mid - a_mid
                )

                records.append({
                    "Sample": sample,
                    "Contig": contig,
                    "Contig_length":
                        lengths.get(contig, ""),
                    "Replicon":
                        p["replicon"],
                    "Replicon_start":
                        p["start"],
                    "Replicon_end":
                        p["end"],
                    "Replicon_coverage":
                        p["coverage"],
                    "Replicon_identity":
                        p["identity"],
                    "ARG":
                        a["gene"],
                    "ARG_start":
                        a["start"],
                    "ARG_end":
                        a["end"],
                    "ARG_coverage":
                        a["coverage"],
                    "ARG_identity":
                        a["identity"],
                    "Midpoint_distance_bp":
                        round(distance, 1),
                })

    print()


outfile = outdir / \
    "PlasmidFinder_ResFinder_same_contig.tsv"

fields = [
    "Sample",
    "Contig",
    "Contig_length",
    "Replicon",
    "Replicon_start",
    "Replicon_end",
    "Replicon_coverage",
    "Replicon_identity",
    "ARG",
    "ARG_start",
    "ARG_end",
    "ARG_coverage",
    "ARG_identity",
    "Midpoint_distance_bp",
]

with open(outfile, "w", newline="") as f:

    w = csv.DictWriter(
        f,
        fieldnames=fields,
        delimiter="\t"
    )

    w.writeheader()
    w.writerows(records)


print("===== mph(A) PLASMID CHECK =====")
print()

for sample in samples:

    pfile = plasmid_dir / f"{sample}.plasmidfinder.tsv"
    rfile = resfinder_dir / f"{sample}.resfinder.tsv"

    mph_contigs = set()

    with open(rfile, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")

        for r in reader:

            gene = r["GENE"]

            if gene.startswith("mph(A)"):
                mph_contigs.add(
                    r["SEQUENCE"]
                )

    if not mph_contigs:
        print(f"{sample}: mph(A) not assembled")
        continue

    plasmid_hits = defaultdict(list)

    with open(pfile, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")

        for r in reader:

            if r["SEQUENCE"] in mph_contigs:

                plasmid_hits[
                    r["SEQUENCE"]
                ].append(
                    r["GENE"]
                )

    for contig in sorted(mph_contigs):

        if plasmid_hits[contig]:

            print(
                f"{sample}: mph(A) contig "
                f"{contig} -> "
                f"{', '.join(plasmid_hits[contig])}"
            )

        else:

            print(
                f"{sample}: mph(A) contig "
                f"{contig} -> "
                f"no PlasmidFinder replicon"
            )


print()
print("Output:", outfile)
