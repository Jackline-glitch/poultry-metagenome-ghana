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

integron_root = Path("results/mobilome/integronfinder")
resfinder_root = Path("results/resistome/abricate_resfinder")
outdir = Path("results/mobilome/analysis")
outdir.mkdir(parents=True, exist_ok=True)

def distance(a1, a2, b1, b2):
    a1, a2 = sorted((a1, a2))
    b1, b2 = sorted((b1, b2))

    if a2 < b1:
        return b1 - a2
    if b2 < a1:
        return a1 - b2
    return 0

all_records = []

for sample in samples:

    idir = (
        integron_root /
        sample /
        f"Results_Integron_Finder_{sample}.min1000"
    )

    intfile = idir / f"{sample}.min1000.integrons"
    resfile = resfinder_root / f"{sample}.resfinder.tsv"

    # ---------------------------------------------------------
    # Reconstruct integron structure intervals
    # key = (contig, integron ID)
    # ---------------------------------------------------------
    structures = {}

    lines = [
        x for x in open(intfile)
        if x.strip() and not x.startswith("#")
    ]

    reader = csv.DictReader(lines, delimiter="\t")

    for r in reader:

        key = (
            r["ID_replicon"],
            r["ID_integron"]
        )

        beg = int(r["pos_beg"])
        end = int(r["pos_end"])

        if key not in structures:

            structures[key] = {
                "contig": r["ID_replicon"],
                "integron_id": r["ID_integron"],
                "type": r["type"],
                "start": min(beg, end),
                "end": max(beg, end),
                "attC": 0,
                "intI": 0,
            }

        s = structures[key]

        s["start"] = min(
            s["start"],
            beg,
            end
        )

        s["end"] = max(
            s["end"],
            beg,
            end
        )

        if r["type_elt"] == "attC":
            s["attC"] += 1

        if (
            r["annotation"] == "intI"
            or "intI" in r["model"]
        ):
            s["intI"] += 1

    by_contig = defaultdict(list)

    for s in structures.values():
        by_contig[s["contig"]].append(s)

    # ---------------------------------------------------------
    # ResFinder ARGs
    # ---------------------------------------------------------
    with open(resfile, newline="") as f:

        reader = csv.DictReader(
            f,
            delimiter="\t"
        )

        for r in reader:

            contig = r["SEQUENCE"]

            if contig not in by_contig:
                continue

            astart = int(r["START"])
            aend = int(r["END"])

            for s in by_contig[contig]:

                d = distance(
                    astart,
                    aend,
                    s["start"],
                    s["end"]
                )

                fully_inside = (
                    min(astart, aend) >= s["start"]
                    and
                    max(astart, aend) <= s["end"]
                )

                overlap = (d == 0)

                all_records.append({
                    "Sample": sample,
                    "ARG": r["GENE"],
                    "ARG_start": astart,
                    "ARG_end": aend,
                    "Contig": contig,
                    "Integron_ID": s["integron_id"],
                    "Integron_type": s["type"],
                    "Integron_start": s["start"],
                    "Integron_end": s["end"],
                    "attC_count": s["attC"],
                    "intI_count": s["intI"],
                    "Fully_inside": "YES" if fully_inside else "NO",
                    "Overlap": "YES" if overlap else "NO",
                    "Distance_bp": d,
                })


outfile = outdir / "ResFinder_IntegronFinder_context.tsv"

fields = [
    "Sample",
    "ARG",
    "ARG_start",
    "ARG_end",
    "Contig",
    "Integron_ID",
    "Integron_type",
    "Integron_start",
    "Integron_end",
    "attC_count",
    "intI_count",
    "Fully_inside",
    "Overlap",
    "Distance_bp",
]

with open(outfile, "w", newline="") as f:

    writer = csv.DictWriter(
        f,
        fieldnames=fields,
        delimiter="\t"
    )

    writer.writeheader()
    writer.writerows(all_records)


print("===== ARGs INSIDE COMPLETE INTEGRONS =====")
print()

inside_complete = [
    r for r in all_records
    if r["Integron_type"] == "complete"
    and r["Fully_inside"] == "YES"
]

if inside_complete:
    for r in inside_complete:
        print(
            f"{r['Sample']:10s} "
            f"{r['ARG']:20s} "
            f"{r['Contig']} "
            f"{r['Integron_ID']} "
            f"attC={r['attC_count']}"
        )
else:
    print("None")


print()
print("===== ARGs WITHIN 10 kb OF COMPLETE INTEGRONS =====")
print()

near_complete = [
    r for r in all_records
    if r["Integron_type"] == "complete"
    and r["Distance_bp"] <= 10000
]

if near_complete:
    for r in sorted(
        near_complete,
        key=lambda x: (
            x["Sample"],
            x["Distance_bp"]
        )
    ):
        print(
            f"{r['Sample']:10s} "
            f"{r['ARG']:20s} "
            f"distance={r['Distance_bp']:5d} bp "
            f"{r['Contig']} "
            f"{r['Integron_ID']}"
        )
else:
    print("None")


print()
print("===== ARGs ON In0 CONTIGS =====")
print()

in0 = [
    r for r in all_records
    if r["Integron_type"] == "In0"
]

if in0:
    for r in sorted(
        in0,
        key=lambda x: (
            x["Sample"],
            x["Distance_bp"]
        )
    ):
        print(
            f"{r['Sample']:10s} "
            f"{r['ARG']:20s} "
            f"distance={r['Distance_bp']:5d} bp "
            f"{r['Contig']}"
        )
else:
    print("None")


print()
print("===== mph(A) INTEGRON CHECK =====")
print()

mph = [
    r for r in all_records
    if r["ARG"].startswith("mph(A)")
]

if mph:
    for r in mph:
        print(
            f"{r['Sample']:10s} "
            f"{r['ARG']:15s} "
            f"{r['Integron_type']:8s} "
            f"distance={r['Distance_bp']} bp "
            f"{r['Contig']}"
        )
else:
    print(
        "No mph(A)-bearing contig contained "
        "an IntegronFinder structure."
    )


print()
print("Output:", outfile)
