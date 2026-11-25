#!/usr/bin/env python3

import csv
from pathlib import Path

samples = [
    "GHJTC01A",
    "GHJTC02A",
    "GHJTC03A",
    "GHJTF01A",
    "GHJTF02A",
    "GHJTF03A",
]

resdir = Path("results/resistome/abricate_resfinder")
groot = Path("results/mobilome/genomad")
outdir = Path("results/mobilome/analysis")
outdir.mkdir(parents=True, exist_ok=True)

plasmid_records = []
provirus_records = []

for sample in samples:

    resfile = resdir / f"{sample}.resfinder.tsv"

    plasmid_file = (
        groot / sample /
        f"{sample}.min1000_summary" /
        f"{sample}.min1000_plasmid_summary.tsv"
    )

    virus_file = (
        groot / sample /
        f"{sample}.min1000_summary" /
        f"{sample}.min1000_virus_summary.tsv"
    )

    # ---------------------------------------------------------
    # Final geNomad plasmid contigs
    # ---------------------------------------------------------
    plasmid_contigs = set()

    with open(plasmid_file, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")

        for r in reader:
            plasmid_contigs.add(r["seq_name"])

    # ---------------------------------------------------------
    # Final geNomad proviral regions
    # ---------------------------------------------------------
    proviruses = []

    with open(virus_file, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")

        for r in reader:

            if r["topology"] != "Provirus":
                continue

            source_contig = r["seq_name"].split("|")[0]

            start, end = map(
                int,
                r["coordinates"].split("-")
            )

            proviruses.append({
                "seq_name": r["seq_name"],
                "source_contig": source_contig,
                "start": min(start, end),
                "end": max(start, end),
                "length": int(r["length"]),
                "virus_score": r["virus_score"],
                "taxonomy": r["taxonomy"],
            })

    # ---------------------------------------------------------
    # Acquired ARGs
    # ---------------------------------------------------------
    with open(resfile, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")

        for r in reader:

            contig = r["SEQUENCE"]
            astart = min(
                int(r["START"]),
                int(r["END"])
            )
            aend = max(
                int(r["START"]),
                int(r["END"])
            )

            # geNomad plasmid-classified contig
            if contig in plasmid_contigs:

                plasmid_records.append({
                    "Sample": sample,
                    "ARG": r["GENE"],
                    "Contig": contig,
                    "ARG_start": astart,
                    "ARG_end": aend,
                    "Coverage": r["%COVERAGE"],
                    "Identity": r["%IDENTITY"],
                })

            # ARG inside / overlapping final provirus
            for p in proviruses:

                if contig != p["source_contig"]:
                    continue

                overlap = (
                    astart <= p["end"]
                    and
                    aend >= p["start"]
                )

                fully_inside = (
                    astart >= p["start"]
                    and
                    aend <= p["end"]
                )

                if overlap:

                    provirus_records.append({
                        "Sample": sample,
                        "ARG": r["GENE"],
                        "Contig": contig,
                        "ARG_start": astart,
                        "ARG_end": aend,
                        "Provirus": p["seq_name"],
                        "Provirus_start": p["start"],
                        "Provirus_end": p["end"],
                        "Fully_inside":
                            "YES" if fully_inside else "NO",
                        "Virus_score": p["virus_score"],
                        "Taxonomy": p["taxonomy"],
                    })


# -------------------------------------------------------------
# Write files
# -------------------------------------------------------------

plasmid_out = (
    outdir /
    "ResFinder_geNomad_plasmid_context.tsv"
)

with open(plasmid_out, "w", newline="") as f:

    fields = [
        "Sample",
        "ARG",
        "Contig",
        "ARG_start",
        "ARG_end",
        "Coverage",
        "Identity",
    ]

    w = csv.DictWriter(
        f,
        fieldnames=fields,
        delimiter="\t"
    )

    w.writeheader()
    w.writerows(plasmid_records)


provirus_out = (
    outdir /
    "ResFinder_geNomad_provirus_context.tsv"
)

with open(provirus_out, "w", newline="") as f:

    fields = [
        "Sample",
        "ARG",
        "Contig",
        "ARG_start",
        "ARG_end",
        "Provirus",
        "Provirus_start",
        "Provirus_end",
        "Fully_inside",
        "Virus_score",
        "Taxonomy",
    ]

    w = csv.DictWriter(
        f,
        fieldnames=fields,
        delimiter="\t"
    )

    w.writeheader()
    w.writerows(provirus_records)


# -------------------------------------------------------------
# Console summary
# -------------------------------------------------------------

print("===== ARGs ON geNomad PLASMID CONTIGS =====")
print()

if plasmid_records:
    for r in plasmid_records:
        print(
            f"{r['Sample']:10s} "
            f"{r['ARG']:22s} "
            f"{r['Contig']}"
        )
else:
    print("None")


print()
print("===== ARGs INSIDE / OVERLAPPING FINAL PROVIRUSES =====")
print()

if provirus_records:
    for r in provirus_records:
        print(
            f"{r['Sample']:10s} "
            f"{r['ARG']:22s} "
            f"{r['Contig']} "
            f"inside={r['Fully_inside']} "
            f"virus_score={r['Virus_score']}"
        )
else:
    print("None")


print()
print("===== mph(A) geNomad CHECK =====")
print()

mph_plasmid = [
    r for r in plasmid_records
    if r["ARG"].startswith("mph(A)")
]

mph_provirus = [
    r for r in provirus_records
    if r["ARG"].startswith("mph(A)")
]

for sample in samples:

    p = [
        r for r in mph_plasmid
        if r["Sample"] == sample
    ]

    v = [
        r for r in mph_provirus
        if r["Sample"] == sample
    ]

    # Find whether mph(A) exists at all
    resfile = resdir / f"{sample}.resfinder.tsv"

    mph_present = False
    mph_contigs = []

    with open(resfile, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")

        for r in reader:
            if r["GENE"].startswith("mph(A)"):
                mph_present = True
                mph_contigs.append(
                    r["SEQUENCE"]
                )

    if not mph_present:
        print(f"{sample}: mph(A) not assembled")

    else:
        print(
            f"{sample}: mph(A) contig(s)="
            f"{','.join(mph_contigs)}  "
            f"geNomad_plasmid={'YES' if p else 'NO'}  "
            f"provirus={'YES' if v else 'NO'}"
        )


print()
print("Totals:")
print(
    "ARG records on geNomad plasmid contigs =",
    len(plasmid_records)
)

print(
    "ARG records overlapping final proviruses =",
    len(provirus_records)
)

print()
print("Outputs:")
print(plasmid_out)
print(provirus_out)
