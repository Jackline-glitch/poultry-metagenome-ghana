#!/usr/bin/env python3

import csv
from pathlib import Path

targets = {
    "GHJTC02A": "k119_65170",
    "GHJTC03A": "k119_13145",
    "GHJTF02A": "k119_188791",
}

outdir = Path("results/mobilome/integron_context")
outdir.mkdir(parents=True, exist_ok=True)

all_rows = []

for sample, contig in targets.items():

    idir = Path(
        f"results/mobilome/integronfinder/{sample}/"
        f"Results_Integron_Finder_{sample}.min1000"
    )

    intfile = idir / f"{sample}.min1000.integrons"

    resfile = Path(
        f"results/resistome/abricate_resfinder/"
        f"{sample}.resfinder.tsv"
    )

    features = []

    # ---------------------------------------------------------
    # IntegronFinder features
    # ---------------------------------------------------------
    lines = [
        line for line in open(intfile)
        if line.strip() and not line.startswith("#")
    ]

    reader = csv.DictReader(
        lines,
        delimiter="\t"
    )

    for r in reader:

        if r["ID_replicon"] != contig:
            continue

        features.append({
            "Sample": sample,
            "Contig": contig,
            "Start": int(r["pos_beg"]),
            "End": int(r["pos_end"]),
            "Strand": r["strand"],
            "Feature": r["type_elt"],
            "Name": r["annotation"],
            "Element_ID": r["element"],
            "Model": r["model"],
            "Integron_type": r["type"],
        })

    # ---------------------------------------------------------
    # ResFinder ARGs
    # ---------------------------------------------------------
    with open(resfile, newline="") as f:

        reader = csv.DictReader(
            f,
            delimiter="\t"
        )

        for r in reader:

            if r["SEQUENCE"] != contig:
                continue

            features.append({
                "Sample": sample,
                "Contig": contig,
                "Start": int(r["START"]),
                "End": int(r["END"]),
                "Strand": r["STRAND"],
                "Feature": "ARG",
                "Name": r["GENE"],
                "Element_ID": r["ACCESSION"],
                "Model": (
                    f"cov={r['%COVERAGE']}%;"
                    f"id={r['%IDENTITY']}%"
                ),
                "Integron_type": "complete",
            })

    features.sort(
        key=lambda x: (
            x["Start"],
            x["End"],
            x["Feature"]
        )
    )

    all_rows.extend(features)

    print()
    print("=" * 88)
    print(f"{sample}   {contig}")
    print("=" * 88)

    print(
        f"{'START':>7} "
        f"{'END':>7} "
        f"{'STR':>4} "
        f"{'FEATURE':<12} "
        f"NAME"
    )

    print("-" * 88)

    for r in features:

        print(
            f"{r['Start']:7d} "
            f"{r['End']:7d} "
            f"{r['Strand']:>4} "
            f"{r['Feature']:<12} "
            f"{r['Name']}"
        )


outfile = outdir / \
    "ARG_bearing_complete_integron_feature_maps.tsv"

fields = [
    "Sample",
    "Contig",
    "Start",
    "End",
    "Strand",
    "Feature",
    "Name",
    "Element_ID",
    "Model",
    "Integron_type",
]

with open(outfile, "w", newline="") as f:

    writer = csv.DictWriter(
        f,
        fieldnames=fields,
        delimiter="\t"
    )

    writer.writeheader()
    writer.writerows(all_rows)

print()
print("Output:", outfile)
