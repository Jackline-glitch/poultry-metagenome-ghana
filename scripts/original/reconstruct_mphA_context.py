#!/usr/bin/env python3

import csv
from pathlib import Path

targets = {
    "GHJTC01A": "k119_147060",
    "GHJTC02A": "k119_26443",
    "GHJTC03A": "k119_46536",
}

outdir = Path("results/mobilome/mphA_context")
outdir.mkdir(parents=True, exist_ok=True)

all_features = []

for sample, contig in targets.items():

    gff_file = Path(
        f"results/resistome/prodigal_rgi/{sample}/prodigal/{sample}.genes.gff"
    )

    rgi_file = Path(
        f"results/resistome/prodigal_rgi/{sample}/rgi_final/{sample}.txt"
    )

    res_file = Path(
        f"results/resistome/abricate_resfinder/{sample}.resfinder.tsv"
    )

    is_file = Path(
        f"results/mobilome/isescan_min1000/{sample}/min1000/"
        f"{sample}.min1000.fa.tsv"
    )

    # ---------------------------------------------------------
    # CARD/RGI annotations indexed by ORF ID
    # ---------------------------------------------------------
    rgi = {}

    with open(rgi_file, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")

        for row in reader:
            orf = row["ORF_ID"]

            if orf.startswith(contig + "_"):
                rgi[orf] = {
                    "aro": row["Best_Hit_ARO"],
                    "cutoff": row["Cut_Off"],
                    "identity": row["Best_Identities"],
                    "drug_class": row["Drug Class"],
                }

    # ---------------------------------------------------------
    # Prodigal CDS features
    # ---------------------------------------------------------
    cds_number = 0

    with open(gff_file) as f:

        for line in f:

            if line.startswith("#"):
                continue

            parts = line.rstrip("\n").split("\t")

            if len(parts) < 9:
                continue

            seqid, source, ftype, start, end, score, strand, phase, attrs = parts

            if seqid != contig or ftype != "CDS":
                continue

            cds_number += 1

            # RGI protein IDs use contig_1, contig_2, ...
            expected_orf = f"{contig}_{cds_number}"

            # Also inspect ID= in GFF in case it matches directly
            gff_id = ""

            for item in attrs.split(";"):
                if item.startswith("ID="):
                    gff_id = item[3:]
                    break

            annotation = None
            matched_orf = ""

            for candidate in [gff_id, expected_orf]:
                if candidate in rgi:
                    annotation = rgi[candidate]
                    matched_orf = candidate
                    break

            if annotation:
                name = annotation["aro"]
                evidence = (
                    f"CARD_{annotation['cutoff']};"
                    f"identity={annotation['identity']}"
                )
            else:
                name = expected_orf
                evidence = "Prodigal_CDS"

            all_features.append({
                "Sample": sample,
                "Contig": contig,
                "Feature": "CDS",
                "Start": int(start),
                "End": int(end),
                "Strand": strand,
                "Name": name,
                "Evidence": evidence,
                "ORF_ID": matched_orf or expected_orf,
            })

    # ---------------------------------------------------------
    # ResFinder ARG features
    # ---------------------------------------------------------
    with open(res_file, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")

        for row in reader:

            if row["SEQUENCE"] != contig:
                continue

            all_features.append({
                "Sample": sample,
                "Contig": contig,
                "Feature": "ARG_ResFinder",
                "Start": int(row["START"]),
                "End": int(row["END"]),
                "Strand": row["STRAND"],
                "Name": row["GENE"],
                "Evidence": (
                    f"coverage={row['%COVERAGE']}%;"
                    f"identity={row['%IDENTITY']}%"
                ),
                "ORF_ID": "",
            })

    # ---------------------------------------------------------
    # ISEScan features
    # ---------------------------------------------------------
    with open(is_file, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")

        for row in reader:

            if row["seqID"] != contig:
                continue

            all_features.append({
                "Sample": sample,
                "Contig": contig,
                "Feature": "Insertion_sequence",
                "Start": int(row["isBegin"]),
                "End": int(row["isEnd"]),
                "Strand": row["strand"],
                "Name": f"{row['family']}:{row['cluster']}",
                "Evidence": "ISEScan_complete",
                "ORF_ID": "",
            })


# -------------------------------------------------------------
# Sort features
# -------------------------------------------------------------
all_features.sort(
    key=lambda x: (
        x["Sample"],
        x["Start"],
        x["End"],
        x["Feature"]
    )
)

outfile = outdir / "mphA_three_farm_feature_map.tsv"

fields = [
    "Sample",
    "Contig",
    "Feature",
    "Start",
    "End",
    "Strand",
    "Name",
    "Evidence",
    "ORF_ID",
]

with open(outfile, "w", newline="") as f:

    writer = csv.DictWriter(
        f,
        fieldnames=fields,
        delimiter="\t"
    )

    writer.writeheader()
    writer.writerows(all_features)


# -------------------------------------------------------------
# Print genomic maps
# -------------------------------------------------------------
for sample, contig in targets.items():

    print()
    print("=" * 78)
    print(f"{sample}   {contig}")
    print("=" * 78)

    rows = [
        x for x in all_features
        if x["Sample"] == sample
    ]

    print(
        f"{'START':>7} {'END':>7} {'STR':>3} "
        f"{'TYPE':<19} NAME"
    )

    print("-" * 78)

    for r in rows:

        print(
            f"{r['Start']:7d} "
            f"{r['End']:7d} "
            f"{r['Strand']:>3} "
            f"{r['Feature']:<19} "
            f"{r['Name']}"
        )

print()
print("Output:", outfile)
