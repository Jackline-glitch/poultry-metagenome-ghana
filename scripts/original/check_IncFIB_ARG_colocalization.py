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

targets = {
    "IncFIB(AP001918)_1",
    "IncFIB(K)_1_Kpn3",
}

plasmid_dir = Path(
    "results/mobilome/plasmidfinder"
)

resfinder_dir = Path(
    "results/resistome/abricate_resfinder"
)

assembly_dir = Path(
    "results/assembly/filtered/min500"
)

outdir = Path(
    "results/mobilome/analysis"
)

outdir.mkdir(
    parents=True,
    exist_ok=True
)

# ------------------------------------------------------------
# FASTA contig lengths
# ------------------------------------------------------------

def fasta_lengths(path):

    lengths = {}
    current = None
    size = 0

    with open(path) as f:

        for line in f:

            if line.startswith(">"):

                if current is not None:
                    lengths[current] = size

                current = line[1:].split()[0]
                size = 0

            else:

                size += len(
                    line.strip()
                )

        if current is not None:
            lengths[current] = size

    return lengths


records = []

print(
    "===== COMMERCIAL-ASSOCIATED IncFIB REPLICONS ====="
)

for sample in samples:

    plasmid_file = (
        plasmid_dir /
        f"{sample}.plasmidfinder.tsv"
    )

    resfinder_file = (
        resfinder_dir /
        f"{sample}.resfinder.tsv"
    )

    fasta_file = (
        assembly_dir /
        f"{sample}.min500.fa"
    )

    lengths = fasta_lengths(
        fasta_file
    )

    # -----------------------------
    # Load acquired ARGs by contig
    # -----------------------------

    args_by_contig = {}

    with open(
        resfinder_file,
        newline=""
    ) as f:

        reader = csv.DictReader(
            f,
            delimiter="\t"
        )

        for r in reader:

            contig = r["SEQUENCE"]

            args_by_contig.setdefault(
                contig,
                []
            ).append({
                "gene": r["GENE"],
                "start": r["START"],
                "end": r["END"],
                "coverage": r["%COVERAGE"],
                "identity": r["%IDENTITY"],
            })

    # -----------------------------
    # Find target replicons
    # -----------------------------

    found_any = False

    with open(
        plasmid_file,
        newline=""
    ) as f:

        reader = csv.DictReader(
            f,
            delimiter="\t"
        )

        for r in reader:

            rep = r["GENE"]

            if rep not in targets:
                continue

            found_any = True

            contig = r["SEQUENCE"]

            args = args_by_contig.get(
                contig,
                []
            )

            print()
            print(
                f"{sample}  {rep}"
            )

            print(
                f"  contig = {contig}"
            )

            print(
                f"  contig_length = "
                f"{lengths.get(contig, 'NA')} bp"
            )

            print(
                f"  replicon_coordinates = "
                f"{r['START']}-{r['END']}"
            )

            print(
                f"  replicon_coverage = "
                f"{r['%COVERAGE']}%"
            )

            print(
                f"  replicon_identity = "
                f"{r['%IDENTITY']}%"
            )

            if args:

                print(
                    "  Acquired ARGs on same contig:"
                )

                for a in args:

                    print(
                        f"    {a['gene']}  "
                        f"{a['start']}-{a['end']}  "
                        f"cov={a['coverage']}%  "
                        f"id={a['identity']}%"
                    )

                    records.append({
                        "Sample": sample,
                        "Replicon": rep,
                        "Contig": contig,
                        "Contig_length":
                            lengths.get(
                                contig,
                                ""
                            ),
                        "Replicon_start":
                            r["START"],
                        "Replicon_end":
                            r["END"],
                        "Replicon_coverage":
                            r["%COVERAGE"],
                        "Replicon_identity":
                            r["%IDENTITY"],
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
                    })

            else:

                print(
                    "  Acquired ARGs on same contig: NONE"
                )

                records.append({
                    "Sample": sample,
                    "Replicon": rep,
                    "Contig": contig,
                    "Contig_length":
                        lengths.get(
                            contig,
                            ""
                        ),
                    "Replicon_start":
                        r["START"],
                    "Replicon_end":
                        r["END"],
                    "Replicon_coverage":
                        r["%COVERAGE"],
                    "Replicon_identity":
                        r["%IDENTITY"],
                    "ARG": "",
                    "ARG_start": "",
                    "ARG_end": "",
                    "ARG_coverage": "",
                    "ARG_identity": "",
                })

    if not found_any:

        print()
        print(
            f"{sample}: neither target "
            f"IncFIB replicon detected"
        )


outfile = (
    outdir /
    "IncFIB_ARG_same_contig.tsv"
)

fields = [
    "Sample",
    "Replicon",
    "Contig",
    "Contig_length",
    "Replicon_start",
    "Replicon_end",
    "Replicon_coverage",
    "Replicon_identity",
    "ARG",
    "ARG_start",
    "ARG_end",
    "ARG_coverage",
    "ARG_identity",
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

print()
print(
    "Output:",
    outfile
)
