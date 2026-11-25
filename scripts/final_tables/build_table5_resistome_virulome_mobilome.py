#!/usr/bin/env python3
import os

import csv
from pathlib import Path

PROJECT = Path(os.environ.get("POULTRY_PROJECT", "/data/poultry_metagenome"))

INPUT = (
    PROJECT /
    "results/final_thesis/source_data/resistance_ecology/"
    "resistance_ecology_six_farm_matrix.tsv"
)

SOURCE_OUT = (
    PROJECT /
    "results/final_thesis/source_data/resistance_ecology/"
    "Table5_resistome_virulome_mobilome_source.tsv"
)

TABLE_OUT = (
    PROJECT /
    "results/final_thesis/tables/"
    "Table5_resistome_virulome_mobilome_characteristics.tsv"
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
        return list(
            csv.DictReader(
                f,
                delimiter="\t"
            )
        )


def system_label(group):
    if group == "Commercial":
        return "Commercial housed-layer"
    if group == "Free_range":
        return "Free-range"
    return group.replace("_", " ")


def yes_no(value):
    return (
        "Yes"
        if int(float(value)) == 1
        else "No"
    )


# ============================================================
# READ MATRIX
# ============================================================

rows = read_tsv(INPUT)

lookup = {
    row["Sample"]: row
    for row in rows
}


# ============================================================
# VALIDATE SAMPLES
# ============================================================

for sample in SAMPLES:

    if sample not in lookup:
        raise RuntimeError(
            f"{sample} missing from integrated resistance matrix"
        )


# ============================================================
# BUILD SOURCE DATA
# ============================================================

source_rows = []

for sample in SAMPLES:

    r = lookup[sample]

    source_rows.append({

        "Sample":
            sample,

        "Group":
            r["Group"],

        "ResFinder_ARG_richness":
            int(
                float(
                    r["ResFinder_ARG_richness"]
                )
            ),

        "KMA_ARG_burden_per_million_pairs":
            float(
                r["KMA_ARG_burden_per_million_pairs"]
            ),

        "VFDB_gene_richness":
            int(
                float(
                    r["VFDB_gene_richness"]
                )
            ),

        "IS_copies_per_Mb":
            float(
                r["IS_copies_per_Mb"]
            ),

        "Complete_integrons_per_Mb":
            float(
                r["Complete_integrons_per_Mb"]
            ),

        "Total_attC_per_Mb":
            float(
                r["Total_attC_per_Mb"]
            ),

        "PlasmidFinder_replicon_richness":
            int(
                float(
                    r["PlasmidFinder_replicon_richness"]
                )
            ),

        "geNomad_plasmid_sequences_per_Mb":
            float(
                r["geNomad_plasmid_sequences_per_Mb"]
            ),

        "Fraction_ARG_hits_on_plasmid_contigs":
            float(
                r["Fraction_ARG_hits_on_plasmid_contigs"]
            ),

        "Provirus_bp_per_Mb":
            float(
                r["Provirus_bp_per_Mb"]
            ),

        "mphA_present":
            int(
                float(
                    r["mphA_present"]
                )
            ),

        "mphA_Mrx_same_contig":
            int(
                float(
                    r["mphA_Mrx_same_contig"]
                )
            ),

        "mphA_complete_IS6_same_contig":
            int(
                float(
                    r["mphA_complete_IS6_same_contig"]
                )
            ),

        "mphA_geNomad_plasmid_contig":
            int(
                float(
                    r["mphA_geNomad_plasmid_contig"]
                )
            ),

        "mphA_Mrx_plasmid_locus":
            int(
                float(
                    r["mphA_Mrx_plasmid_locus"]
                )
            ),
    })


# ============================================================
# WRITE SOURCE TABLE
# ============================================================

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

table_fields = [
    "Sample",
    "Production system",
    "Acquired ARG richness",
    "KMA ARG burden per million read pairs",
    "VFDB gene richness",
    "IS copies per Mb",
    "Complete integrons per Mb",
    "attC sites per Mb",
    "Plasmid replicon richness",
    "geNomad plasmid sequences per Mb",
    "ARG hits on plasmid-derived contigs (%)",
    "Provirus bp per Mb",
    "mph(A)-mrx plasmid-associated locus",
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
                row["Sample"],

            "Production system":
                system_label(
                    row["Group"]
                ),

            "Acquired ARG richness":
                row["ResFinder_ARG_richness"],

            "KMA ARG burden per million read pairs":
                f"{row['KMA_ARG_burden_per_million_pairs']:.2f}",

            "VFDB gene richness":
                row["VFDB_gene_richness"],

            "IS copies per Mb":
                f"{row['IS_copies_per_Mb']:.3f}",

            "Complete integrons per Mb":
                f"{row['Complete_integrons_per_Mb']:.3f}",

            "attC sites per Mb":
                f"{row['Total_attC_per_Mb']:.3f}",

            "Plasmid replicon richness":
                row["PlasmidFinder_replicon_richness"],

            "geNomad plasmid sequences per Mb":
                f"{row['geNomad_plasmid_sequences_per_Mb']:.3f}",

            "ARG hits on plasmid-derived contigs (%)":
                f"{100 * row['Fraction_ARG_hits_on_plasmid_contigs']:.1f}",

            "Provirus bp per Mb":
                f"{row['Provirus_bp_per_Mb']:.1f}",

            "mph(A)-mrx plasmid-associated locus":
                yes_no(
                    row["mphA_Mrx_plasmid_locus"]
                ),
        })


# ============================================================
# CONSOLE SUMMARY
# ============================================================

print(
    "===== TABLE 5 COMPLETE ====="
)

print()

print(
    "Sample\tARG_richness\tKMA_burden\tVFDB\tIS_perMb\t"
    "Integrons_perMb\tattC_perMb\tReplicons\tPlasmidSeq_perMb\t"
    "ARG_plasmid_%\tProvirus_bp_perMb\tmphA_locus"
)

for row in source_rows:

    print(
        f"{row['Sample']}\t"
        f"{row['ResFinder_ARG_richness']}\t"
        f"{row['KMA_ARG_burden_per_million_pairs']:.2f}\t"
        f"{row['VFDB_gene_richness']}\t"
        f"{row['IS_copies_per_Mb']:.3f}\t"
        f"{row['Complete_integrons_per_Mb']:.3f}\t"
        f"{row['Total_attC_per_Mb']:.3f}\t"
        f"{row['PlasmidFinder_replicon_richness']}\t"
        f"{row['geNomad_plasmid_sequences_per_Mb']:.3f}\t"
        f"{100 * row['Fraction_ARG_hits_on_plasmid_contigs']:.1f}\t"
        f"{row['Provirus_bp_per_Mb']:.1f}\t"
        f"{yes_no(row['mphA_Mrx_plasmid_locus'])}"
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
