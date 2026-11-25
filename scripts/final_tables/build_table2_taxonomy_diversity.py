#!/usr/bin/env python3
import os

import csv
from pathlib import Path

PROJECT = Path(os.environ.get("POULTRY_PROJECT", "/data/poultry_metagenome"))

METADATA = (
    PROJECT /
    "metadata/sample_metadata.tsv"
)

ALPHA = (
    PROJECT /
    "results/taxonomy/metaphlan/diversity/"
    "alpha_diversity_species.tsv"
)

GENUS = (
    PROJECT /
    "results/taxonomy/metaphlan/rank_tables/"
    "metaphlan_genus.tsv"
)

SPECIES = (
    PROJECT /
    "results/taxonomy/metaphlan/rank_tables/"
    "metaphlan_species.tsv"
)

SOURCE_OUT = (
    PROJECT /
    "results/final_thesis/source_data/taxonomy/"
    "Table2_taxonomy_diversity_source.tsv"
)

TABLE_OUT = (
    PROJECT /
    "results/final_thesis/tables/"
    "Table2_taxonomic_and_diversity_characteristics.tsv"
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


def clean_taxon(name):
    return (
        name
        .replace("_", " ")
        .strip()
    )


def final_taxon(clade):
    return clean_taxon(
        clade.split("|")[-1]
        .replace("g__", "")
        .replace("s__", "")
    )


# ============================================================
# METADATA
# ============================================================

metadata = {
    row["SampleID"]: row
    for row in read_tsv(METADATA)
}


# ============================================================
# ALPHA DIVERSITY
# ============================================================

alpha = {
    row["SampleID"]: row
    for row in read_tsv(ALPHA)
}


# ============================================================
# DOMINANT TAXON FUNCTION
# ============================================================

def dominant_taxa(path):

    rows = read_tsv(path)

    output = {}

    for sample in SAMPLES:

        best = None
        best_value = -1.0

        for row in rows:

            try:
                value = float(
                    row[sample]
                )
            except (ValueError, KeyError):
                continue

            if value > best_value:

                best_value = value
                best = row["clade_name"]

        output[sample] = (
            final_taxon(best),
            best_value
        )

    return output


dominant_genus = dominant_taxa(
    GENUS
)

dominant_species = dominant_taxa(
    SPECIES
)


# ============================================================
# BUILD SOURCE ROWS
# ============================================================

source_rows = []

for sample in SAMPLES:

    a = alpha[sample]
    m = metadata[sample]

    genus_name, genus_abund = (
        dominant_genus[sample]
    )

    species_name, species_abund = (
        dominant_species[sample]
    )

    source_rows.append({

        "SampleID":
            sample,

        "ManagementSystem":
            m["ManagementSystem"],

        "Observed_species":
            int(
                float(
                    a["Observed_species"]
                )
            ),

        "Species_ge_0.01pct":
            int(
                float(
                    a["Species_ge_0.01pct"]
                )
            ),

        "Species_ge_0.1pct":
            int(
                float(
                    a["Species_ge_0.1pct"]
                )
            ),

        "Shannon":
            float(
                a["Shannon"]
            ),

        "Simpson_1_D":
            float(
                a["Simpson_1_D"]
            ),

        "Pielou_evenness":
            float(
                a["Pielou_evenness"]
            ),

        "Dominant_genus":
            genus_name,

        "Dominant_genus_relative_abundance_percent":
            genus_abund,

        "Dominant_species":
            species_name,

        "Dominant_species_relative_abundance_percent":
            species_abund,
    })


# ============================================================
# WRITE FULL SOURCE TABLE
# ============================================================

SOURCE_OUT.parent.mkdir(
    parents=True,
    exist_ok=True
)

TABLE_OUT.parent.mkdir(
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
# POLISHED TABLE
# ============================================================

fields = [
    "Sample",
    "Production system",
    "Observed species",
    "Species >=0.1%",
    "Shannon",
    "Simpson (1-D)",
    "Pielou evenness",
    "Dominant genus",
    "Genus abundance (%)",
    "Dominant species",
    "Species abundance (%)",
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

            "Observed species":
                row["Observed_species"],

            "Species >=0.1%":
                row["Species_ge_0.1pct"],

            "Shannon":
                f"{row['Shannon']:.3f}",

            "Simpson (1-D)":
                f"{row['Simpson_1_D']:.3f}",

            "Pielou evenness":
                f"{row['Pielou_evenness']:.3f}",

            "Dominant genus":
                row["Dominant_genus"],

            "Genus abundance (%)":
                f"{row['Dominant_genus_relative_abundance_percent']:.2f}",

            "Dominant species":
                row["Dominant_species"],

            "Species abundance (%)":
                f"{row['Dominant_species_relative_abundance_percent']:.2f}",
        })


# ============================================================
# CONSOLE
# ============================================================

print(
    "===== TABLE 2 COMPLETE ====="
)

print()

for row in source_rows:

    print(
        f"{row['SampleID']}: "
        f"Observed={row['Observed_species']}, "
        f"Shannon={row['Shannon']:.3f}, "
        f"dominant genus={row['Dominant_genus']} "
        f"({row['Dominant_genus_relative_abundance_percent']:.2f}%), "
        f"dominant species={row['Dominant_species']} "
        f"({row['Dominant_species_relative_abundance_percent']:.2f}%)"
    )

print()
print(SOURCE_OUT)
print(TABLE_OUT)
