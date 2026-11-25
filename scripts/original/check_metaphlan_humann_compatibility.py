#!/usr/bin/env python3

from pathlib import Path
import pandas as pd

BASE = Path("/data/poultry_metagenome")

CHOCO = Path("/data/databases/chocophlan")

PROFILE_DIR = (
    BASE /
    "results/taxonomy/metaphlan/profiles"
)

OUTDIR = (
    BASE /
    "results/functional/humann/taxonomic_profiles"
)

OUTDIR.mkdir(
    parents=True,
    exist_ok=True
)

samples = [
    "GHJTF01A",
    "GHJTF02A",
    "GHJTF03A",
    "GHJTC01A",
    "GHJTC02A",
    "GHJTC03A"
]

# ============================================================
# BUILD SET OF SPECIES AVAILABLE IN HUMANN CHOCOPHLAN
# ============================================================

available = set()

for f in CHOCO.glob(
    "g__*.s__*.centroids.v201901_v31.ffn.gz"
):

    name = f.name

    # Remove database suffix
    taxon = name.split(
        ".centroids."
    )[0]

    # Example:
    # g__Bacteroides.s__Bacteroides_fragilis
    if ".s__" not in taxon:
        continue

    genus, species = taxon.split(
        ".s__",
        1
    )

    key = (
        genus +
        "|s__" +
        species
    )

    available.add(
        key.lower()
    )

print(
    f"ChocoPhlAn species available: "
    f"{len(available):,}"
)

print()

summary_rows = []

# ============================================================
# PROCESS EACH METAPHLAN PROFILE
# ============================================================

for sample in samples:

    infile = (
        PROFILE_DIR /
        f"{sample}_profile.tsv"
    )

    rows = []

    species_total = 0.0
    matched_total = 0.0
    unmatched_total = 0.0

    species_count = 0
    matched_count = 0
    unmatched_count = 0

    with open(infile) as handle:

        for line in handle:

            if line.startswith("#"):
                continue

            line = line.rstrip("\n")

            if not line:
                continue

            fields = line.split("\t")

            if len(fields) < 3:
                continue

            clade = fields[0]

            # Species-level lines only
            if "|s__" not in clade:
                continue

            # Exclude deeper strain-like levels
            terminal = clade.split("|")[-1]

            if not terminal.startswith("s__"):
                continue

            try:
                abundance = float(
                    fields[2]
                )
            except ValueError:
                continue

            parts = clade.split("|")

            genus = None
            species = None

            for part in parts:

                if part.startswith("g__"):
                    genus = part

                elif part.startswith("s__"):
                    species = part

            if genus is None or species is None:
                continue

            species_count += 1
            species_total += abundance

            key = (
                genus +
                "|" +
                species
            )

            if key.lower() in available:

                matched_count += 1
                matched_total += abundance

                rows.append({
                    "taxon": key,
                    "relative_abundance": abundance
                })

            else:

                unmatched_count += 1
                unmatched_total += abundance

    # ========================================================
    # WRITE HUMANN-COMPATIBLE TWO-COLUMN PROFILE
    # ========================================================

    custom = pd.DataFrame(rows)

    if not custom.empty:

        custom = (
            custom
            .groupby(
                "taxon",
                as_index=False
            )["relative_abundance"]
            .sum()
            .sort_values(
                "relative_abundance",
                ascending=False
            )
        )

    outfile = (
        OUTDIR /
        f"{sample}_humann_taxonomic_profile.tsv"
    )

    custom.to_csv(
        outfile,
        sep="\t",
        index=False,
        header=False
    )

    if species_total > 0:

        abundance_coverage = (
            matched_total /
            species_total *
            100
        )

    else:

        abundance_coverage = 0.0

    summary_rows.append({
        "SampleID": sample,
        "MetaPhlAn_species_count": species_count,
        "Matched_species_count": matched_count,
        "Unmatched_species_count": unmatched_count,
        "Species_abundance_total": species_total,
        "Matched_abundance": matched_total,
        "Unmatched_abundance": unmatched_total,
        "Matched_abundance_percent": abundance_coverage
    })

# ============================================================
# SAVE SUMMARY
# ============================================================

summary = pd.DataFrame(
    summary_rows
)

summary_file = (
    OUTDIR /
    "metaphlan_to_chocophlan_compatibility.tsv"
)

summary.to_csv(
    summary_file,
    sep="\t",
    index=False
)

print(
    "===== METAPHLAN -> HUMANN CHOCOPHLAN COMPATIBILITY ====="
)

print()

print(
    summary.to_string(
        index=False,
        formatters={
            "Species_abundance_total":
                "{:.3f}".format,
            "Matched_abundance":
                "{:.3f}".format,
            "Unmatched_abundance":
                "{:.3f}".format,
            "Matched_abundance_percent":
                "{:.2f}".format
        }
    )
)

print()
print(
    f"Summary written to:\n{summary_file}"
)
