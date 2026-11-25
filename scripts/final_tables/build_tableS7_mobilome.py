#!/usr/bin/env python3
import os

import csv
import statistics
from pathlib import Path


PROJECT = Path(os.environ.get("POULTRY_PROJECT", "/data/poultry_metagenome"))

ISE_METRICS = (
    PROJECT /
    "results/mobilome/analysis/"
    "ISEScan_sample_metrics.tsv"
)

ISE_FAMILIES = (
    PROJECT /
    "results/mobilome/analysis/"
    "ISEScan_family_copies_per_Mb.tsv"
)

INTEGRON = (
    PROJECT /
    "results/mobilome/analysis/"
    "IntegronFinder_sample_metrics.tsv"
)

PF_PREVALENCE = (
    PROJECT /
    "results/mobilome/analysis/"
    "PlasmidFinder_replicon_prevalence.tsv"
)

PF_MATRIX = (
    PROJECT /
    "results/mobilome/analysis/"
    "PlasmidFinder_presence_absence_matrix.tsv"
)

GENOMAD = (
    PROJECT /
    "results/mobilome/analysis/"
    "geNomad_sample_metrics.tsv"
)


SOURCE_DIR = (
    PROJECT /
    "results/final_thesis/source_data/mobilome"
)

OUT_DIR = (
    PROJECT /
    "results/final_thesis/supplementary_tables"
)


S7A_SOURCE = (
    SOURCE_DIR /
    "TableS7A_mobilome_sample_profiles_source_FINAL.tsv"
)

S7B_SOURCE = (
    SOURCE_DIR /
    "TableS7B_PlasmidFinder_replicons_source_FINAL.tsv"
)

S7C_SOURCE = (
    SOURCE_DIR /
    "TableS7C_ISEScan_family_density_source_FINAL.tsv"
)


S7A = (
    OUT_DIR /
    "TableS7A_mobilome_sample_profiles_FINAL.tsv"
)

S7B = (
    OUT_DIR /
    "TableS7B_PlasmidFinder_replicon_distribution_FINAL.tsv"
)

S7C = (
    OUT_DIR /
    "TableS7C_ISEScan_family_density_FINAL.tsv"
)


SAMPLES = [
    "GHJTC01A",
    "GHJTC02A",
    "GHJTC03A",
    "GHJTF01A",
    "GHJTF02A",
    "GHJTF03A",
]

COMMERCIAL = SAMPLES[:3]
FREE_RANGE = SAMPLES[3:]


def read_tsv(path):
    with open(path, newline="") as f:
        return list(
            csv.DictReader(
                f,
                delimiter="\t"
            )
        )


def classification_label(value):

    mapping = {
        "Core_6_of_6":
            "Core (6/6 farms)",

        "Commercial_exclusive_3_of_3":
            "Commercial-exclusive (3/3)",

        "Free_range_exclusive_3_of_3":
            "Free-range-exclusive (3/3)",

        "Commercial_core_not_exclusive":
            "Commercial core, also detected in free-range",

        "Free_range_core_not_exclusive":
            "Free-range core, also detected in commercial",

        "Singleton":
            "Singleton",

        "Other":
            "Other",
    }

    return mapping.get(
        value,
        value.replace("_", " ")
    )


# ============================================================
# READ FILES
# ============================================================

ise_rows = read_tsv(ISE_METRICS)
integron_rows = read_tsv(INTEGRON)
genomad_rows = read_tsv(GENOMAD)

pf_prev_rows = read_tsv(PF_PREVALENCE)
pf_matrix_rows = read_tsv(PF_MATRIX)

ise_family_rows = read_tsv(ISE_FAMILIES)


ise = {
    x["Sample"]: x
    for x in ise_rows
}

integron = {
    x["Sample"]: x
    for x in integron_rows
}

genomad = {
    x["Sample"]: x
    for x in genomad_rows
}

pf_matrix = {
    x["Replicon"]: x
    for x in pf_matrix_rows
}


for sample in SAMPLES:

    if sample not in ise:
        raise RuntimeError(
            f"{sample} missing from ISEScan metrics"
        )

    if sample not in integron:
        raise RuntimeError(
            f"{sample} missing from IntegronFinder metrics"
        )

    if sample not in genomad:
        raise RuntimeError(
            f"{sample} missing from geNomad metrics"
        )


# ============================================================
# PLASMIDFINDER REPLICON RICHNESS
# ============================================================

replicon_richness = {
    sample: 0
    for sample in SAMPLES
}

for row in pf_matrix_rows:

    for sample in SAMPLES:

        replicon_richness[sample] += int(
            float(
                row[sample]
            )
        )


# ============================================================
# TABLE S7A
# SAMPLE-LEVEL MOBILOME PROFILE
# ============================================================

rows_a = []


for sample in SAMPLES:

    i = ise[sample]
    g = genomad[sample]
    n = integron[sample]

    rows_a.append({

        "Sample":
            sample,

        "Group":
            i["Group"],

        "Assembly_Mb":
            float(
                i["Assembly_Mb"]
            ),

        "Complete_IS":
            int(
                i["Complete_IS"]
            ),

        "IS_copies_per_Mb":
            float(
                i["IS_copies_per_Mb"]
            ),

        "IS_family_richness":
            int(
                i["IS_family_richness"]
            ),

        "CALIN":
            int(
                n["CALIN"]
            ),

        "Complete_integrons":
            int(
                n["Complete_integrons"]
            ),

        "In0":
            int(
                n["In0"]
            ),

        "Total_attC":
            int(
                n["Total_attC"]
            ),

        "Complete_integrons_per_Mb":
            float(
                n["Complete_integrons_per_Mb"]
            ),

        "Total_attC_per_Mb":
            float(
                n["Total_attC_per_Mb"]
            ),

        "PlasmidFinder_replicon_richness":
            replicon_richness[
                sample
            ],

        "Virus_sequences_per_Mb":
            float(
                g["Virus_sequences_per_Mb"]
            ),

        "Proviruses":
            int(
                g["Proviruses"]
            ),

        "Proviruses_per_Mb":
            float(
                g["Proviruses_per_Mb"]
            ),

        "Provirus_bp_per_Mb":
            float(
                g["Provirus_bp_per_Mb"]
            ),

        "Plasmid_sequences_per_Mb":
            float(
                g["Plasmid_sequences_per_Mb"]
            ),

        "Plasmid_bp_per_Mb":
            float(
                g["Plasmid_bp_per_Mb"]
            ),
    })


source_fields_a = [
    "Sample",
    "Group",
    "Assembly_Mb",
    "Complete_IS",
    "IS_copies_per_Mb",
    "IS_family_richness",
    "CALIN",
    "Complete_integrons",
    "In0",
    "Total_attC",
    "Complete_integrons_per_Mb",
    "Total_attC_per_Mb",
    "PlasmidFinder_replicon_richness",
    "Virus_sequences_per_Mb",
    "Proviruses",
    "Proviruses_per_Mb",
    "Provirus_bp_per_Mb",
    "Plasmid_sequences_per_Mb",
    "Plasmid_bp_per_Mb",
]


with open(
    S7A_SOURCE,
    "w",
    newline=""
) as f:

    writer = csv.DictWriter(
        f,
        fieldnames=source_fields_a,
        delimiter="\t"
    )

    writer.writeheader()
    writer.writerows(rows_a)


table_fields_a = [
    "Sample",
    "Production system",
    "Complete IS elements",
    "IS copies/Mb",
    "IS family richness",
    "CALIN",
    "Complete integrons",
    "In0",
    "attC sites",
    "Complete integrons/Mb",
    "attC sites/Mb",
    "PlasmidFinder replicon richness",
    "Virus sequences/Mb",
    "Proviruses",
    "Proviruses/Mb",
    "Provirus bp/Mb",
    "geNomad plasmid sequences/Mb",
    "geNomad plasmid bp/Mb",
]


with open(
    S7A,
    "w",
    newline=""
) as f:

    writer = csv.DictWriter(
        f,
        fieldnames=table_fields_a,
        delimiter="\t"
    )

    writer.writeheader()

    for row in rows_a:

        group = (
            "Commercial housed-layer"
            if row["Group"] == "Commercial"
            else "Free-range"
        )

        writer.writerow({

            "Sample":
                row["Sample"],

            "Production system":
                group,

            "Complete IS elements":
                row["Complete_IS"],

            "IS copies/Mb":
                f"{row['IS_copies_per_Mb']:.3f}",

            "IS family richness":
                row["IS_family_richness"],

            "CALIN":
                row["CALIN"],

            "Complete integrons":
                row["Complete_integrons"],

            "In0":
                row["In0"],

            "attC sites":
                row["Total_attC"],

            "Complete integrons/Mb":
                f"{row['Complete_integrons_per_Mb']:.3f}",

            "attC sites/Mb":
                f"{row['Total_attC_per_Mb']:.3f}",

            "PlasmidFinder replicon richness":
                row["PlasmidFinder_replicon_richness"],

            "Virus sequences/Mb":
                f"{row['Virus_sequences_per_Mb']:.3f}",

            "Proviruses":
                row["Proviruses"],

            "Proviruses/Mb":
                f"{row['Proviruses_per_Mb']:.3f}",

            "Provirus bp/Mb":
                f"{row['Provirus_bp_per_Mb']:.1f}",

            "geNomad plasmid sequences/Mb":
                f"{row['Plasmid_sequences_per_Mb']:.3f}",

            "geNomad plasmid bp/Mb":
                f"{row['Plasmid_bp_per_Mb']:.1f}",
        })


# ============================================================
# TABLE S7B
# PLASMIDFINDER REPLICON DISTRIBUTION
# ============================================================

rows_b = []


for row in pf_prev_rows:

    replicon = row["Replicon"]

    if replicon not in pf_matrix:
        raise RuntimeError(
            f"{replicon} missing from PlasmidFinder matrix"
        )

    matrix = pf_matrix[
        replicon
    ]

    rows_b.append({

        "Replicon":
            replicon,

        "Accession":
            row["Accession"],

        "Product":
            row["Product"],

        **{
            sample:
                int(
                    float(
                        matrix[sample]
                    )
                )
            for sample in SAMPLES
        },

        "Commercial_prevalence":
            int(
                row[
                    "Commercial_prevalence"
                ]
            ),

        "Free_range_prevalence":
            int(
                row[
                    "Free_range_prevalence"
                ]
            ),

        "Total_prevalence":
            int(
                row[
                    "Total_prevalence"
                ]
            ),

        "Classification":
            row[
                "Classification"
            ],
    })


rows_b.sort(
    key=lambda x: (
        -x["Total_prevalence"],
        x["Replicon"]
    )
)


source_fields_b = [
    "Replicon",
    "Accession",
    "Product",
    *SAMPLES,
    "Commercial_prevalence",
    "Free_range_prevalence",
    "Total_prevalence",
    "Classification",
]


with open(
    S7B_SOURCE,
    "w",
    newline=""
) as f:

    writer = csv.DictWriter(
        f,
        fieldnames=source_fields_b,
        delimiter="\t"
    )

    writer.writeheader()
    writer.writerows(rows_b)


table_fields_b = [
    "Replicon",
    "Reference accession",
    "GHJTC01A",
    "GHJTC02A",
    "GHJTC03A",
    "GHJTF01A",
    "GHJTF02A",
    "GHJTF03A",
    "Commercial prevalence",
    "Free-range prevalence",
    "Overall prevalence",
    "Distribution category",
]


with open(
    S7B,
    "w",
    newline=""
) as f:

    writer = csv.DictWriter(
        f,
        fieldnames=table_fields_b,
        delimiter="\t"
    )

    writer.writeheader()

    for row in rows_b:

        writer.writerow({

            "Replicon":
                row["Replicon"],

            "Reference accession":
                row["Accession"],

            "GHJTC01A":
                row["GHJTC01A"],

            "GHJTC02A":
                row["GHJTC02A"],

            "GHJTC03A":
                row["GHJTC03A"],

            "GHJTF01A":
                row["GHJTF01A"],

            "GHJTF02A":
                row["GHJTF02A"],

            "GHJTF03A":
                row["GHJTF03A"],

            "Commercial prevalence":
                f"{row['Commercial_prevalence']}/3",

            "Free-range prevalence":
                f"{row['Free_range_prevalence']}/3",

            "Overall prevalence":
                f"{row['Total_prevalence']}/6",

            "Distribution category":
                classification_label(
                    row["Classification"]
                ),
        })


# ============================================================
# TABLE S7C
# ISESCAN FAMILY DENSITY
# ============================================================

rows_c = []


for row in ise_family_rows:

    family = row["Family"]

    values = {
        sample:
            float(
                row[sample]
            )
        for sample in SAMPLES
    }

    cmean = statistics.mean(
        values[s]
        for s in COMMERCIAL
    )

    fmean = statistics.mean(
        values[s]
        for s in FREE_RANGE
    )

    overall = statistics.mean(
        values.values()
    )

    rows_c.append({

        "Family":
            family,

        **values,

        "Commercial_mean":
            cmean,

        "Free_range_mean":
            fmean,

        "Overall_mean":
            overall,
    })


rows_c.sort(
    key=lambda x:
        -x["Overall_mean"]
)


source_fields_c = [
    "Family",
    *SAMPLES,
    "Commercial_mean",
    "Free_range_mean",
    "Overall_mean",
]


with open(
    S7C_SOURCE,
    "w",
    newline=""
) as f:

    writer = csv.DictWriter(
        f,
        fieldnames=source_fields_c,
        delimiter="\t"
    )

    writer.writeheader()
    writer.writerows(rows_c)


table_fields_c = [
    "IS family",
    "GHJTC01A",
    "GHJTC02A",
    "GHJTC03A",
    "GHJTF01A",
    "GHJTF02A",
    "GHJTF03A",
    "Commercial mean",
    "Free-range mean",
    "Overall mean",
]


with open(
    S7C,
    "w",
    newline=""
) as f:

    writer = csv.DictWriter(
        f,
        fieldnames=table_fields_c,
        delimiter="\t"
    )

    writer.writeheader()

    for row in rows_c:

        writer.writerow({

            "IS family":
                row["Family"],

            "GHJTC01A":
                f"{row['GHJTC01A']:.3f}",

            "GHJTC02A":
                f"{row['GHJTC02A']:.3f}",

            "GHJTC03A":
                f"{row['GHJTC03A']:.3f}",

            "GHJTF01A":
                f"{row['GHJTF01A']:.3f}",

            "GHJTF02A":
                f"{row['GHJTF02A']:.3f}",

            "GHJTF03A":
                f"{row['GHJTF03A']:.3f}",

            "Commercial mean":
                f"{row['Commercial_mean']:.3f}",

            "Free-range mean":
                f"{row['Free_range_mean']:.3f}",

            "Overall mean":
                f"{row['Overall_mean']:.3f}",
        })


# ============================================================
# SUMMARY
# ============================================================

core_replicons = [
    x["Replicon"]
    for x in rows_b
    if x[
        "Total_prevalence"
    ] == 6
]

commercial_exclusive = [
    x["Replicon"]
    for x in rows_b
    if (
        x["Commercial_prevalence"] == 3
        and
        x["Free_range_prevalence"] == 0
    )
]

free_exclusive = [
    x["Replicon"]
    for x in rows_b
    if (
        x["Commercial_prevalence"] == 0
        and
        x["Free_range_prevalence"] == 3
    )
]


print(
    "===== TABLE S7 COMPLETE ====="
)

print()

print(
    "PlasmidFinder replicon richness by sample:"
)

for sample in SAMPLES:

    print(
        f"{sample}\t"
        f"{replicon_richness[sample]}"
    )

print()

print(
    f"Total distinct PlasmidFinder replicons: "
    f"{len(rows_b)}"
)

print(
    "Core 6/6 replicons: "
    + (
        ", ".join(core_replicons)
        or "None"
    )
)

print(
    "Commercial-exclusive 3/3 replicons: "
    + (
        ", ".join(
            commercial_exclusive
        )
        or "None"
    )
)

print(
    "Free-range-exclusive 3/3 replicons: "
    + (
        ", ".join(
            free_exclusive
        )
        or "None"
    )
)

print()

print(
    f"ISEScan families: "
    f"{len(rows_c)}"
)

print()

print(
    "Final tables:"
)

print(S7A)
print(S7B)
print(S7C)
