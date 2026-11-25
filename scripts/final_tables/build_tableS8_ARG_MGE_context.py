#!/usr/bin/env python3
import os

import csv
from pathlib import Path
from collections import defaultdict


# ============================================================
# PATHS
# ============================================================

PROJECT = Path(os.environ.get("POULTRY_PROJECT", "/data/poultry_metagenome"))

PLASMID_SUMMARY = (
    PROJECT /
    "results/mobilome/analysis/"
    "geNomad_plasmid_ARG_sample_summary.tsv"
)

PLASMID_CONTEXT = (
    PROJECT /
    "results/mobilome/analysis/"
    "ResFinder_geNomad_plasmid_context.tsv"
)

PROVIRUS_CONTEXT = (
    PROJECT /
    "results/mobilome/analysis/"
    "ResFinder_geNomad_provirus_context.tsv"
)

INTEGRON_CONTEXT = (
    PROJECT /
    "results/mobilome/analysis/"
    "ResFinder_IntegronFinder_context.tsv"
)

IS_CONTEXT = (
    PROJECT /
    "results/mobilome/analysis/"
    "ResFinder_ISEScan_same_contig.tsv"
)

REPLICON_CONTEXT = (
    PROJECT /
    "results/mobilome/analysis/"
    "PlasmidFinder_ResFinder_same_contig.tsv"
)

INCFIB_CONTEXT = (
    PROJECT /
    "results/mobilome/analysis/"
    "IncFIB_ARG_same_contig.tsv"
)


SOURCE_A = (
    PROJECT /
    "results/final_thesis/source_data/resistance_ecology/"
    "TableS8A_ARG_MGE_linkage_summary_source_FINAL.tsv"
)

SOURCE_B = (
    PROJECT /
    "results/final_thesis/source_data/resistance_ecology/"
    "TableS8B_ARG_MGE_context_inventory_source_FINAL.tsv"
)

TABLE_A = (
    PROJECT /
    "results/final_thesis/supplementary_tables/"
    "TableS8A_ARG_MGE_linkage_summary_FINAL.tsv"
)

TABLE_B = (
    PROJECT /
    "results/final_thesis/supplementary_tables/"
    "TableS8B_ARG_MGE_context_inventory_FINAL.tsv"
)


SAMPLES = [
    "GHJTC01A",
    "GHJTC02A",
    "GHJTC03A",
    "GHJTF01A",
    "GHJTF02A",
    "GHJTF03A",
]


GROUP = {
    "GHJTC01A": "Commercial",
    "GHJTC02A": "Commercial",
    "GHJTC03A": "Commercial",
    "GHJTF01A": "Free-range",
    "GHJTF02A": "Free-range",
    "GHJTF03A": "Free-range",
}


# ============================================================
# HELPERS
# ============================================================

def read_tsv(path):

    with open(
        path,
        newline=""
    ) as f:

        return list(
            csv.DictReader(
                f,
                delimiter="\t"
            )
        )


def nonempty(value):

    return (
        str(value).strip()
        if value is not None
        else ""
    )


def pct(numerator, denominator):

    if denominator == 0:
        return 0.0

    return (
        numerator /
        denominator
    )


# ============================================================
# READ FILES
# ============================================================

plasmid_summary = read_tsv(
    PLASMID_SUMMARY
)

plasmid_context = read_tsv(
    PLASMID_CONTEXT
)

provirus_context = read_tsv(
    PROVIRUS_CONTEXT
)

integron_context = read_tsv(
    INTEGRON_CONTEXT
)

is_context = read_tsv(
    IS_CONTEXT
)

replicon_context = read_tsv(
    REPLICON_CONTEXT
)

incfib_context = read_tsv(
    INCFIB_CONTEXT
)


summary_by_sample = {
    row["Sample"]: row
    for row in plasmid_summary
}


# ============================================================
# UNIQUE ARG-HIT KEYS
#
# ISEScan can report the same ARG against >1 IS element.
# Count the ARG hit only once for sample-level fractions.
# ============================================================

def arg_key(row):

    return (
        row.get("Sample", ""),
        row.get("Contig", ""),
        row.get("ARG", ""),
        row.get("ARG_start", ""),
        row.get("ARG_end", ""),
    )


is_unique = defaultdict(set)

for row in is_context:

    is_unique[
        row["Sample"]
    ].add(
        arg_key(row)
    )


integron_overlap_unique = defaultdict(set)
integron_complete_unique = defaultdict(set)

for row in integron_context:

    if (
        row.get(
            "Overlap",
            ""
        ).strip().upper()
        == "YES"
    ):

        key = arg_key(row)

        integron_overlap_unique[
            row["Sample"]
        ].add(
            key
        )

        if (
            row.get(
                "Integron_type",
                ""
            ).strip().lower()
            == "complete"
        ):

            integron_complete_unique[
                row["Sample"]
            ].add(
                key
            )


provirus_unique = defaultdict(set)

for row in provirus_context:

    if not nonempty(
        row.get("Sample", "")
    ):
        continue

    if not nonempty(
        row.get("ARG", "")
    ):
        continue

    provirus_unique[
        row["Sample"]
    ].add(
        arg_key(row)
    )


replicon_unique = defaultdict(set)

for row in replicon_context:

    if nonempty(
        row.get("ARG", "")
    ):

        replicon_unique[
            row["Sample"]
        ].add(
            arg_key(row)
        )


# ============================================================
# COMMERCIAL-EXCLUSIVE IncFIB CHECK
# ============================================================

incfib_arg_links = defaultdict(int)

for row in incfib_context:

    if nonempty(
        row.get("ARG", "")
    ):

        incfib_arg_links[
            row["Sample"]
        ] += 1


# ============================================================
# TABLE S8A
# SAMPLE-LEVEL LINKAGE SUMMARY
# ============================================================

rows_a = []


for sample in SAMPLES:

    summary = summary_by_sample[
        sample
    ]

    total_hits = int(
        summary[
            "Total_ResFinder_hits"
        ]
    )

    plasmid_hits = int(
        summary[
            "Plasmid_ARG_hits"
        ]
    )

    is_hits = len(
        is_unique[
            sample
        ]
    )

    integron_hits = len(
        integron_overlap_unique[
            sample
        ]
    )

    complete_integron_hits = len(
        integron_complete_unique[
            sample
        ]
    )

    provirus_hits = len(
        provirus_unique[
            sample
        ]
    )

    replicon_hits = len(
        replicon_unique[
            sample
        ]
    )


    rows_a.append({

        "Sample":
            sample,

        "Group":
            GROUP[
                sample
            ],

        "Total_ResFinder_hits":
            total_hits,

        "geNomad_plasmid_ARG_hits":
            plasmid_hits,

        "geNomad_plasmid_ARG_fraction":
            pct(
                plasmid_hits,
                total_hits
            ),

        "ARG_bearing_geNomad_plasmid_contigs":
            int(
                summary[
                    "ARG_bearing_plasmid_contigs"
                ]
            ),

        "IS_same_contig_ARG_hits":
            is_hits,

        "IS_same_contig_ARG_fraction":
            pct(
                is_hits,
                total_hits
            ),

        "Integron_overlap_ARG_hits":
            integron_hits,

        "Integron_overlap_ARG_fraction":
            pct(
                integron_hits,
                total_hits
            ),

        "Complete_integron_ARG_hits":
            complete_integron_hits,

        "Provirus_overlap_ARG_hits":
            provirus_hits,

        "Provirus_overlap_ARG_fraction":
            pct(
                provirus_hits,
                total_hits
            ),

        "PlasmidFinder_same_contig_ARG_hits":
            replicon_hits,

        "Commercial_IncFIB_ARG_same_contig_hits":
            incfib_arg_links[
                sample
            ],
    })


source_fields_a = [
    "Sample",
    "Group",
    "Total_ResFinder_hits",
    "geNomad_plasmid_ARG_hits",
    "geNomad_plasmid_ARG_fraction",
    "ARG_bearing_geNomad_plasmid_contigs",
    "IS_same_contig_ARG_hits",
    "IS_same_contig_ARG_fraction",
    "Integron_overlap_ARG_hits",
    "Integron_overlap_ARG_fraction",
    "Complete_integron_ARG_hits",
    "Provirus_overlap_ARG_hits",
    "Provirus_overlap_ARG_fraction",
    "PlasmidFinder_same_contig_ARG_hits",
    "Commercial_IncFIB_ARG_same_contig_hits",
]


with open(
    SOURCE_A,
    "w",
    newline=""
) as f:

    writer = csv.DictWriter(
        f,
        fieldnames=source_fields_a,
        delimiter="\t"
    )

    writer.writeheader()

    writer.writerows(
        rows_a
    )


table_fields_a = [
    "Sample",
    "Production system",
    "Total ResFinder hits",
    "ARG hits on geNomad plasmid-derived contigs",
    "Plasmid-associated ARG fraction (%)",
    "ARG-bearing geNomad plasmid-derived contigs",
    "ARG hits sharing contig with complete IS",
    "IS-linked ARG fraction (%)",
    "ARG hits overlapping integron structures",
    "Integron-linked ARG fraction (%)",
    "ARG hits in complete integrons",
    "ARG hits overlapping proviruses",
    "Provirus-linked ARG fraction (%)",
    "ARG hits sharing contig with PlasmidFinder marker",
    "ARG hits sharing contig with commercial-specific IncFIB markers",
]


with open(
    TABLE_A,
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

        writer.writerow({

            "Sample":
                row["Sample"],

            "Production system":
                (
                    "Commercial housed-layer"
                    if row[
                        "Group"
                    ] == "Commercial"
                    else "Free-range"
                ),

            "Total ResFinder hits":
                row[
                    "Total_ResFinder_hits"
                ],

            "ARG hits on geNomad plasmid-derived contigs":
                row[
                    "geNomad_plasmid_ARG_hits"
                ],

            "Plasmid-associated ARG fraction (%)":
                f"{100 * row['geNomad_plasmid_ARG_fraction']:.1f}",

            "ARG-bearing geNomad plasmid-derived contigs":
                row[
                    "ARG_bearing_geNomad_plasmid_contigs"
                ],

            "ARG hits sharing contig with complete IS":
                row[
                    "IS_same_contig_ARG_hits"
                ],

            "IS-linked ARG fraction (%)":
                f"{100 * row['IS_same_contig_ARG_fraction']:.1f}",

            "ARG hits overlapping integron structures":
                row[
                    "Integron_overlap_ARG_hits"
                ],

            "Integron-linked ARG fraction (%)":
                f"{100 * row['Integron_overlap_ARG_fraction']:.1f}",

            "ARG hits in complete integrons":
                row[
                    "Complete_integron_ARG_hits"
                ],

            "ARG hits overlapping proviruses":
                row[
                    "Provirus_overlap_ARG_hits"
                ],

            "Provirus-linked ARG fraction (%)":
                f"{100 * row['Provirus_overlap_ARG_fraction']:.1f}",

            "ARG hits sharing contig with PlasmidFinder marker":
                row[
                    "PlasmidFinder_same_contig_ARG_hits"
                ],

            "ARG hits sharing contig with commercial-specific IncFIB markers":
                row[
                    "Commercial_IncFIB_ARG_same_contig_hits"
                ],
        })


# ============================================================
# TABLE S8B
# STANDARDIZED FULL CONTEXT INVENTORY
# ============================================================

inventory = []


# ------------------------------------------------------------
# geNomad plasmid-classified contigs
# ------------------------------------------------------------

for row in plasmid_context:

    inventory.append({

        "Context_type":
            "geNomad plasmid-derived contig",

        "Sample":
            row["Sample"],

        "Group":
            GROUP[
                row["Sample"]
            ],

        "ARG":
            row["ARG"],

        "Contig":
            row["Contig"],

        "ARG_start":
            row["ARG_start"],

        "ARG_end":
            row["ARG_end"],

        "ARG_coverage_percent":
            row["Coverage"],

        "ARG_identity_percent":
            row["Identity"],

        "MGE_or_structure":
            "geNomad plasmid classification",

        "MGE_detail":
            "",

        "MGE_start":
            "",

        "MGE_end":
            "",

        "Relationship":
            "ARG located on plasmid-classified contig",

        "Distance_bp":
            "0",
    })


# ------------------------------------------------------------
# Complete ISEScan elements on same contig
# ------------------------------------------------------------

for row in is_context:

    inventory.append({

        "Context_type":
            "Complete IS same contig",

        "Sample":
            row["Sample"],

        "Group":
            GROUP[
                row["Sample"]
            ],

        "ARG":
            row["ARG"],

        "Contig":
            row["Contig"],

        "ARG_start":
            row["ARG_start"],

        "ARG_end":
            row["ARG_end"],

        "ARG_coverage_percent":
            row["ARG_coverage"],

        "ARG_identity_percent":
            row["ARG_identity"],

        "MGE_or_structure":
            row["IS_family"],

        "MGE_detail":
            row["IS_cluster"],

        "MGE_start":
            row["IS_start"],

        "MGE_end":
            row["IS_end"],

        "Relationship":
            "ARG and complete IS on same assembled contig",

        "Distance_bp":
            row[
                "ARG_IS_distance_bp"
            ],
    })


# ------------------------------------------------------------
# IntegronFinder structures
# ------------------------------------------------------------

for row in integron_context:

    overlap = (
        row[
            "Overlap"
        ].strip().upper()
        == "YES"
    )

    fully_inside = (
        row[
            "Fully_inside"
        ].strip().upper()
        == "YES"
    )

    if overlap and fully_inside:
        relationship = (
            "ARG fully within IntegronFinder structure"
        )

    elif overlap:
        relationship = (
            "ARG overlaps IntegronFinder structure"
        )

    else:
        relationship = (
            "ARG on same contig but outside IntegronFinder structure"
        )


    detail = (
        f"{row['Integron_type']}; "
        f"attC={row['attC_count']}; "
        f"intI={row['intI_count']}"
    )


    inventory.append({

        "Context_type":
            "IntegronFinder structure",

        "Sample":
            row["Sample"],

        "Group":
            GROUP[
                row["Sample"]
            ],

        "ARG":
            row["ARG"],

        "Contig":
            row["Contig"],

        "ARG_start":
            row["ARG_start"],

        "ARG_end":
            row["ARG_end"],

        "ARG_coverage_percent":
            "",

        "ARG_identity_percent":
            "",

        "MGE_or_structure":
            row["Integron_ID"],

        "MGE_detail":
            detail,

        "MGE_start":
            row["Integron_start"],

        "MGE_end":
            row["Integron_end"],

        "Relationship":
            relationship,

        "Distance_bp":
            row["Distance_bp"],
    })


# ------------------------------------------------------------
# PlasmidFinder markers on same contig
# ------------------------------------------------------------

for row in replicon_context:

    inventory.append({

        "Context_type":
            "PlasmidFinder marker same contig",

        "Sample":
            row["Sample"],

        "Group":
            GROUP[
                row["Sample"]
            ],

        "ARG":
            row["ARG"],

        "Contig":
            row["Contig"],

        "ARG_start":
            row["ARG_start"],

        "ARG_end":
            row["ARG_end"],

        "ARG_coverage_percent":
            row["ARG_coverage"],

        "ARG_identity_percent":
            row["ARG_identity"],

        "MGE_or_structure":
            row["Replicon"],

        "MGE_detail":
            (
                f"replicon coverage="
                f"{row['Replicon_coverage']}%; "
                f"identity="
                f"{row['Replicon_identity']}%"
            ),

        "MGE_start":
            row["Replicon_start"],

        "MGE_end":
            row["Replicon_end"],

        "Relationship":
            "ARG and PlasmidFinder marker on same assembled contig",

        "Distance_bp":
            row[
                "Midpoint_distance_bp"
            ],
    })


inventory.sort(
    key=lambda x: (
        x["Sample"],
        x["Context_type"],
        x["Contig"],
        x["ARG"]
    )
)


fields_b = [
    "Context_type",
    "Sample",
    "Group",
    "ARG",
    "Contig",
    "ARG_start",
    "ARG_end",
    "ARG_coverage_percent",
    "ARG_identity_percent",
    "MGE_or_structure",
    "MGE_detail",
    "MGE_start",
    "MGE_end",
    "Relationship",
    "Distance_bp",
]


with open(
    SOURCE_B,
    "w",
    newline=""
) as f:

    writer = csv.DictWriter(
        f,
        fieldnames=fields_b,
        delimiter="\t"
    )

    writer.writeheader()
    writer.writerows(
        inventory
    )


table_fields_b = [
    "Evidence type",
    "Sample",
    "Production system",
    "ARG",
    "Contig",
    "ARG coordinates",
    "ARG coverage (%)",
    "ARG identity (%)",
    "MGE / structure",
    "MGE details",
    "MGE coordinates",
    "Relationship",
    "Distance (bp)",
]


with open(
    TABLE_B,
    "w",
    newline=""
) as f:

    writer = csv.DictWriter(
        f,
        fieldnames=table_fields_b,
        delimiter="\t"
    )

    writer.writeheader()

    for row in inventory:

        arg_coord = (
            f"{row['ARG_start']}-"
            f"{row['ARG_end']}"
        )

        if (
            row["MGE_start"]
            and
            row["MGE_end"]
        ):
            mge_coord = (
                f"{row['MGE_start']}-"
                f"{row['MGE_end']}"
            )
        else:
            mge_coord = ""


        writer.writerow({

            "Evidence type":
                row["Context_type"],

            "Sample":
                row["Sample"],

            "Production system":
                (
                    "Commercial housed-layer"
                    if row["Group"]
                    == "Commercial"
                    else "Free-range"
                ),

            "ARG":
                row["ARG"],

            "Contig":
                row["Contig"],

            "ARG coordinates":
                arg_coord,

            "ARG coverage (%)":
                row[
                    "ARG_coverage_percent"
                ],

            "ARG identity (%)":
                row[
                    "ARG_identity_percent"
                ],

            "MGE / structure":
                row[
                    "MGE_or_structure"
                ],

            "MGE details":
                row[
                    "MGE_detail"
                ],

            "MGE coordinates":
                mge_coord,

            "Relationship":
                row[
                    "Relationship"
                ],

            "Distance (bp)":
                row[
                    "Distance_bp"
                ],
        })


# ============================================================
# VALIDATION / SUMMARY
# ============================================================

print(
    "===== TABLE S8 COMPLETE ====="
)

print()

print(
    "Sample\tTotalARG\tPlasmid\tIS\tIntegron\t"
    "Complete_integron\tProvirus\tPF_marker\tIncFIB_ARG"
)

for row in rows_a:

    print(
        f"{row['Sample']}\t"
        f"{row['Total_ResFinder_hits']}\t"
        f"{row['geNomad_plasmid_ARG_hits']}\t"
        f"{row['IS_same_contig_ARG_hits']}\t"
        f"{row['Integron_overlap_ARG_hits']}\t"
        f"{row['Complete_integron_ARG_hits']}\t"
        f"{row['Provirus_overlap_ARG_hits']}\t"
        f"{row['PlasmidFinder_same_contig_ARG_hits']}\t"
        f"{row['Commercial_IncFIB_ARG_same_contig_hits']}"
    )


print()

print(
    f"Detailed context rows: {len(inventory)}"
)

print(
    f"geNomad plasmid context rows: "
    f"{len(plasmid_context)}"
)

print(
    f"ISEScan context rows: "
    f"{len(is_context)}"
)

print(
    f"IntegronFinder context rows: "
    f"{len(integron_context)}"
)

print(
    f"PlasmidFinder context rows: "
    f"{len(replicon_context)}"
)

print(
    f"geNomad provirus ARG overlaps: "
    f"{sum(len(x) for x in provirus_unique.values())}"
)

print(
    f"Commercial-specific IncFIB ARG same-contig links: "
    f"{sum(incfib_arg_links.values())}"
)

print()

print(
    "Final supplementary tables:"
)

print(TABLE_A)
print(TABLE_B)
