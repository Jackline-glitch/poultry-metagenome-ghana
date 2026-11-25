#!/usr/bin/env python3
import os

import csv
import re
from pathlib import Path
from collections import defaultdict


# ============================================================
# PATHS
# ============================================================

PROJECT = Path(os.environ.get("POULTRY_PROJECT", "/data/poultry_metagenome"))

FEATURE_MAP = (
    PROJECT /
    "results/final_thesis/source_data/resistance_ecology/"
    "mphA_three_farm_feature_map.tsv"
)

STATUS = (
    PROJECT /
    "results/final_thesis/source_data/resistance_ecology/"
    "mphA_locus_integrated_status.tsv"
)

CONSERVATION = (
    PROJECT /
    "results/final_thesis/source_data/resistance_ecology/"
    "Figure4_mphA_locus_conservation_summary_v2.tsv"
)

BLAST = (
    PROJECT /
    "results/final_thesis/source_data/resistance_ecology/"
    "mphA_pairwise_blast.tsv"
)

SOURCE_ARCH = (
    PROJECT /
    "results/final_thesis/source_data/resistance_ecology/"
    "Table7_mphA_locus_architecture_source_FINAL.tsv"
)

SOURCE_CONSERVATION = (
    PROJECT /
    "results/final_thesis/source_data/resistance_ecology/"
    "Table7_mphA_locus_conservation_source_FINAL.tsv"
)

TABLE_A = (
    PROJECT /
    "results/final_thesis/tables/"
    "Table7A_mphA_locus_architecture_FINAL.tsv"
)

TABLE_B = (
    PROJECT /
    "results/final_thesis/tables/"
    "Table7B_mphA_locus_conservation_FINAL.tsv"
)


COMMERCIAL = [
    "GHJTC01A",
    "GHJTC02A",
    "GHJTC03A",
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


def coord_string(row):
    return (
        f"{row['Start']}-{row['End']} "
        f"({row['Strand']})"
    )


def parse_percent(text, key):

    match = re.search(
        rf"{re.escape(key)}=([0-9.]+)%",
        text
    )

    if match:
        return float(match.group(1))

    match = re.search(
        rf"{re.escape(key)}=([0-9.]+)",
        text
    )

    if match:
        return float(match.group(1))

    return None


# ============================================================
# READ INPUTS
# ============================================================

features = read_tsv(
    FEATURE_MAP
)

status_rows = read_tsv(
    STATUS
)

conservation_rows = read_tsv(
    CONSERVATION
)


status = {
    row["Sample"]: row
    for row in status_rows
}


# ============================================================
# PARSE BLAST6
# ============================================================

blast_rows = []

with open(BLAST) as f:

    for line in f:

        if not line.strip():
            continue

        parts = line.rstrip("\n").split("\t")

        if len(parts) < 12:
            continue

        blast_rows.append({
            "qseqid": parts[0],
            "sseqid": parts[1],
            "pident": float(parts[2]),
            "length": int(parts[3]),
            "mismatch": int(parts[4]),
            "gapopen": int(parts[5]),
            "qstart": int(parts[6]),
            "qend": int(parts[7]),
            "sstart": int(parts[8]),
            "send": int(parts[9]),
            "evalue": parts[10],
            "bitscore": float(parts[11]),
        })


# ============================================================
# DETERMINE CONTIG LENGTHS FROM FULL SELF-ALIGNMENTS
# ============================================================

contig_lengths = {}

for row in blast_rows:

    if row["qseqid"] != row["sseqid"]:
        continue

    sample = row["qseqid"].split("_k119_")[0]

    current = contig_lengths.get(
        sample,
        0
    )

    if row["length"] > current:
        contig_lengths[sample] = row["length"]


# ============================================================
# GROUP FEATURES BY SAMPLE
# ============================================================

by_sample = defaultdict(list)

for row in features:
    by_sample[
        row["Sample"]
    ].append(row)


# ============================================================
# BUILD ARCHITECTURE SOURCE
# ============================================================

architecture_rows = []

for sample in COMMERCIAL:

    rows = by_sample[sample]

    contigs = sorted(
        set(
            row["Contig"]
            for row in rows
        )
    )

    if len(contigs) != 1:
        raise RuntimeError(
            f"{sample}: expected one focal contig, "
            f"found {contigs}"
        )

    contig = contigs[0]


    # --------------------------------------------------------
    # ResFinder mph(A)
    # --------------------------------------------------------

    mph_res = [
        row for row in rows
        if (
            row["Feature"] == "ARG_ResFinder"
            and row["Name"].startswith("mph(A)")
        )
    ]

    if len(mph_res) != 1:
        raise RuntimeError(
            f"{sample}: expected exactly one ResFinder mph(A)"
        )

    mph_res = mph_res[0]


    # --------------------------------------------------------
    # CARD / Prodigal mphA CDS
    # --------------------------------------------------------

    mph_cds = [
        row for row in rows
        if (
            row["Feature"] == "CDS"
            and row["Name"] == "mphA"
        )
    ]

    if len(mph_cds) != 1:
        raise RuntimeError(
            f"{sample}: expected one mphA CDS"
        )

    mph_cds = mph_cds[0]


    # --------------------------------------------------------
    # Mrx
    # --------------------------------------------------------

    mrx = [
        row for row in rows
        if (
            row["Feature"] == "CDS"
            and row["Name"] == "Mrx"
        )
    ]

    if len(mrx) != 1:
        raise RuntimeError(
            f"{sample}: expected one Mrx CDS"
        )

    mrx = mrx[0]


    # --------------------------------------------------------
    # mphR(A) candidate
    #
    # The validated candidate ORF is 585 nt = 195 aa.
    # --------------------------------------------------------

    candidate = []

    for row in rows:

        if row["Feature"] != "CDS":
            continue

        if row["Name"] in {
            "mphA",
            "Mrx"
        }:
            continue

        length_nt = (
            abs(
                int(row["End"])
                -
                int(row["Start"])
            )
            +
            1
        )

        if length_nt == 585:
            candidate.append(row)


    if len(candidate) != 1:
        raise RuntimeError(
            f"{sample}: expected one 585-nt "
            f"mphR(A) candidate ORF; "
            f"found {len(candidate)}"
        )

    mphr = candidate[0]


    # --------------------------------------------------------
    # Complete IS6
    # --------------------------------------------------------

    is6 = [
        row for row in rows
        if (
            row["Feature"]
            == "Insertion_sequence"
            and row["Name"].startswith(
                "IS6:"
            )
        )
    ]

    is6_coordinates = (
        "; ".join(
            coord_string(row)
            for row in is6
        )
        if is6
        else "None detected"
    )


    # --------------------------------------------------------
    # ResFinder evidence
    # --------------------------------------------------------

    evidence = mph_res["Evidence"]

    coverage = parse_percent(
        evidence,
        "coverage"
    )

    identity = parse_percent(
        evidence,
        "identity"
    )


    # --------------------------------------------------------
    # Integrated locus status
    # --------------------------------------------------------

    st = status[sample]

    plasmid_status = (
        "Yes"
        if int(
            st["geNomad_plasmid_contig"]
        ) == 1
        else "No"
    )


    architecture_rows.append({

        "Sample":
            sample,

        "Contig":
            contig,

        "Contig_length_bp":
            contig_lengths[sample],

        "mphA_CDS_coordinates":
            coord_string(
                mph_cds
            ),

        "mphA_ResFinder_coordinates":
            coord_string(
                mph_res
            ),

        "mphA_ResFinder_coverage_percent":
            coverage,

        "mphA_ResFinder_identity_percent":
            identity,

        "Mrx_coordinates":
            coord_string(
                mrx
            ),

        "mphR_A_candidate_ORF":
            mphr["ORF_ID"],

        "mphR_A_candidate_coordinates":
            coord_string(
                mphr
            ),

        "mphR_A_candidate_length_aa":
            195,

        "Complete_IS6_count":
            len(is6),

        "Complete_IS6_coordinates":
            is6_coordinates,

        "geNomad_plasmid_derived_contig":
            plasmid_status,

        "Focal_mphA_Mrx_plasmid_locus":
            (
                "Yes"
                if int(
                    st[
                        "Focal_mphA_Mrx_plasmid_locus"
                    ]
                ) == 1
                else "No"
            ),
    })


# ============================================================
# WRITE ARCHITECTURE SOURCE
# ============================================================

with open(
    SOURCE_ARCH,
    "w",
    newline=""
) as f:

    writer = csv.DictWriter(
        f,
        fieldnames=list(
            architecture_rows[0].keys()
        ),
        delimiter="\t"
    )

    writer.writeheader()
    writer.writerows(
        architecture_rows
    )


# ============================================================
# POLISHED TABLE 7A
# ============================================================

table_a_fields = [
    "Commercial farm",
    "Focal contig",
    "Contig length (bp)",
    "mph(A) coordinates",
    "Mrx coordinates",
    "mphR(A) candidate coordinates",
    "ResFinder mph(A) identity / coverage (%)",
    "Complete IS6 elements",
    "IS6 coordinates",
    "geNomad plasmid-derived contig",
]


with open(
    TABLE_A,
    "w",
    newline=""
) as f:

    writer = csv.DictWriter(
        f,
        fieldnames=table_a_fields,
        delimiter="\t"
    )

    writer.writeheader()

    for row in architecture_rows:

        writer.writerow({

            "Commercial farm":
                row["Sample"],

            "Focal contig":
                row["Contig"],

            "Contig length (bp)":
                f"{row['Contig_length_bp']:,}",

            "mph(A) coordinates":
                row[
                    "mphA_ResFinder_coordinates"
                ],

            "Mrx coordinates":
                row[
                    "Mrx_coordinates"
                ],

            "mphR(A) candidate coordinates":
                row[
                    "mphR_A_candidate_coordinates"
                ],

            "ResFinder mph(A) identity / coverage (%)":
                (
                    f"{row['mphA_ResFinder_identity_percent']:.2f}"
                    f" / "
                    f"{row['mphA_ResFinder_coverage_percent']:.2f}"
                ),

            "Complete IS6 elements":
                row[
                    "Complete_IS6_count"
                ],

            "IS6 coordinates":
                row[
                    "Complete_IS6_coordinates"
                ],

            "geNomad plasmid-derived contig":
                row[
                    "geNomad_plasmid_derived_contig"
                ],
        })


# ============================================================
# BUILD CONSERVATION SOURCE
# ============================================================

conservation_out = []

for row in conservation_rows:

    comparison = row[
        "Comparison"
    ]

    length = row[
        "Alignment_length"
    ]

    identity = row[
        "Nucleotide_identity_percent"
    ]

    if comparison == "mphR(A)_candidate_proteins":

        conservation_out.append({

            "Comparison":
                "mphR(A) candidate proteins across C1-C3",

            "Molecule":
                "Protein",

            "Alignment_length":
                length,

            "Identity_percent":
                identity,

            "Interpretation":
                "Candidate proteins identical across all three commercial farms",
        })

    else:

        comparison_display = (
            comparison
            .replace(
                "C1",
                "GHJTC01A"
            )
            .replace(
                "C2",
                "GHJTC02A"
            )
            .replace(
                "C3",
                "GHJTC03A"
            )
        )

        conservation_out.append({

            "Comparison":
                comparison_display,

            "Molecule":
                "Nucleotide",

            "Alignment_length":
                length,

            "Identity_percent":
                identity,

            "Interpretation":
                "Longest exact shared locus segment",
        })


# ============================================================
# WRITE CONSERVATION SOURCE
# ============================================================

with open(
    SOURCE_CONSERVATION,
    "w",
    newline=""
) as f:

    writer = csv.DictWriter(
        f,
        fieldnames=list(
            conservation_out[0].keys()
        ),
        delimiter="\t"
    )

    writer.writeheader()
    writer.writerows(
        conservation_out
    )


# ============================================================
# POLISHED TABLE 7B
# ============================================================

table_b_fields = [
    "Comparison",
    "Sequence type",
    "Aligned length",
    "Identity (%)",
    "Interpretation",
]


with open(
    TABLE_B,
    "w",
    newline=""
) as f:

    writer = csv.DictWriter(
        f,
        fieldnames=table_b_fields,
        delimiter="\t"
    )

    writer.writeheader()

    for row in conservation_out:

        writer.writerow({

            "Comparison":
                row["Comparison"],

            "Sequence type":
                row["Molecule"],

            "Aligned length":
                row["Alignment_length"],

            "Identity (%)":
                (
                    f"{float(row['Identity_percent']):.1f}"
                ),

            "Interpretation":
                row["Interpretation"],
        })


# ============================================================
# CONSOLE SUMMARY
# ============================================================

print(
    "===== TABLE 7A: LOCUS ARCHITECTURE ====="
)

print()

for row in architecture_rows:

    print(
        f"{row['Sample']}\t"
        f"{row['Contig']}\t"
        f"length={row['Contig_length_bp']} bp\t"
        f"mphA={row['mphA_ResFinder_coordinates']}\t"
        f"Mrx={row['Mrx_coordinates']}\t"
        f"mphR_candidate={row['mphR_A_candidate_coordinates']}\t"
        f"IS6={row['Complete_IS6_count']}\t"
        f"plasmid={row['geNomad_plasmid_derived_contig']}"
    )


print()
print(
    "===== TABLE 7B: LOCUS CONSERVATION ====="
)

print()

for row in conservation_out:

    print(
        f"{row['Comparison']}\t"
        f"{row['Alignment_length']}\t"
        f"{row['Identity_percent']}%"
    )


print()
print("Files:")
print(SOURCE_ARCH)
print(SOURCE_CONSERVATION)
print(TABLE_A)
print(TABLE_B)
