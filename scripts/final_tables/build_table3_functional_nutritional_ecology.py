#!/usr/bin/env python3
import os

import csv
from pathlib import Path


# ============================================================
# PATHS
# ============================================================

PROJECT = Path(os.environ.get("POULTRY_PROJECT", "/data/poultry_metagenome"))

INPUT = (
    PROJECT /
    "results/final_thesis/source_data/nutritional_ecology/"
    "nutritional_ecology_group_comparison.tsv"
)

SOURCE_OUT = (
    PROJECT /
    "results/final_thesis/source_data/nutritional_ecology/"
    "Table3_functional_nutritional_ecology_source.tsv"
)

TABLE_OUT = (
    PROJECT /
    "results/final_thesis/tables/"
    "Table3_functional_nutritional_ecology.tsv"
)


# ============================================================
# FEATURE DEFINITIONS
# ============================================================

FEATURES = {

    "Plant_HC_per1000": {
        "Section": "CAZyme substrate potential",
        "Label": "Plant-polysaccharide CAZyme potential (high-confidence)",
        "Unit": "hits per 1,000 predicted proteins",
    },

    "Plant_3tool_per1000": {
        "Section": "CAZyme substrate potential",
        "Label": "Plant-polysaccharide CAZyme potential (strict 3-tool)",
        "Unit": "hits per 1,000 predicted proteins",
    },

    "Beta_mannan_per1000": {
        "Section": "CAZyme substrate potential",
        "Label": "Beta-mannan degradation potential",
        "Unit": "hits per 1,000 predicted proteins",
    },

    "Cellulose_per1000": {
        "Section": "CAZyme substrate potential",
        "Label": "Cellulose degradation potential",
        "Unit": "hits per 1,000 predicted proteins",
    },

    "Xyloglucan_per1000": {
        "Section": "CAZyme substrate potential",
        "Label": "Xyloglucan degradation potential",
        "Unit": "hits per 1,000 predicted proteins",
    },

    "Pectin_per1000": {
        "Section": "CAZyme substrate potential",
        "Label": "Pectin degradation potential",
        "Unit": "hits per 1,000 predicted proteins",
    },

    "Xylan_per1000": {
        "Section": "CAZyme substrate potential",
        "Label": "Xylan degradation potential",
        "Unit": "hits per 1,000 predicted proteins",
    },

    "Host_glycan_per1000": {
        "Section": "CAZyme substrate potential",
        "Label": "Host-glycan degradation potential",
        "Unit": "hits per 1,000 predicted proteins",
    },

    "Alpha_glucan_per1000": {
        "Section": "CAZyme substrate potential",
        "Label": "Alpha-glucan degradation potential",
        "Unit": "hits per 1,000 predicted proteins",
    },

    "PWY5676_AcetylCoA_to_butyrate_CPM": {
        "Section": "SCFA and fermentation pathways",
        "Label": "Acetyl-CoA to butyrate (PWY-5676)",
        "Unit": "CPM",
    },

    "PWY5677_Succinate_to_butyrate_CPM": {
        "Section": "SCFA and fermentation pathways",
        "Label": "Succinate to butyrate (PWY-5677)",
        "Unit": "CPM",
    },

    "CENTFERM_Pyruvate_to_butyrate_CPM": {
        "Section": "SCFA and fermentation pathways",
        "Label": "Pyruvate to butyrate (CENTFERM-PWY)",
        "Unit": "CPM",
    },

    "GLUDEG_Glutamate_to_butyrate_CPM": {
        "Section": "SCFA and fermentation pathways",
        "Label": "Glutamate to butyrate (GLUDEG-II)",
        "Unit": "CPM",
    },

    "P163_Lysine_to_acetate_butyrate_CPM": {
        "Section": "SCFA and fermentation pathways",
        "Label": "Lysine to acetate/butyrate (P163-PWY)",
        "Unit": "CPM",
    },

    "Mixed_acid_fermentation_CPM": {
        "Section": "SCFA and fermentation pathways",
        "Label": "Mixed-acid fermentation",
        "Unit": "CPM",
    },

    "K00248_ButyrylCoA_dehydrogenase_CPM": {
        "Section": "Selected functional genes",
        "Label": "Butyryl-CoA dehydrogenase (K00248)",
        "Unit": "CPM",
    },

    "K00019_3Hydroxybutyrate_DH_CPM": {
        "Section": "Selected functional genes",
        "Label": "3-hydroxybutyrate dehydrogenase (K00019)",
        "Unit": "CPM",
    },

    "K01899_SuccinylCoA_synthetase_CPM": {
        "Section": "Selected functional genes",
        "Label": "Succinyl-CoA synthetase (K01899)",
        "Unit": "CPM",
    },

    "Comamonas_percent": {
        "Section": "Focal taxa",
        "Label": "Comamonas",
        "Unit": "relative abundance (%)",
    },

    "Escherichia_percent": {
        "Section": "Focal taxa",
        "Label": "Escherichia",
        "Unit": "relative abundance (%)",
    },
}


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


def fmt_mean(value, unit):

    x = float(value)

    if unit == "CPM":
        return f"{x:.1f}"

    if unit == "relative abundance (%)":
        return f"{x:.2f}"

    return f"{x:.3f}"


def fmt_delta(value):
    return f"{float(value):+.2f}"


def fmt_p(value):
    return f"{float(value):.2f}"


def direction_text(delta):

    d = float(delta)

    if d > 0:
        return "Commercial higher"

    if d < 0:
        return "Free-range higher"

    return "No direction"


def ordering_text(value):

    if value == "Commercial_gt_FR":
        return "Commercial > free-range"

    if value == "FR_gt_Commercial":
        return "Free-range > commercial"

    return "Overlap"


# ============================================================
# READ INPUT
# ============================================================

raw_rows = read_tsv(
    INPUT
)

lookup = {
    row["Feature"]: row
    for row in raw_rows
}


# ============================================================
# VALIDATION
# ============================================================

missing = [
    feature
    for feature in FEATURES
    if feature not in lookup
]

if missing:

    raise RuntimeError(
        "Missing expected features: "
        +
        ", ".join(missing)
    )


# ============================================================
# BUILD FULL SOURCE TABLE
# ============================================================

source_rows = []

for feature, meta in FEATURES.items():

    row = lookup[feature]

    source_rows.append({

        "Section":
            meta["Section"],

        "Feature":
            feature,

        "Display_label":
            meta["Label"],

        "Unit":
            meta["Unit"],

        "Commercial_mean":
            float(
                row["Commercial_mean"]
            ),

        "Free_range_mean":
            float(
                row["Free_range_mean"]
            ),

        "Difference_C_minus_FR":
            float(
                row["Difference_C_minus_FR"]
            ),

        "Cliffs_delta_C_vs_FR":
            float(
                row["Cliffs_delta_C_vs_FR"]
            ),

        "Exact_two_sided_P":
            float(
                row["Exact_two_sided_P"]
            ),

        "Direction":
            row["Direction"],

        "Complete_ordering":
            row["Complete_ordering"],
    })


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
    "Functional domain",
    "Indicator",
    "Unit",
    "Commercial mean",
    "Free-range mean",
    "Cliff's delta",
    "Exact P",
    "Effect direction",
    "Farm-level ordering",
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

    previous_section = None

    for row in source_rows:

        section = row["Section"]

        # Only display repeated section name on first row of block
        section_display = (
            section
            if section != previous_section
            else ""
        )

        unit = row["Unit"]

        writer.writerow({

            "Functional domain":
                section_display,

            "Indicator":
                row["Display_label"],

            "Unit":
                unit,

            "Commercial mean":
                fmt_mean(
                    row["Commercial_mean"],
                    unit
                ),

            "Free-range mean":
                fmt_mean(
                    row["Free_range_mean"],
                    unit
                ),

            "Cliff's delta":
                fmt_delta(
                    row["Cliffs_delta_C_vs_FR"]
                ),

            "Exact P":
                fmt_p(
                    row["Exact_two_sided_P"]
                ),

            "Effect direction":
                direction_text(
                    row["Cliffs_delta_C_vs_FR"]
                ),

            "Farm-level ordering":
                ordering_text(
                    row["Complete_ordering"]
                ),
        })

        previous_section = section


# ============================================================
# CONSOLE SUMMARY
# ============================================================

print(
    "===== TABLE 3 COMPLETE ====="
)

print()

print(
    "Feature\tCommercial_mean\tFree_range_mean\tDelta\tExact_P\tOrdering"
)

for row in source_rows:

    print(
        f"{row['Feature']}\t"
        f"{row['Commercial_mean']:.4f}\t"
        f"{row['Free_range_mean']:.4f}\t"
        f"{row['Cliffs_delta_C_vs_FR']:+.3f}\t"
        f"{row['Exact_two_sided_P']:.2f}\t"
        f"{row['Complete_ordering']}"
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
