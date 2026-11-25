#!/usr/bin/env python3
import os

import csv
import itertools
import statistics
from pathlib import Path


# ============================================================
# PATHS
# ============================================================

PROJECT = Path(os.environ.get("POULTRY_PROJECT", "/data/poultry_metagenome"))

ALPHA = (
    PROJECT /
    "results/taxonomy/metaphlan/diversity/"
    "alpha_diversity_species.tsv"
)

PERMANOVA = (
    PROJECT /
    "results/final_thesis/source_data/taxonomy/"
    "exact_permanova_species.tsv"
)

NUTRITION = (
    PROJECT /
    "results/final_thesis/source_data/nutritional_ecology/"
    "nutritional_ecology_group_comparison.tsv"
)

RESISTANCE = (
    PROJECT /
    "results/final_thesis/source_data/resistance_ecology/"
    "resistance_ecology_group_comparison.tsv"
)

SOURCE_OUT = (
    PROJECT /
    "results/final_thesis/source_data/integrated/"
    "Table6_integrated_production_system_comparison_source.tsv"
)

TABLE_OUT = (
    PROJECT /
    "results/final_thesis/tables/"
    "Table6_integrated_production_system_comparison.tsv"
)

FINAL_SOURCE = (
    PROJECT /
    "results/final_thesis/source_data/integrated/"
    "Table6_integrated_production_system_comparison_source_FINAL.tsv"
)

FINAL_TABLE = (
    PROJECT /
    "results/final_thesis/tables/"
    "Table6_integrated_production_system_comparison_FINAL.tsv"
)


COMMERCIAL = [
    "GHJTC01A",
    "GHJTC02A",
    "GHJTC03A",
]

FREE_RANGE = [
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


def cliffs_delta(cvals, fvals):

    greater = 0
    lower = 0

    for c in cvals:
        for f in fvals:

            if c > f:
                greater += 1

            elif c < f:
                lower += 1

    return (
        greater - lower
    ) / (
        len(cvals) * len(fvals)
    )


def exact_two_sided_p(cvals, fvals):

    all_values = (
        list(cvals)
        +
        list(fvals)
    )

    observed = abs(
        statistics.mean(cvals)
        -
        statistics.mean(fvals)
    )

    indices = range(
        len(all_values)
    )

    extreme = 0
    total = 0

    for combo in itertools.combinations(
        indices,
        len(cvals)
    ):

        group_a = set(combo)

        a = [
            all_values[i]
            for i in indices
            if i in group_a
        ]

        b = [
            all_values[i]
            for i in indices
            if i not in group_a
        ]

        difference = abs(
            statistics.mean(a)
            -
            statistics.mean(b)
        )

        if difference >= observed - 1e-12:
            extreme += 1

        total += 1

    return (
        extreme / total
    )


def format_mean(value, unit):

    if value is None:
        return "—"

    x = float(value)

    if unit == "CPM":
        return f"{x:.1f}"

    if unit in {
        "relative abundance (%)",
        "proportion"
    }:
        return f"{x:.2f}"

    if unit == "bp per Mb":
        return f"{x:.1f}"

    if unit in {
        "genes",
        "richness"
    }:
        return f"{x:.1f}"

    return f"{x:.3f}"


def effect_pattern(delta, complete_ordering=None):

    d = float(delta)

    if complete_ordering == "Commercial_gt_FR":
        return "Commercial > free-range in all farms"

    if complete_ordering == "FR_gt_Commercial":
        return "Free-range > commercial in all farms"

    if d > 0:
        return "Commercial higher; farm-level overlap"

    if d < 0:
        return "Free-range higher; farm-level overlap"

    return "No directional difference"


# ============================================================
# LOAD ALPHA DIVERSITY
# ============================================================

alpha_rows = read_tsv(
    ALPHA
)

alpha = {
    row["SampleID"]: row
    for row in alpha_rows
}

c_shannon = [
    float(
        alpha[s]["Shannon"]
    )
    for s in COMMERCIAL
]

f_shannon = [
    float(
        alpha[s]["Shannon"]
    )
    for s in FREE_RANGE
]

shannon_c_mean = statistics.mean(
    c_shannon
)

shannon_f_mean = statistics.mean(
    f_shannon
)

shannon_delta = cliffs_delta(
    c_shannon,
    f_shannon
)

shannon_p = exact_two_sided_p(
    c_shannon,
    f_shannon
)


# ============================================================
# LOAD PERMANOVA
# ============================================================

perm = read_tsv(
    PERMANOVA
)[0]

perm_f = float(
    perm["Observed_Pseudo_F"]
)

perm_r2 = float(
    perm["R2"]
)

perm_p = float(
    perm["Exact_P"]
)


# ============================================================
# LOAD GROUP COMPARISON TABLES
# ============================================================

nutrition_rows = read_tsv(
    NUTRITION
)

nutrition = {
    row["Feature"]: row
    for row in nutrition_rows
}

resistance_rows = read_tsv(
    RESISTANCE
)

resistance = {
    row["Feature"]: row
    for row in resistance_rows
}


# ============================================================
# SELECTED FEATURES
# ============================================================

selected_nutrition = [

    (
        "Taxonomic ecology",
        "Comamonas_percent",
        "Comamonas relative abundance",
        "relative abundance (%)"
    ),

    (
        "Nutritional functional potential",
        "Plant_3tool_per1000",
        "Strict plant-polysaccharide CAZyme potential",
        "hits per 1,000 predicted proteins"
    ),

    (
        "Nutritional functional potential",
        "Beta_mannan_per1000",
        "Beta-mannan degradation potential",
        "hits per 1,000 predicted proteins"
    ),

    (
        "Nutritional functional potential",
        "Mixed_acid_fermentation_CPM",
        "Mixed-acid fermentation pathway",
        "CPM"
    ),

    (
        "Nutritional functional potential",
        "K00248_ButyrylCoA_dehydrogenase_CPM",
        "Butyryl-CoA dehydrogenase (K00248)",
        "CPM"
    ),
]


selected_resistance = [

    (
        "Resistome",
        "ResFinder_ARG_richness",
        "Acquired ARG richness",
        "richness"
    ),

    (
        "Resistome",
        "KMA_ARG_burden_per_million_pairs",
        "Total acquired ARG burden",
        "normalized depth per million read pairs"
    ),

    (
        "Resistome",
        "Aminoglycoside_burden",
        "Aminoglycoside ARG burden",
        "normalized depth per million read pairs"
    ),

    (
        "Resistome",
        "Macrolide_burden",
        "Macrolide ARG burden",
        "normalized depth per million read pairs"
    ),

    (
        "Virulome",
        "VFDB_gene_richness",
        "Virulence-associated gene richness",
        "richness"
    ),

    (
        "Mobilome",
        "IS_copies_per_Mb",
        "Insertion-sequence density",
        "copies per Mb"
    ),

    (
        "Mobilome",
        "geNomad_plasmid_sequences_per_Mb",
        "Plasmid-derived sequence density",
        "sequences per Mb"
    ),

    (
        "Mobilome",
        "Provirus_bp_per_Mb",
        "Provirus sequence burden",
        "bp per Mb"
    ),

    (
        "ARG-MGE context",
        "Fraction_ARG_hits_on_plasmid_contigs",
        "ARG hits on plasmid-derived contigs",
        "proportion"
    ),

    (
        "ARG-MGE context",
        "mphA_Mrx_plasmid_locus",
        "mph(A)-mrx plasmid-associated locus prevalence",
        "proportion of farms"
    ),
]


# ============================================================
# BUILD INTEGRATED SOURCE TABLE
# ============================================================

source_rows = []


# ------------------------------------------------------------
# Shannon diversity
# ------------------------------------------------------------

source_rows.append({

    "Domain":
        "Taxonomic diversity",

    "Indicator":
        "Species-level Shannon diversity",

    "Unit":
        "Shannon index",

    "Commercial_mean":
        shannon_c_mean,

    "Free_range_mean":
        shannon_f_mean,

    "Effect_type":
        "Cliffs_delta",

    "Effect_value":
        shannon_delta,

    "Pseudo_F":
        "",

    "R2":
        "",

    "Exact_two_sided_P":
        shannon_p,

    "Complete_ordering":
        "Overlap",

    "Pattern":
        effect_pattern(
            shannon_delta,
            "Overlap"
        ),
})


# ------------------------------------------------------------
# Species composition PERMANOVA
# ------------------------------------------------------------

source_rows.append({

    "Domain":
        "Taxonomic composition",

    "Indicator":
        "Species-level Bray-Curtis composition",

    "Unit":
        "PERMANOVA",

    "Commercial_mean":
        "",

    "Free_range_mean":
        "",

    "Effect_type":
        "PERMANOVA_R2",

    "Effect_value":
        perm_r2,

    "Pseudo_F":
        perm_f,

    "R2":
        perm_r2,

    "Exact_two_sided_P":
        perm_p,

    "Complete_ordering":
        "",

    "Pattern":
        "No clear production-system separation",
})


# ------------------------------------------------------------
# Nutritional / taxonomic features
# ------------------------------------------------------------

for domain, feature, label, unit in selected_nutrition:

    r = nutrition[
        feature
    ]

    delta = float(
        r["Cliffs_delta_C_vs_FR"]
    )

    ordering = r[
        "Complete_ordering"
    ]

    source_rows.append({

        "Domain":
            domain,

        "Indicator":
            label,

        "Unit":
            unit,

        "Commercial_mean":
            float(
                r["Commercial_mean"]
            ),

        "Free_range_mean":
            float(
                r["Free_range_mean"]
            ),

        "Effect_type":
            "Cliffs_delta",

        "Effect_value":
            delta,

        "Pseudo_F":
            "",

        "R2":
            "",

        "Exact_two_sided_P":
            float(
                r["Exact_two_sided_P"]
            ),

        "Complete_ordering":
            ordering,

        "Pattern":
            effect_pattern(
                delta,
                ordering
            ),
    })


# ------------------------------------------------------------
# Resistance / virulome / mobilome
# ------------------------------------------------------------

for domain, feature, label, unit in selected_resistance:

    r = resistance[
        feature
    ]

    delta = float(
        r["Cliffs_delta_C_vs_FR"]
    )

    ordering = r[
        "Complete_ordering"
    ]

    source_rows.append({

        "Domain":
            domain,

        "Indicator":
            label,

        "Unit":
            unit,

        "Commercial_mean":
            float(
                r["Commercial_mean"]
            ),

        "Free_range_mean":
            float(
                r["Free_range_mean"]
            ),

        "Effect_type":
            "Cliffs_delta",

        "Effect_value":
            delta,

        "Pseudo_F":
            "",

        "R2":
            "",

        "Exact_two_sided_P":
            float(
                r["Exact_two_sided_P"]
            ),

        "Complete_ordering":
            ordering,

        "Pattern":
            effect_pattern(
                delta,
                ordering
            ),
    })


# ============================================================
# WRITE SOURCE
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
# POLISHED TABLE
# ============================================================

table_fields = [
    "Domain",
    "Indicator",
    "Unit",
    "Commercial mean",
    "Free-range mean",
    "Effect size",
    "Exact P",
    "Farm-level pattern",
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

    previous_domain = None

    for row in source_rows:

        domain = row["Domain"]

        display_domain = (
            domain
            if domain != previous_domain
            else ""
        )

        if (
            row["Effect_type"]
            ==
            "PERMANOVA_R2"
        ):

            effect = (
                f"R²={float(row['R2']):.3f}; "
                f"F={float(row['Pseudo_F']):.3f}"
            )

            cmean = "—"
            fmean = "—"

        else:

            effect = (
                f"δ={float(row['Effect_value']):+.2f}"
            )

            cmean = format_mean(
                row["Commercial_mean"],
                row["Unit"]
            )

            fmean = format_mean(
                row["Free_range_mean"],
                row["Unit"]
            )

        writer.writerow({

            "Domain":
                display_domain,

            "Indicator":
                row["Indicator"],

            "Unit":
                row["Unit"],

            "Commercial mean":
                cmean,

            "Free-range mean":
                fmean,

            "Effect size":
                effect,

            "Exact P":
                f"{float(row['Exact_two_sided_P']):.2f}",

            "Farm-level pattern":
                row["Pattern"],
        })

        previous_domain = domain


# ============================================================
# FREEZE
# ============================================================

FINAL_SOURCE.write_text(
    SOURCE_OUT.read_text()
)

FINAL_TABLE.write_text(
    TABLE_OUT.read_text()
)


# ============================================================
# CONSOLE SUMMARY
# ============================================================

print(
    "===== TABLE 6 COMPLETE ====="
)

print()

for row in source_rows:

    if (
        row["Effect_type"]
        ==
        "PERMANOVA_R2"
    ):

        print(
            f"{row['Domain']}: "
            f"{row['Indicator']} | "
            f"F={float(row['Pseudo_F']):.3f}, "
            f"R2={float(row['R2']):.3f}, "
            f"P={float(row['Exact_two_sided_P']):.2f}"
        )

    else:

        print(
            f"{row['Domain']}: "
            f"{row['Indicator']} | "
            f"C={float(row['Commercial_mean']):.4f}, "
            f"FR={float(row['Free_range_mean']):.4f}, "
            f"delta={float(row['Effect_value']):+.3f}, "
            f"P={float(row['Exact_two_sided_P']):.2f}"
        )


print()
print("Frozen source:")
print(FINAL_SOURCE)

print()
print("Frozen thesis table:")
print(FINAL_TABLE)
