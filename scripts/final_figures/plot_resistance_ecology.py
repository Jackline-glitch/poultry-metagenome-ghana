#!/usr/bin/env python3
import os

import csv
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.lines import Line2D


# ============================================================
# PATHS
# ============================================================

PROJECT = Path(os.environ.get("POULTRY_PROJECT", "/data/poultry_metagenome"))

MATRIX_FILE = (
    PROJECT /
    "results/final_thesis/source_data/resistance_ecology/"
    "resistance_ecology_six_farm_matrix.tsv"
)

GROUP_FILE = (
    PROJECT /
    "results/final_thesis/source_data/resistance_ecology/"
    "resistance_ecology_group_comparison.tsv"
)

MPHA_FILE = (
    PROJECT /
    "results/final_thesis/source_data/resistance_ecology/"
    "mphA_locus_integrated_status.tsv"
)

OUTDIR = (
    PROJECT /
    "results/final_thesis/figures"
)

SOURCE_DIR = (
    PROJECT /
    "results/final_thesis/source_data/resistance_ecology"
)

OUTDIR.mkdir(
    parents=True,
    exist_ok=True
)

PNG = (
    OUTDIR /
    "Figure3_integrated_resistance_ecology_v4.png"
)

PDF = (
    OUTDIR /
    "Figure3_integrated_resistance_ecology_v4.pdf"
)

SELECTED_OUT = (
    SOURCE_DIR /
    "Figure3_selected_group_comparisons_v4.tsv"
)


# ============================================================
# STUDY DESIGN
# ============================================================

samples = [
    "GHJTC01A",
    "GHJTC02A",
    "GHJTC03A",
    "GHJTF01A",
    "GHJTF02A",
    "GHJTF03A",
]

commercial = samples[:3]
free_range = samples[3:]

COMMERCIAL = "#F28E2B"
FREE_RANGE = "#2C7BB6"


# ============================================================
# STYLE
# ============================================================

mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.size": 9,
    "axes.titlesize": 11,
    "axes.labelsize": 10,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 8,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.facecolor": "white",
})


# ============================================================
# LOAD DATA
# ============================================================

matrix = {}

with open(
    MATRIX_FILE,
    newline=""
) as f:

    reader = csv.DictReader(
        f,
        delimiter="\t"
    )

    for row in reader:
        matrix[row["Sample"]] = row


group = {}

with open(
    GROUP_FILE,
    newline=""
) as f:

    reader = csv.DictReader(
        f,
        delimiter="\t"
    )

    for row in reader:
        group[row["Feature"]] = row


mpha = {}

with open(
    MPHA_FILE,
    newline=""
) as f:

    reader = csv.DictReader(
        f,
        delimiter="\t"
    )

    for row in reader:
        mpha[row["Sample"]] = row


# ============================================================
# HELPERS
# ============================================================

def fval(sample, feature):
    return float(
        matrix[sample][feature]
    )


def group_stat(feature, field):
    return float(
        group[feature][field]
    )


def effect_text(feature):

    delta = group_stat(
        feature,
        "Cliffs_delta_C_vs_FR"
    )

    p = group_stat(
        feature,
        "Exact_two_sided_P"
    )

    return (
        f"δ={delta:+.2f}\n"
        f"P={p:.2f}"
    )


# ============================================================
# VALIDATION
# ============================================================

required_features = [

    "KMA_ARG_burden_per_million_pairs",

    "Aminoglycoside_burden",
    "Macrolide_burden",
    "Tetracycline_burden",
    "Beta_lactam_burden",

    "IS_copies_per_Mb",
    "Complete_integrons_per_Mb",
    "Total_attC_per_Mb",
    "PlasmidFinder_replicon_richness",
    "geNomad_plasmid_sequences_per_Mb",
    "Fraction_ARG_hits_on_plasmid_contigs",
    "Fraction_ARG_hits_IS_linked_le10kb",
    "Fraction_ARG_hits_integron_overlap",
    "Provirus_bp_per_Mb",
    "ARG_hits_provirus_overlap",

    "mphA_Mrx_plasmid_locus",
]


for s in samples:

    if s not in matrix:
        raise RuntimeError(
            f"Missing sample in matrix: {s}"
        )

    if s not in mpha:
        raise RuntimeError(
            f"Missing sample in mphA table: {s}"
        )


for feature in required_features:

    if feature not in group:
        raise RuntimeError(
            f"Missing group feature: {feature}"
        )


# ============================================================
# SAVE FIGURE SOURCE TABLE
# ============================================================

with open(
    SELECTED_OUT,
    "w",
    newline=""
) as f:

    writer = csv.writer(
        f,
        delimiter="\t"
    )

    writer.writerow([
        "Feature",
        "Commercial_mean",
        "Free_range_mean",
        "Cliffs_delta_C_vs_FR",
        "Exact_two_sided_P",
        "Complete_ordering",
    ])

    for feature in required_features:

        r = group[feature]

        writer.writerow([
            feature,
            r["Commercial_mean"],
            r["Free_range_mean"],
            r["Cliffs_delta_C_vs_FR"],
            r["Exact_two_sided_P"],
            r["Complete_ordering"],
        ])


# ============================================================
# FIGURE
# ============================================================

fig = plt.figure(
    figsize=(17.2, 12.8)
)

gs = fig.add_gridspec(
    2,
    2,
    width_ratios=[
        0.92,
        1.18
    ],
    height_ratios=[
        0.88,
        1.12
    ],
    hspace=0.40,
    wspace=0.34
)

axA = fig.add_subplot(
    gs[0, 0]
)

axB = fig.add_subplot(
    gs[0, 1]
)

axC = fig.add_subplot(
    gs[1, 0]
)

axD = fig.add_subplot(
    gs[1, 1]
)


fig.suptitle(
    "Integrated antimicrobial resistance ecology of commercial and free-range poultry microbiomes",
    fontsize=17,
    fontweight="bold",
    y=0.974
)


# ============================================================
# PANEL A
# TOTAL ARG BURDEN
# ============================================================

feature = (
    "KMA_ARG_burden_per_million_pairs"
)

cvals = [
    fval(s, feature)
    for s in commercial
]

fvals = [
    fval(s, feature)
    for s in free_range
]


bp = axA.boxplot(
    [
        cvals,
        fvals
    ],
    positions=[
        1,
        2
    ],
    widths=0.48,
    patch_artist=True,
    showfliers=False,

    medianprops={
        "color": "black",
        "linewidth": 1.3
    },

    whiskerprops={
        "color": "#555555",
        "linewidth": 0.9
    },

    capprops={
        "color": "#555555",
        "linewidth": 0.9
    }
)


for box, colour in zip(
    bp["boxes"],
    [
        COMMERCIAL,
        FREE_RANGE
    ]
):

    box.set_facecolor(
        colour
    )

    box.set_alpha(
        0.28
    )

    box.set_edgecolor(
        colour
    )

    box.set_linewidth(
        1.2
    )


offsets = [
    -0.08,
    0,
    0.08
]


for offset, s in zip(
    offsets,
    commercial
):

    axA.scatter(
        1 + offset,
        fval(
            s,
            feature
        ),
        marker="s",
        s=58,
        color=COMMERCIAL,
        edgecolor="black",
        linewidth=0.45,
        zorder=5
    )


for offset, s in zip(
    offsets,
    free_range
):

    axA.scatter(
        2 + offset,
        fval(
            s,
            feature
        ),
        marker="o",
        s=58,
        color=FREE_RANGE,
        edgecolor="black",
        linewidth=0.45,
        zorder=5
    )


axA.set_xticks([
    1,
    2
])

axA.set_xticklabels([
    "Commercial",
    "Free-range"
])

axA.set_ylabel(
    "Acquired ARG burden\n"
    "(normalized KMA depth per million read pairs)"
)

axA.set_title(
    "A   Total acquired antimicrobial-resistance burden",
    loc="left",
    fontweight="bold",
    pad=9
)


axA.set_ylim(
    0,
    max(
        cvals + fvals
    ) * 1.23
)


axA.text(
    0.97,
    0.95,
    (
        f"Cliff's δ = "
        f"{group_stat(feature, 'Cliffs_delta_C_vs_FR'):+.2f}\n"
        f"Exact P = "
        f"{group_stat(feature, 'Exact_two_sided_P'):.2f}"
    ),
    transform=axA.transAxes,
    ha="right",
    va="top",
    fontsize=9,
    bbox=dict(
        boxstyle="round,pad=0.35",
        facecolor="white",
        edgecolor="#BDBDBD",
        linewidth=0.7
    )
)


axA.spines["top"].set_visible(False)
axA.spines["right"].set_visible(False)


# ============================================================
# PANEL B
# MAJOR RESISTANCE CLASSES
# ============================================================

class_features = [

    "Aminoglycoside_burden",

    "Macrolide_burden",

    "Tetracycline_burden",

    "Beta_lactam_burden",
]


class_labels = [

    "Aminoglycoside",

    "Macrolide",

    "Tetracycline",

    "β-lactam",
]


width = 0.28

all_values = []


for i, feature in enumerate(
    class_features
):

    c = [
        fval(
            s,
            feature
        )
        for s in commercial
    ]

    fr = [
        fval(
            s,
            feature
        )
        for s in free_range
    ]

    all_values.extend(
        c + fr
    )


    bp_c = axB.boxplot(
        [c],
        positions=[
            i - width / 2
        ],
        widths=0.22,
        patch_artist=True,
        showfliers=False,

        medianprops={
            "color": "black",
            "linewidth": 1.0
        },

        whiskerprops={
            "color": "#555555",
            "linewidth": 0.7
        },

        capprops={
            "color": "#555555",
            "linewidth": 0.7
        }
    )


    bp_c[
        "boxes"
    ][0].set_facecolor(
        COMMERCIAL
    )

    bp_c[
        "boxes"
    ][0].set_alpha(
        0.28
    )

    bp_c[
        "boxes"
    ][0].set_edgecolor(
        COMMERCIAL
    )


    bp_f = axB.boxplot(
        [fr],
        positions=[
            i + width / 2
        ],
        widths=0.22,
        patch_artist=True,
        showfliers=False,

        medianprops={
            "color": "black",
            "linewidth": 1.0
        },

        whiskerprops={
            "color": "#555555",
            "linewidth": 0.7
        },

        capprops={
            "color": "#555555",
            "linewidth": 0.7
        }
    )


    bp_f[
        "boxes"
    ][0].set_facecolor(
        FREE_RANGE
    )

    bp_f[
        "boxes"
    ][0].set_alpha(
        0.28
    )

    bp_f[
        "boxes"
    ][0].set_edgecolor(
        FREE_RANGE
    )


    jitter = [
        -0.045,
        0,
        0.045
    ]


    for j, s in enumerate(
        commercial
    ):

        axB.scatter(
            i - width / 2 + jitter[j],
            fval(
                s,
                feature
            ),
            marker="s",
            s=30,
            color=COMMERCIAL,
            edgecolor="black",
            linewidth=0.35,
            zorder=5
        )


    for j, s in enumerate(
        free_range
    ):

        axB.scatter(
            i + width / 2 + jitter[j],
            fval(
                s,
                feature
            ),
            marker="o",
            s=30,
            color=FREE_RANGE,
            edgecolor="black",
            linewidth=0.35,
            zorder=5
        )


    local_max = max(
        c + fr
    )


    axB.text(
        i,
        local_max * 1.18,
        effect_text(
            feature
        ),
        ha="center",
        va="bottom",
        fontsize=7.7
    )


axB.set_yscale(
    "log"
)

axB.set_ylim(
    min(all_values) * 0.65,
    max(all_values) * 2.05
)

axB.set_xticks(
    range(
        len(
            class_features
        )
    )
)

axB.set_xticklabels(
    class_labels
)

axB.set_ylabel(
    "Normalized resistance-gene burden\n"
    "(KMA depth per million read pairs; log scale)"
)

axB.set_title(
    "B   Major antimicrobial-resistance classes",
    loc="left",
    fontweight="bold",
    pad=9
)


legend_handles = [

    Line2D(
        [0],
        [0],
        marker="s",
        linestyle="None",
        markerfacecolor=COMMERCIAL,
        markeredgecolor="black",
        markersize=7,
        label="Commercial"
    ),

    Line2D(
        [0],
        [0],
        marker="o",
        linestyle="None",
        markerfacecolor=FREE_RANGE,
        markeredgecolor="black",
        markersize=7,
        label="Free-range"
    ),
]


axB.legend(
    handles=legend_handles,
    frameon=False,
    loc="upper right"
)


axB.spines["top"].set_visible(False)
axB.spines["right"].set_visible(False)


# ============================================================
# PANEL C
# MOBILOME AND ARG CONTEXT
# ============================================================

mobilome_features = [

    (
        "IS_copies_per_Mb",
        "Insertion-sequence density"
    ),

    (
        "Complete_integrons_per_Mb",
        "Complete integrons / Mb"
    ),

    (
        "Total_attC_per_Mb",
        "attC sites / Mb"
    ),

    (
        "PlasmidFinder_replicon_richness",
        "Plasmid replicon richness"
    ),

    (
        "geNomad_plasmid_sequences_per_Mb",
        "geNomad plasmid sequences / Mb"
    ),

    (
        "Fraction_ARG_hits_on_plasmid_contigs",
        "ARG fraction on plasmid contigs"
    ),

    (
        "Fraction_ARG_hits_IS_linked_le10kb",
        "ARG fraction IS-linked ≤10 kb"
    ),

    (
        "Fraction_ARG_hits_integron_overlap",
        "ARG fraction overlapping integrons"
    ),

    (
        "Provirus_bp_per_Mb",
        "Provirus sequence bp / Mb"
    ),

    (
        "ARG_hits_provirus_overlap",
        "ARG–provirus overlap"
    ),
]


plot_features = list(
    reversed(
        mobilome_features
    )
)


axC.axvline(
    0,
    color="black",
    linewidth=0.9
)


for y, (
    feature,
    label
) in enumerate(
    plot_features
):

    delta = group_stat(
        feature,
        "Cliffs_delta_C_vs_FR"
    )

    p = group_stat(
        feature,
        "Exact_two_sided_P"
    )

    ordering = (
        group[
            feature
        ][
            "Complete_ordering"
        ]
    )


    if ordering in [
        "Commercial_gt_FR",
        "FR_gt_Commercial"
    ]:

        marker = "D"
        size = 58

    else:

        marker = "o"
        size = 46


    if delta > 0:

        colour = COMMERCIAL

    elif delta < 0:

        colour = FREE_RANGE

    else:

        colour = "#777777"


    axC.scatter(
        delta,
        y,
        marker=marker,
        s=size,
        color=colour,
        edgecolor="black",
        linewidth=0.45,
        zorder=5
    )


    axC.text(
        1.20,
        y,
        f"{p:.2f}",
        ha="center",
        va="center",
        fontsize=7.8
    )


axC.set_yticks(
    range(
        len(
            plot_features
        )
    )
)

axC.set_yticklabels([
    label
    for feature, label
    in plot_features
])

axC.set_xlim(
    -1.12,
    1.34
)

axC.set_xticks([
    -1,
    -0.5,
    0,
    0.5,
    1
])

axC.set_xlabel(
    "Cliff's δ\n"
    "← Free-range higher              Commercial higher →",
    labelpad=9
)

axC.set_title(
    "C   Mobile-genetic-element and ARG-context effects",
    loc="left",
    fontweight="bold",
    pad=9
)


axC.axvline(
    1.10,
    color="#BDBDBD",
    linestyle=":",
    linewidth=0.8
)


axC.text(
    1.20,
    len(plot_features) - 0.02,
    "Exact P",
    ha="center",
    va="bottom",
    fontweight="bold",
    fontsize=8
)


marker_legend = [

    Line2D(
        [0],
        [0],
        marker="D",
        linestyle="None",
        markerfacecolor="white",
        markeredgecolor="black",
        markersize=6,
        label="Complete 3-vs-3 ordering"
    ),

    Line2D(
        [0],
        [0],
        marker="o",
        linestyle="None",
        markerfacecolor="white",
        markeredgecolor="black",
        markersize=6,
        label="Groups overlap"
    ),
]


axC.legend(
    handles=marker_legend,
    frameon=False,
    loc="lower left",
    fontsize=7.4
)


axC.spines["top"].set_visible(False)
axC.spines["right"].set_visible(False)


# ============================================================
# PANEL D
# FARM PREVALENCE OF FOCAL mph(A)-mrx LOCUS FEATURES
# ============================================================

mpha_features = [

    (
        "mphA_present",
        "mph(A) detected"
    ),

    (
        "Mrx_same_contig",
        "mrx on same contig"
    ),

    (
        "Complete_IS6_same_contig",
        "Complete IS6 on same contig"
    ),

    (
        "geNomad_plasmid_contig",
        "Plasmid-derived contig"
    ),

    (
        "Focal_mphA_Mrx_plasmid_locus",
        "Focal mph(A)-mrx locus"
    ),
]


prevalence = []


for feature, label in mpha_features:

    commercial_count = sum(
        int(
            mpha[s][feature]
        )
        for s in commercial
    )

    free_count = sum(
        int(
            mpha[s][feature]
        )
        for s in free_range
    )


    prevalence.append({

        "feature":
            feature,

        "label":
            label,

        "commercial":
            commercial_count,

        "free_range":
            free_count,
    })


# Reverse so first biological feature is displayed at top
plot_prev = list(
    reversed(
        prevalence
    )
)


for y, row in enumerate(
    plot_prev
):

    c_count = row[
        "commercial"
    ]

    fr_count = row[
        "free_range"
    ]


    # horizontal connector
    axD.plot(
        [
            fr_count,
            c_count
        ],
        [
            y,
            y
        ],
        color="#B5B5B5",
        linewidth=1.5,
        zorder=1
    )


    # free-range marker
    axD.scatter(
        fr_count,
        y,
        marker="o",
        s=72,
        color=FREE_RANGE,
        edgecolor="black",
        linewidth=0.45,
        zorder=4
    )


    # commercial marker
    axD.scatter(
        c_count,
        y,
        marker="s",
        s=72,
        color=COMMERCIAL,
        edgecolor="black",
        linewidth=0.45,
        zorder=4
    )


    # Free-range count label:
    # place below/right of blue point
    axD.text(
        fr_count + 0.08,
        y - 0.18,
        f"{fr_count}/3",
        color=FREE_RANGE,
        ha="left",
        va="center",
        fontsize=8.3,
        fontweight="bold"
    )


    # Commercial count label:
    # place to the RIGHT of the point, with extra plot space
    axD.text(
        c_count + 0.14,
        y + 0.15,
        f"{c_count}/3",
        color=COMMERCIAL,
        ha="left",
        va="center",
        fontsize=8.3,
        fontweight="bold"
    )


    # Explicit C1/C3 note for complete IS6
    if (
        row["feature"]
        ==
        "Complete_IS6_same_contig"
    ):

        axD.text(
            c_count + 0.42,
            y,
            "C1, C3",
            color="#333333",
            ha="left",
            va="center",
            fontsize=8.2,
            fontstyle="italic"
        )


# ------------------------------------------------------------
# PANEL D AXES
# ------------------------------------------------------------

axD.set_yticks(
    range(
        len(
            plot_prev
        )
    )
)

axD.set_yticklabels([
    row[
        "label"
    ]
    for row in plot_prev
])


# Critical: extra right-hand room for 3/3 labels
axD.set_xlim(
    -0.28,
    3.70
)

axD.set_xticks([
    0,
    1,
    2,
    3
])

axD.set_xlabel(
    "Number of farms positive (out of 3)",
    labelpad=8
)


axD.grid(
    axis="x",
    linestyle=":",
    linewidth=0.7,
    alpha=0.50
)

axD.set_axisbelow(
    True
)


axD.set_title(
    "D   Farm prevalence of the focal mph(A)-mrx locus and genomic context",
    loc="left",
    fontweight="bold",
    pad=31
)


# ------------------------------------------------------------
# PANEL D SUBTITLE
# ------------------------------------------------------------

delta_mpha = group_stat(
    "mphA_Mrx_plasmid_locus",
    "Cliffs_delta_C_vs_FR"
)

p_mpha = group_stat(
    "mphA_Mrx_plasmid_locus",
    "Exact_two_sided_P"
)


axD.text(
    0.5,
    1.035,
    (
        "Focal locus: 3/3 commercial vs 0/3 free-range "
        f"(δ={delta_mpha:+.2f}; exact P={p_mpha:.2f})"
    ),
    transform=axD.transAxes,
    ha="center",
    va="bottom",
    fontsize=8.5
)


# ------------------------------------------------------------
# PANEL D LEGEND
# ------------------------------------------------------------

prevalence_legend = [

    Line2D(
        [0],
        [0],
        marker="s",
        linestyle="None",
        markerfacecolor=COMMERCIAL,
        markeredgecolor="black",
        markersize=7,
        label="Commercial"
    ),

    Line2D(
        [0],
        [0],
        marker="o",
        linestyle="None",
        markerfacecolor=FREE_RANGE,
        markeredgecolor="black",
        markersize=7,
        label="Free-range"
    ),
]


# Put legend below plot and away from data
axD.legend(
    handles=prevalence_legend,
    frameon=False,
    loc="upper center",
    bbox_to_anchor=(
        0.50,
        -0.20
    ),
    ncol=2,
    title="Production system",
    title_fontsize=8.5,
    columnspacing=1.8,
    handletextpad=0.5
)


axD.spines["top"].set_visible(False)
axD.spines["right"].set_visible(False)


# ============================================================
# FOOTER
# ============================================================

fig.text(
    0.5,
    0.016,
    (
        "Each point represents one independent farm-level composite metagenome "
        "(n=3 per production system). KMA burdens are normalized read-level "
        "resistance signals; mobilome and genomic-context metrics derive from "
        "assemblies. Diamonds indicate complete 3-vs-3 ordering. With three "
        "farms per group, the minimum possible two-sided exact P value is 0.10."
    ),
    ha="center",
    va="bottom",
    fontsize=8.8
)


# ============================================================
# LAYOUT
# ============================================================

fig.subplots_adjust(
    left=0.115,
    right=0.965,
    top=0.925,
    bottom=0.165
)


# ============================================================
# SAVE
# ============================================================

fig.savefig(
    PNG,
    dpi=600,
    bbox_inches="tight"
)

fig.savefig(
    PDF,
    bbox_inches="tight"
)

plt.close(
    fig
)


# ============================================================
# CONSOLE SUMMARY
# ============================================================

print(
    "===== FIGURE 3 V4 COMPLETE ====="
)

print()

print(
    "Total acquired ARG burden:"
)

print(
    f"  Commercial mean = "
    f"{group_stat('KMA_ARG_burden_per_million_pairs', 'Commercial_mean'):.2f}"
)

print(
    f"  Free-range mean = "
    f"{group_stat('KMA_ARG_burden_per_million_pairs', 'Free_range_mean'):.2f}"
)

print(
    f"  Cliff's delta = "
    f"{group_stat('KMA_ARG_burden_per_million_pairs', 'Cliffs_delta_C_vs_FR'):+.3f}"
)

print(
    f"  Exact P = "
    f"{group_stat('KMA_ARG_burden_per_million_pairs', 'Exact_two_sided_P'):.3f}"
)

print()

print(
    "Panel D:"
)

for row in prevalence:

    print(
        f"  {row['label']}: "
        f"Commercial={row['commercial']}/3, "
        f"Free-range={row['free_range']}/3"
    )

print()

print(
    "Files:"
)

print(PNG)
print(PDF)
print(SELECTED_OUT)
