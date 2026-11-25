#!/usr/bin/env python3

import csv
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle, Patch


# ============================================================
# PATHS
# ============================================================

PROJECT = Path("/data/poultry_metagenome")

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
    "Figure3_integrated_resistance_ecology_v2.png"
)

PDF = (
    OUTDIR /
    "Figure3_integrated_resistance_ecology_v2.pdf"
)

SELECTED_OUT = (
    SOURCE_DIR /
    "Figure3_selected_group_comparisons_v2.tsv"
)


# ============================================================
# SAMPLE DESIGN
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

short = {
    "GHJTC01A": "C1",
    "GHJTC02A": "C2",
    "GHJTC03A": "C3",
    "GHJTF01A": "F1",
    "GHJTF02A": "F2",
    "GHJTF03A": "F3",
}

COMMERCIAL = "#F28E2B"
FREE_RANGE = "#2C7BB6"

PRESENT = "#4D4D4D"
ABSENT = "#FFFFFF"
GRID = "#BDBDBD"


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

        matrix[
            row["Sample"]
        ] = row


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

        group[
            row["Feature"]
        ] = row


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

        mpha[
            row["Sample"]
        ] = row


# ============================================================
# HELPERS
# ============================================================

def fval(sample, feature):

    return float(
        matrix[
            sample
        ][feature]
    )


def group_stat(feature, field):

    return float(
        group[
            feature
        ][field]
    )


def group_text(feature):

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

required_group_features = [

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
            f"Missing sample in resistance matrix: {s}"
        )

    if s not in mpha:

        raise RuntimeError(
            f"Missing sample in mphA table: {s}"
        )


for feature in required_group_features:

    if feature not in group:

        raise RuntimeError(
            f"Missing feature in group table: {feature}"
        )


# ============================================================
# SAVE FIGURE SOURCE DATA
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

    for feature in required_group_features:

        r = group[
            feature
        ]

        writer.writerow([
            feature,
            r["Commercial_mean"],
            r["Free_range_mean"],
            r["Cliffs_delta_C_vs_FR"],
            r["Exact_two_sided_P"],
            r["Complete_ordering"],
        ])


# ============================================================
# FIGURE CANVAS
# ============================================================

fig = plt.figure(
    figsize=(16.5, 12.8)
)

gs = fig.add_gridspec(
    2,
    2,
    width_ratios=[
        0.95,
        1.15
    ],
    height_ratios=[
        0.90,
        1.15
    ],
    hspace=0.38,
    wspace=0.32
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
    y=0.973
)


# ============================================================
# PANEL A
# TOTAL ARG BURDEN
# ============================================================

feature = (
    "KMA_ARG_burden_per_million_pairs"
)

cvals = [
    fval(
        s,
        feature
    )
    for s in commercial
]

fvals = [
    fval(
        s,
        feature
    )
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
        "linewidth": 1.4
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
        1.3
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
    pad=8
)


ymaxA = max(
    cvals + fvals
)

axA.set_ylim(
    0,
    ymaxA * 1.24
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


axA.spines[
    "top"
].set_visible(
    False
)

axA.spines[
    "right"
].set_visible(
    False
)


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

all_class_values = []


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

    all_class_values.extend(
        c + fr
    )


    # Commercial box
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


    # Free-range box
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


    # Place annotation above the highest observation,
    # but well below the figure title.
    local_max = max(
        c + fr
    )

    axB.text(
        i,
        local_max * 1.18,
        group_text(
            feature
        ),
        ha="center",
        va="bottom",
        fontsize=7.8
    )


axB.set_yscale(
    "log"
)


axB.set_ylim(
    min(all_class_values) * 0.65,
    max(all_class_values) * 2.05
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
    pad=8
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


axB.spines[
    "top"
].set_visible(
    False
)

axB.spines[
    "right"
].set_visible(
    False
)


# ============================================================
# PANEL C
# MOBILOME / ARG-CONTEXT EFFECT SIZES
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
    "← Free-range higher            Commercial higher →",
    labelpad=9
)

axC.set_title(
    "C   Mobile-genetic-element and ARG-context effects",
    loc="left",
    fontweight="bold",
    pad=8
)


# Separate exact-P region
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


axC.spines[
    "top"
].set_visible(
    False
)

axC.spines[
    "right"
].set_visible(
    False
)


# ============================================================
# PANEL D
# FOCAL mphA LOCUS — TRUE BINARY TILE MATRIX
# ============================================================

mpha_features = [

    (
        "mphA_present",
        "mph(A)\ndetected"
    ),

    (
        "Mrx_same_contig",
        "mrx on\nsame contig"
    ),

    (
        "Complete_IS6_same_contig",
        "Complete IS6\non same contig"
    ),

    (
        "geNomad_plasmid_contig",
        "Plasmid-derived\ncontig"
    ),

    (
        "Focal_mphA_Mrx_plasmid_locus",
        "Focal mph(A)-mrx\nlocus"
    ),
]


n_rows = len(
    samples
)

n_cols = len(
    mpha_features
)


# Set clean matrix coordinate system
axD.set_xlim(
    -0.5,
    n_cols - 0.5
)

axD.set_ylim(
    n_rows - 0.5,
    -0.5
)


# Draw individual tiles
for i, s in enumerate(
    samples
):

    for j, (
        feature,
        label
    ) in enumerate(
        mpha_features
    ):

        value = int(
            mpha[
                s
            ][feature]
        )


        rect = Rectangle(
            (
                j - 0.43,
                i - 0.43
            ),
            0.86,
            0.86,
            facecolor=(
                PRESENT
                if value == 1
                else
                ABSENT
            ),
            edgecolor=GRID,
            linewidth=0.85
        )

        axD.add_patch(
            rect
        )


        axD.text(
            j,
            i,
            (
                "●"
                if value == 1
                else "–"
            ),
            ha="center",
            va="center",
            fontsize=10.5,
            fontweight="bold",
            color=(
                "white"
                if value == 1
                else "#777777"
            )
        )


# Separate commercial and free-range rows
axD.axhline(
    2.5,
    color="black",
    linewidth=1.1
)


# Sample labels
axD.set_yticks(
    range(
        n_rows
    )
)

axD.set_yticklabels([
    short[
        s
    ]
    for s in samples
])


# Feature labels
axD.set_xticks(
    range(
        n_cols
    )
)

axD.set_xticklabels(
    [
        label
        for feature, label
        in mpha_features
    ],
    rotation=30,
    ha="right",
    rotation_mode="anchor"
)


# Group symbols beside rows
for i, s in enumerate(
    samples
):

    if s in commercial:

        marker = "s"
        colour = COMMERCIAL

    else:

        marker = "o"
        colour = FREE_RANGE


    axD.scatter(
        -0.68,
        i,
        marker=marker,
        s=42,
        color=colour,
        edgecolor="black",
        linewidth=0.4,
        clip_on=False
    )


axD.set_title(
    "D   Focal mph(A)-mrx locus and genomic context",
    loc="left",
    fontweight="bold",
    pad=29
)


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
    1.025,
    (
        "Focal locus: 3/3 commercial vs 0/3 free-range "
        f"(δ={delta_mpha:+.2f}; exact P={p_mpha:.2f})"
    ),
    transform=axD.transAxes,
    ha="center",
    va="bottom",
    fontsize=8.6
)


# Presence / absence legend
tile_legend = [

    Patch(
        facecolor=PRESENT,
        edgecolor=GRID,
        label="Present"
    ),

    Patch(
        facecolor=ABSENT,
        edgecolor=GRID,
        label="Absent"
    ),
]


group_legend = [

    Line2D(
        [0],
        [0],
        marker="s",
        linestyle="None",
        markerfacecolor=COMMERCIAL,
        markeredgecolor="black",
        markersize=6,
        label="Commercial"
    ),

    Line2D(
        [0],
        [0],
        marker="o",
        linestyle="None",
        markerfacecolor=FREE_RANGE,
        markeredgecolor="black",
        markersize=6,
        label="Free-range"
    ),
]


legend1 = axD.legend(
    handles=tile_legend,
    frameon=False,
    loc="upper right",
    bbox_to_anchor=(
        1.0,
        -0.18
    ),
    ncol=2,
    title="Feature status",
    title_fontsize=8
)

axD.add_artist(
    legend1
)


axD.legend(
    handles=group_legend,
    frameon=False,
    loc="upper left",
    bbox_to_anchor=(
        0.0,
        -0.18
    ),
    ncol=2,
    title="Production system",
    title_fontsize=8
)


# Simplify panel frame
for spine in axD.spines.values():

    spine.set_visible(
        False
    )


# ============================================================
# FOOTER
# ============================================================

fig.text(
    0.5,
    0.018,
    (
        "Each point represents one independent farm-level composite metagenome "
        "(n=3 per production system). KMA burdens are normalized read-level "
        "resistance signals; mobilome and genomic-context metrics derive from "
        "assemblies. Diamonds indicate complete 3-vs-3 ordering. With three "
        "farms per group, the minimum possible two-sided exact P value is 0.10."
    ),
    ha="center",
    va="bottom",
    fontsize=9.0
)


# ============================================================
# LAYOUT
# ============================================================

fig.subplots_adjust(
    left=0.12,
    right=0.97,
    top=0.925,
    bottom=0.145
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
    "===== FIGURE 3 V2 COMPLETE ====="
)

print()

print(
    "Total ARG burden:"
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
    "Resistance classes:"
)

for feature, label in zip(
    class_features,
    class_labels
):

    print(
        f"  {label}: "
        f"C={group_stat(feature, 'Commercial_mean'):.2f}, "
        f"FR={group_stat(feature, 'Free_range_mean'):.2f}, "
        f"delta={group_stat(feature, 'Cliffs_delta_C_vs_FR'):+.3f}, "
        f"P={group_stat(feature, 'Exact_two_sided_P'):.3f}"
    )


print()

print(
    "Focal mph(A)-mrx locus:"
)

print(
    "  Commercial = "
    f"{sum(int(mpha[s]['Focal_mphA_Mrx_plasmid_locus']) for s in commercial)}/3"
)

print(
    "  Free-range = "
    f"{sum(int(mpha[s]['Focal_mphA_Mrx_plasmid_locus']) for s in free_range)}/3"
)

print()

print(
    "Files:"
)

print(
    PNG
)

print(
    PDF
)

print(
    SELECTED_OUT
)
