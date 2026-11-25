#!/usr/bin/env python3

import csv
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.lines import Line2D
from matplotlib.colors import ListedColormap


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

OUTDIR.mkdir(parents=True, exist_ok=True)

PNG = (
    OUTDIR /
    "Figure3_integrated_resistance_ecology_FINAL.png"
)

PDF = (
    OUTDIR /
    "Figure3_integrated_resistance_ecology_FINAL.pdf"
)

SELECTED_OUT = (
    SOURCE_DIR /
    "Figure3_selected_group_comparisons.tsv"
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
# LOAD SIX-FARM MATRIX
# ============================================================

matrix = {}

with open(MATRIX_FILE, newline="") as f:

    reader = csv.DictReader(
        f,
        delimiter="\t"
    )

    for row in reader:

        matrix[row["Sample"]] = row


# ============================================================
# LOAD GROUP COMPARISON
# ============================================================

group = {}

with open(GROUP_FILE, newline="") as f:

    reader = csv.DictReader(
        f,
        delimiter="\t"
    )

    for row in reader:

        group[row["Feature"]] = row


# ============================================================
# LOAD mphA STATUS
# ============================================================

mpha = {}

with open(MPHA_FILE, newline="") as f:

    reader = csv.DictReader(
        f,
        delimiter="\t"
    )

    for row in reader:

        mpha[row["Sample"]] = row


# ============================================================
# VALIDATION
# ============================================================

for s in samples:

    if s not in matrix:
        raise RuntimeError(
            f"Missing sample in matrix: {s}"
        )

    if s not in mpha:
        raise RuntimeError(
            f"Missing sample in mphA table: {s}"
        )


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


for feature in required_group_features:

    if feature not in group:
        raise RuntimeError(
            f"Missing group feature: {feature}"
        )


# ============================================================
# HELPER
# ============================================================

def fval(sample, feature):

    return float(
        matrix[sample][feature]
    )


def group_stat(feature, field):

    return float(
        group[feature][field]
    )


# ============================================================
# SAVE SELECTED FIGURE DATA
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
    figsize=(16.5, 12.5)
)

gs = fig.add_gridspec(
    2,
    2,
    width_ratios=[0.92, 1.18],
    height_ratios=[0.90, 1.20],
    hspace=0.34,
    wspace=0.34
)

axA = fig.add_subplot(gs[0, 0])
axB = fig.add_subplot(gs[0, 1])
axC = fig.add_subplot(gs[1, 0])
axD = fig.add_subplot(gs[1, 1])


fig.suptitle(
    "Integrated antimicrobial resistance ecology across poultry production systems",
    fontsize=17,
    fontweight="bold",
    y=0.975
)


# ============================================================
# PANEL A
# TOTAL ARG BURDEN
# ============================================================

feature = "KMA_ARG_burden_per_million_pairs"

cvals = [
    fval(s, feature)
    for s in commercial
]

fvals = [
    fval(s, feature)
    for s in free_range
]


bp = axA.boxplot(
    [cvals, fvals],
    positions=[1, 2],
    widths=0.48,
    patch_artist=True,
    showfliers=False,

    medianprops={
        "color": "black",
        "linewidth": 1.3
    },

    whiskerprops={
        "color": "black",
        "linewidth": 0.8
    },

    capprops={
        "color": "black",
        "linewidth": 0.8
    }
)


for box, colour in zip(
    bp["boxes"],
    [COMMERCIAL, FREE_RANGE]
):

    box.set_facecolor(colour)
    box.set_alpha(0.28)
    box.set_edgecolor(colour)
    box.set_linewidth(1.3)


offsets = [-0.08, 0, 0.08]

for xoff, s in zip(
    offsets,
    commercial
):

    axA.scatter(
        1 + xoff,
        fval(s, feature),
        marker="s",
        s=55,
        color=COMMERCIAL,
        edgecolor="black",
        linewidth=0.5,
        zorder=5
    )


for xoff, s in zip(
    offsets,
    free_range
):

    axA.scatter(
        2 + xoff,
        fval(s, feature),
        marker="o",
        s=55,
        color=FREE_RANGE,
        edgecolor="black",
        linewidth=0.5,
        zorder=5
    )


axA.set_xticks([1, 2])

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
    fontweight="bold"
)


delta = group_stat(
    feature,
    "Cliffs_delta_C_vs_FR"
)

p = group_stat(
    feature,
    "Exact_two_sided_P"
)


axA.text(
    0.98,
    0.96,
    f"Cliff's δ = {delta:+.2f}\nExact P = {p:.2f}",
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


x = np.arange(
    len(class_features)
)

width = 0.28


for i, feature in enumerate(
    class_features
):

    c = [
        fval(s, feature)
        for s in commercial
    ]

    fr = [
        fval(s, feature)
        for s in free_range
    ]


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
            "color": "black",
            "linewidth": 0.7
        },

        capprops={
            "color": "black",
            "linewidth": 0.7
        }
    )

    bp_c["boxes"][0].set_facecolor(
        COMMERCIAL
    )

    bp_c["boxes"][0].set_alpha(
        0.28
    )

    bp_c["boxes"][0].set_edgecolor(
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
            "color": "black",
            "linewidth": 0.7
        },

        capprops={
            "color": "black",
            "linewidth": 0.7
        }
    )

    bp_f["boxes"][0].set_facecolor(
        FREE_RANGE
    )

    bp_f["boxes"][0].set_alpha(
        0.28
    )

    bp_f["boxes"][0].set_edgecolor(
        FREE_RANGE
    )


    jitter = [-0.045, 0, 0.045]

    for j, s in enumerate(
        commercial
    ):

        axB.scatter(
            i - width / 2 + jitter[j],
            fval(s, feature),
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
            fval(s, feature),
            marker="o",
            s=30,
            color=FREE_RANGE,
            edgecolor="black",
            linewidth=0.35,
            zorder=5
        )


    delta = group_stat(
        feature,
        "Cliffs_delta_C_vs_FR"
    )

    p = group_stat(
        feature,
        "Exact_two_sided_P"
    )


    ymax = max(
        c + fr
    )

    axB.text(
        i,
        ymax * 1.35,
        f"δ={delta:+.2f}\nP={p:.2f}",
        ha="center",
        va="bottom",
        fontsize=7.8
    )


axB.set_yscale(
    "log"
)

axB.set_xticks(
    x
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
    fontweight="bold"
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
        group[feature][
            "Complete_ordering"
        ]
    )


    if ordering in [
        "Commercial_gt_FR",
        "FR_gt_Commercial"
    ]:

        marker = "D"
        size = 55

    else:

        marker = "o"
        size = 45


    colour = (
        COMMERCIAL
        if delta > 0
        else
        FREE_RANGE
        if delta < 0
        else
        "#777777"
    )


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
        1.07,
        y,
        f"{p:.2f}",
        ha="center",
        va="center",
        fontsize=7.8
    )


axC.set_yticks(
    range(
        len(plot_features)
    )
)

axC.set_yticklabels([
    label
    for feature, label
    in plot_features
])

axC.set_xlim(
    -1.12,
    1.22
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
    "← Free-range higher        Commercial higher →"
)

axC.set_title(
    "C   Mobile-genetic-element and ARG-context effects",
    loc="left",
    fontweight="bold"
)


axC.text(
    1.07,
    len(plot_features) - 0.05,
    "Exact P",
    ha="center",
    va="bottom",
    fontweight="bold",
    fontsize=8
)


axC.axvline(
    1.015,
    color="#BDBDBD",
    linestyle=":",
    linewidth=0.7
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
    fontsize=7.5
)

axC.spines["top"].set_visible(False)
axC.spines["right"].set_visible(False)


# ============================================================
# PANEL D
# FOCAL mphA LOCUS STATUS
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


binary = np.array([
    [
        int(
            mpha[s][feature]
        )
        for feature, label
        in mpha_features
    ]
    for s in samples
])


cmap = ListedColormap([
    "#F2F2F2",
    "#4D4D4D"
])


axD.imshow(
    binary,
    aspect="auto",
    interpolation="none",
    cmap=cmap,
    vmin=0,
    vmax=1
)


axD.set_yticks(
    range(
        len(samples)
    )
)

axD.set_yticklabels([
    short[s]
    for s in samples
])


axD.set_xticks(
    range(
        len(mpha_features)
    )
)

axD.set_xticklabels(
    [
        label
        for feature, label
        in mpha_features
    ],
    rotation=32,
    ha="right"
)


# group separator
axD.axhline(
    2.5,
    color="black",
    linewidth=1.3
)


# cell symbols
for i in range(
    binary.shape[0]
):

    for j in range(
        binary.shape[1]
    ):

        value = binary[i, j]

        axD.text(
            j,
            i,
            "●" if value == 1 else "–",
            ha="center",
            va="center",
            fontsize=11,
            color=(
                "white"
                if value == 1
                else
                "#777777"
            ),
            fontweight="bold"
        )


# management-system markers beside rows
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
        -0.78,
        i,
        marker=marker,
        s=42,
        color=colour,
        edgecolor="black",
        linewidth=0.4,
        clip_on=False
    )


axD.set_xlim(
    -0.55,
    len(mpha_features) - 0.5
)


axD.set_title(
    "D   Farm-level distribution of the focal macrolide-resistance locus",
    loc="left",
    fontweight="bold"
)


delta = group_stat(
    "mphA_Mrx_plasmid_locus",
    "Cliffs_delta_C_vs_FR"
)

p = group_stat(
    "mphA_Mrx_plasmid_locus",
    "Exact_two_sided_P"
)


axD.text(
    0.99,
    1.04,
    (
        "Focal locus: 3/3 commercial, 0/3 free-range  "
        f"(δ={delta:+.2f}; exact P={p:.2f})"
    ),
    transform=axD.transAxes,
    ha="right",
    va="bottom",
    fontsize=8.5
)


for spine in axD.spines.values():

    spine.set_linewidth(0.7)


# ============================================================
# FIGURE FOOTER
# ============================================================

fig.text(
    0.5,
    0.018,
    (
        "Each point represents one independent farm-level composite metagenome "
        "(n=3 per production system). KMA burdens are read-level normalized "
        "resistance signals; mobilome and genomic-context metrics derive from "
        "assemblies. Diamonds indicate complete 3-vs-3 ordering. With three "
        "farms per group, the minimum possible two-sided exact P value is 0.10."
    ),
    ha="center",
    va="bottom",
    fontsize=8.5
)


# ============================================================
# SAVE
# ============================================================

fig.subplots_adjust(
    left=0.12,
    right=0.97,
    top=0.93,
    bottom=0.10
)


fig.savefig(
    PNG,
    dpi=600,
    bbox_inches="tight"
)

fig.savefig(
    PDF,
    bbox_inches="tight"
)

plt.close(fig)


# ============================================================
# CONSOLE SUMMARY
# ============================================================

print(
    "===== FIGURE 3 COMPLETE ====="
)

print()

print(
    "Panel A:"
)

print(
    "KMA ARG burden:",
    f"C={group_stat('KMA_ARG_burden_per_million_pairs', 'Commercial_mean'):.2f}",
    f"FR={group_stat('KMA_ARG_burden_per_million_pairs', 'Free_range_mean'):.2f}",
    f"delta={group_stat('KMA_ARG_burden_per_million_pairs', 'Cliffs_delta_C_vs_FR'):+.3f}",
    f"P={group_stat('KMA_ARG_burden_per_million_pairs', 'Exact_two_sided_P'):.3f}"
)

print()

print(
    "Panel B:"
)

for feature, label in zip(
    class_features,
    class_labels
):

    print(
        f"{label}: "
        f"C={group_stat(feature, 'Commercial_mean'):.2f}, "
        f"FR={group_stat(feature, 'Free_range_mean'):.2f}, "
        f"delta={group_stat(feature, 'Cliffs_delta_C_vs_FR'):+.3f}, "
        f"P={group_stat(feature, 'Exact_two_sided_P'):.3f}"
    )


print()

print(
    "Panel D focal locus:"
)

print(
    "Commercial:",
    sum(
        int(
            mpha[s][
                "Focal_mphA_Mrx_plasmid_locus"
            ]
        )
        for s in commercial
    ),
    "/3"
)

print(
    "Free-range:",
    sum(
        int(
            mpha[s][
                "Focal_mphA_Mrx_plasmid_locus"
            ]
        )
        for s in free_range
    ),
    "/3"
)

print()

print(
    "Files:"
)

print(PNG)
print(PDF)
print(SELECTED_OUT)
