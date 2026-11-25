#!/usr/bin/env python3

import csv
import itertools
import re
import statistics
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.lines import Line2D


# ============================================================
# PATHS
# ============================================================

PROJECT = Path("/data/poultry_metagenome")

INPUT = (
    PROJECT /
    "results/functional/humann/analysis_ready/pathways/"
    "pathabundance_metacyc_characterized_cpm.tsv"
)

OUTDIR = (
    PROJECT /
    "results/final_thesis/figures"
)

SOURCEDIR = (
    PROJECT /
    "results/final_thesis/source_data/functional_pathways"
)

OUTDIR.mkdir(
    parents=True,
    exist_ok=True
)

SOURCEDIR.mkdir(
    parents=True,
    exist_ok=True
)

PNG = (
    OUTDIR /
    "FigureS1_top20_HUMAnN_MetaCyc_pathways_FINAL.png"
)

PDF = (
    OUTDIR /
    "FigureS1_top20_HUMAnN_MetaCyc_pathways_FINAL.pdf"
)

SOURCE_TSV = (
    SOURCEDIR /
    "FigureS1_top20_HUMAnN_MetaCyc_pathways_source.tsv"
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

short_label = {
    "GHJTC01A": "C1",
    "GHJTC02A": "C2",
    "GHJTC03A": "C3",
    "GHJTF01A": "F1",
    "GHJTF02A": "F2",
    "GHJTF03A": "F3",
}

COMMERCIAL_COLOR = "#F28E2B"
FREE_RANGE_COLOR = "#2C7BB6"


# ============================================================
# STYLE
# ============================================================

mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.size": 9,
    "axes.titlesize": 11,
    "axes.labelsize": 10,
    "xtick.labelsize": 9,
    "ytick.labelsize": 8,
    "legend.fontsize": 8,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.facecolor": "white",
})


# ============================================================
# FUNCTIONS
# ============================================================

def exact_group_p(vals):

    observed = abs(
        statistics.mean(
            vals[s]
            for s in commercial
        )
        -
        statistics.mean(
            vals[s]
            for s in free_range
        )
    )

    extreme = 0
    total = 0

    for combination in itertools.combinations(
        samples,
        3
    ):

        group_a = set(
            combination
        )

        group_b = [
            s
            for s in samples
            if s not in group_a
        ]

        x = [
            vals[s]
            for s in group_a
        ]

        y = [
            vals[s]
            for s in group_b
        ]

        difference = abs(
            statistics.mean(x)
            -
            statistics.mean(y)
        )

        if difference >= observed - 1e-12:
            extreme += 1

        total += 1

    return extreme / total


def cliffs_delta(vals):

    gt = 0
    lt = 0

    for c in commercial:

        for f in free_range:

            if vals[c] > vals[f]:
                gt += 1

            elif vals[c] < vals[f]:
                lt += 1

    return (
        gt - lt
    ) / 9.0


def row_zscore(values):

    mean = statistics.mean(
        values
    )

    sd = statistics.stdev(
        values
    )

    if sd == 0:
        return [
            0.0
            for _ in values
        ]

    return [
        (x - mean) / sd
        for x in values
    ]


def shorten_pathway(
    pathway,
    max_description=54
):

    pathway = pathway.strip()

    if ": " in pathway:

        pathway_id, description = (
            pathway.split(
                ": ",
                1
            )
        )

    else:

        pathway_id = pathway
        description = ""

    description = re.sub(
        r"\s+",
        " ",
        description
    )

    if len(description) > max_description:

        description = (
            description[
                :max_description - 1
            ].rstrip()
            +
            "…"
        )

    if description:

        return (
            f"{pathway_id}: "
            f"{description}"
        )

    return pathway_id


# ============================================================
# READ HUMANN PATHWAY TABLE
# ============================================================

pathways = []

with open(
    INPUT,
    newline=""
) as f:

    reader = csv.DictReader(
        f,
        delimiter="\t"
    )

    pathway_col = (
        reader.fieldnames[0]
    )

    sample_cols = {
        s:
            f"{s}_Abundance-CPM"
        for s in samples
    }

    for row in reader:

        pathway = (
            row[
                pathway_col
            ].strip()
        )

        vals = {
            s:
                float(
                    row[
                        sample_cols[s]
                    ]
                )
            for s in samples
        }

        mean_all = statistics.mean(
            vals.values()
        )

        pathways.append({
            "Pathway": pathway,
            "Values": vals,
            "Mean_all": mean_all,
        })


# ============================================================
# TOP 20 BY MEAN CPM
# ============================================================

pathways.sort(
    key=lambda x: x["Mean_all"],
    reverse=True
)

top20 = pathways[:20]


# ============================================================
# GROUP STATISTICS
# ============================================================

summary_rows = []

for rank, row in enumerate(
    top20,
    start=1
):

    vals = row["Values"]

    c_mean = statistics.mean(
        vals[s]
        for s in commercial
    )

    f_mean = statistics.mean(
        vals[s]
        for s in free_range
    )

    delta = cliffs_delta(
        vals
    )

    p_value = exact_group_p(
        vals
    )


    if (
        min(
            vals[s]
            for s in commercial
        )
        >
        max(
            vals[s]
            for s in free_range
        )
    ):

        ordering = (
            "Commercial_gt_FR"
        )

    elif (
        min(
            vals[s]
            for s in free_range
        )
        >
        max(
            vals[s]
            for s in commercial
        )
    ):

        ordering = (
            "FR_gt_Commercial"
        )

    else:

        ordering = "Overlap"


    out = {

        "Rank":
            rank,

        "Pathway":
            row["Pathway"],

        "Display_label":
            shorten_pathway(
                row["Pathway"]
            ),

        "Mean_all_CPM":
            row["Mean_all"],

        "Commercial_mean_CPM":
            c_mean,

        "Free_range_mean_CPM":
            f_mean,

        "Cliffs_delta_C_vs_FR":
            delta,

        "Exact_two_sided_P":
            p_value,

        "Complete_ordering":
            ordering,
    }


    for s in samples:

        out[s] = vals[s]


    summary_rows.append(
        out
    )


# ============================================================
# WRITE SOURCE TABLE
# ============================================================

fields = [

    "Rank",
    "Pathway",
    "Display_label",

    "Mean_all_CPM",

    "Commercial_mean_CPM",
    "Free_range_mean_CPM",

    "Cliffs_delta_C_vs_FR",
    "Exact_two_sided_P",

    "Complete_ordering",

    *samples,
]


with open(
    SOURCE_TSV,
    "w",
    newline=""
) as f:

    writer = csv.DictWriter(
        f,
        fieldnames=fields,
        delimiter="\t"
    )

    writer.writeheader()

    writer.writerows(
        summary_rows
    )


# ============================================================
# HEATMAP MATRIX
# ============================================================

plot_rows = list(
    reversed(
        summary_rows
    )
)

heat_matrix = []

for row in plot_rows:

    values = [
        row[s]
        for s in samples
    ]

    heat_matrix.append(
        row_zscore(
            values
        )
    )


heat_matrix = np.array(
    heat_matrix
)


# ============================================================
# FIGURE
# ============================================================

fig = plt.figure(
    figsize=(18, 12)
)

gs = fig.add_gridspec(
    1,
    2,
    width_ratios=[
        1.10,
        1.05
    ],
    wspace=0.42
)


axA = fig.add_subplot(
    gs[0, 0]
)

axB = fig.add_subplot(
    gs[0, 1]
)


fig.suptitle(
    "Top 20 HUMAnN MetaCyc functional pathways across poultry microbiomes",
    fontsize=17,
    fontweight="bold",
    y=0.97
)


# ============================================================
# PANEL A — HEATMAP
# ============================================================

im = axA.imshow(
    heat_matrix,
    aspect="auto",
    cmap="RdBu_r",
    vmin=-2,
    vmax=2
)


axA.set_xticks(
    range(
        len(samples)
    )
)

axA.set_xticklabels([
    short_label[s]
    for s in samples
])


axA.set_yticks(
    range(
        len(plot_rows)
    )
)

axA.set_yticklabels([
    row[
        "Display_label"
    ]
    for row in plot_rows
])


axA.axvline(
    2.5,
    color="black",
    linewidth=1.0
)


axA.set_title(
    "A   Farm-level pathway abundance profiles",
    loc="left",
    fontweight="bold",
    pad=12
)


axA.text(
    0.25,
    -0.055,
    "Commercial",
    transform=axA.transAxes,
    ha="center",
    va="top",
    fontweight="bold",
    fontsize=10
)

axA.text(
    0.75,
    -0.055,
    "Free-range",
    transform=axA.transAxes,
    ha="center",
    va="top",
    fontweight="bold",
    fontsize=10
)


cbar = fig.colorbar(
    im,
    ax=axA,
    fraction=0.028,
    pad=0.025
)

cbar.set_label(
    "Within-pathway z-score"
)


# ============================================================
# PANEL B — HORIZONTAL GROUPED BOXPLOTS
# ============================================================

# Each pathway gets two adjacent horizontal boxes:
# Commercial above; Free-range below.

commercial_positions = []
free_positions = []

for y in range(
    len(plot_rows)
):

    commercial_positions.append(
        y + 0.17
    )

    free_positions.append(
        y - 0.17
    )


commercial_box_data = [
    [
        row[s]
        for s in commercial
    ]
    for row in plot_rows
]

free_box_data = [
    [
        row[s]
        for s in free_range
    ]
    for row in plot_rows
]


# ------------------------------------------------------------
# Commercial boxes
# ------------------------------------------------------------

bp_c = axB.boxplot(
    commercial_box_data,
    positions=
        commercial_positions,
    widths=0.27,
    vert=False,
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


for box in bp_c[
    "boxes"
]:

    box.set_facecolor(
        COMMERCIAL_COLOR
    )

    box.set_alpha(
        0.28
    )

    box.set_edgecolor(
        COMMERCIAL_COLOR
    )


# ------------------------------------------------------------
# Free-range boxes
# ------------------------------------------------------------

bp_f = axB.boxplot(
    free_box_data,
    positions=
        free_positions,
    widths=0.27,
    vert=False,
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


for box in bp_f[
    "boxes"
]:

    box.set_facecolor(
        FREE_RANGE_COLOR
    )

    box.set_alpha(
        0.28
    )

    box.set_edgecolor(
        FREE_RANGE_COLOR
    )


# ============================================================
# INDIVIDUAL FARM POINTS
# ============================================================

point_offsets = [
    -0.06,
    0,
    0.06
]


for y, row in enumerate(
    plot_rows
):

    # Commercial farms
    for offset, s in zip(
        point_offsets,
        commercial
    ):

        axB.scatter(
            row[s],
            y + 0.17 + offset,
            marker="s",
            s=24,
            color=COMMERCIAL_COLOR,
            edgecolor="black",
            linewidth=0.35,
            zorder=4
        )


    # Free-range farms
    for offset, s in zip(
        point_offsets,
        free_range
    ):

        axB.scatter(
            row[s],
            y - 0.17 + offset,
            marker="o",
            s=24,
            color=FREE_RANGE_COLOR,
            edgecolor="black",
            linewidth=0.35,
            zorder=4
        )


# ============================================================
# PANEL B AXES
# ============================================================

axB.set_yticks(
    range(
        len(plot_rows)
    )
)

axB.set_yticklabels([
    f"Rank {row['Rank']}"
    for row in plot_rows
])


axB.set_ylim(
    -0.7,
    len(plot_rows) - 0.3
)


axB.set_xlabel(
    "Characterized MetaCyc pathway abundance (CPM)"
)


axB.set_title(
    "B   Production-system pathway abundance",
    loc="left",
    fontweight="bold",
    pad=12
)


# ============================================================
# OPTIONAL P-VALUE COLUMN
# ============================================================

# Add exact P values to right of each row.

all_values = []

for row in plot_rows:

    for s in samples:

        all_values.append(
            row[s]
        )


xmin = min(
    all_values
)

xmax = max(
    all_values
)

xrange = (
    xmax - xmin
)

if xrange <= 0:
    xrange = 1.0


# Leave some room on right for P values
axB.set_xlim(
    max(
        0,
        xmin - 0.08 * xrange
    ),
    xmax + 0.32 * xrange
)


p_x = (
    xmax
    +
    0.22 * xrange
)


axB.text(
    p_x,
    len(plot_rows) - 0.05,
    "Exact P",
    ha="center",
    va="bottom",
    fontweight="bold",
    fontsize=8
)


for y, row in enumerate(
    plot_rows
):

    axB.text(
        p_x,
        y,
        f"{row['Exact_two_sided_P']:.2f}",
        ha="center",
        va="center",
        fontsize=7.5
    )


# ============================================================
# LEGEND
# ============================================================

legend_handles = [

    Line2D(
        [0],
        [0],
        marker="s",
        linestyle="None",
        markerfacecolor=COMMERCIAL_COLOR,
        markeredgecolor="black",
        markersize=7,
        label="Commercial"
    ),

    Line2D(
        [0],
        [0],
        marker="o",
        linestyle="None",
        markerfacecolor=FREE_RANGE_COLOR,
        markeredgecolor="black",
        markersize=7,
        label="Free-range"
    ),
]


axB.legend(
    handles=legend_handles,
    frameon=False,
    loc="lower right",
    title="Management system",
    title_fontsize=8.5
)


# ============================================================
# FOOTER
# ============================================================

fig.text(
    0.5,
    0.025,
    (
        "Top 20 pathways were ranked by mean characterized CPM across all six "
        "farm-level composite metagenomes. Heatmap values are standardized within "
        "each pathway; boxplots show the three farms per production system with "
        "individual farm values overlaid."
    ),
    ha="center",
    fontsize=9
)


# ============================================================
# LAYOUT
# ============================================================

fig.subplots_adjust(
    left=0.29,
    right=0.96,
    top=0.91,
    bottom=0.10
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

plt.close(fig)


# ============================================================
# CONSOLE OUTPUT
# ============================================================

print(
    "===== TOP 20 HUMANN HEATMAP + BOXPLOT COMPLETE ====="
)

print()

print(
    "Rank\tC_mean\tFR_mean\tDelta\tExact_P\tPathway"
)

for row in summary_rows:

    print(
        f"{row['Rank']}\t"
        f"{row['Commercial_mean_CPM']:.2f}\t"
        f"{row['Free_range_mean_CPM']:.2f}\t"
        f"{row['Cliffs_delta_C_vs_FR']:+.3f}\t"
        f"{row['Exact_two_sided_P']:.3f}\t"
        f"{row['Pathway']}"
    )


print()

print(
    "Files:"
)

print(PNG)
print(PDF)
print(SOURCE_TSV)
