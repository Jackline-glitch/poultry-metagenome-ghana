#!/usr/bin/env python3

import csv
import itertools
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
    "results/taxonomy/metaphlan/group_summaries/"
    "species_group_summary.tsv"
)

OUTDIR = (
    PROJECT /
    "results/final_thesis/figures"
)

SOURCEDIR = (
    PROJECT /
    "results/final_thesis/source_data/taxonomy"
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
    "FigureS3_top20_species_commercial_vs_free_range_v2.png"
)

PDF = (
    OUTDIR /
    "FigureS3_top20_species_commercial_vs_free_range_v2.pdf"
)

SOURCE_TSV = (
    SOURCEDIR /
    "FigureS3_top20_species_commercial_vs_free_range_source_v2.tsv"
)


# ============================================================
# STUDY DESIGN
# ============================================================

commercial = [
    "GHJTC01A",
    "GHJTC02A",
    "GHJTC03A",
]

free_range = [
    "GHJTF01A",
    "GHJTF02A",
    "GHJTF03A",
]

samples = (
    commercial
    +
    free_range
)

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
# HELPERS
# ============================================================

def clean_species(name):

    return (
        name
        .replace("_", " ")
        .strip()
    )


def cliffs_delta(
    cvals,
    fvals
):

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
    ) / 9.0


def exact_p(
    all_values
):
    """
    Exact two-sided permutation test based on
    absolute difference in group means.
    There are C(6,3)=20 possible assignments.
    """

    observed = abs(
        statistics.mean(
            all_values[:3]
        )
        -
        statistics.mean(
            all_values[3:]
        )
    )

    extreme = 0
    total = 0

    indices = range(6)

    for combo in itertools.combinations(
        indices,
        3
    ):

        group_a = set(
            combo
        )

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


# ============================================================
# READ DATA
# ============================================================

rows = []

with open(
    INPUT,
    newline=""
) as f:

    reader = csv.DictReader(
        f,
        delimiter="\t"
    )

    for row in reader:

        vals = {
            s:
                float(
                    row[s]
                )
            for s in samples
        }

        cvals = [
            vals[s]
            for s in commercial
        ]

        fvals = [
            vals[s]
            for s in free_range
        ]

        overall_mean = statistics.mean(
            vals.values()
        )

        rows.append({

            "Species":
                row["taxon"],

            "Display":
                clean_species(
                    row["taxon"]
                ),

            "Values":
                vals,

            "Commercial_mean":
                statistics.mean(
                    cvals
                ),

            "Free_range_mean":
                statistics.mean(
                    fvals
                ),

            "Commercial_median":
                statistics.median(
                    cvals
                ),

            "Free_range_median":
                statistics.median(
                    fvals
                ),

            "Overall_mean":
                overall_mean,

            "Cliffs_delta":
                cliffs_delta(
                    cvals,
                    fvals
                ),

            "Exact_P":
                exact_p(
                    cvals + fvals
                ),
        })


# ============================================================
# SELECT TOP 20 BY OVERALL MEAN
# ============================================================

rows.sort(
    key=lambda x:
        x["Overall_mean"],
    reverse=True
)

top20 = rows[:20]


# ============================================================
# WRITE SOURCE TABLE
# ============================================================

fields = [

    "Rank",
    "Species",

    "Overall_mean_percent",

    "Commercial_mean_percent",
    "Free_range_mean_percent",

    "Commercial_median_percent",
    "Free_range_median_percent",

    "Cliffs_delta_C_vs_FR",
    "Exact_two_sided_P",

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

    for rank, row in enumerate(
        top20,
        start=1
    ):

        out = {

            "Rank":
                rank,

            "Species":
                row["Species"],

            "Overall_mean_percent":
                row["Overall_mean"],

            "Commercial_mean_percent":
                row["Commercial_mean"],

            "Free_range_mean_percent":
                row["Free_range_mean"],

            "Commercial_median_percent":
                row["Commercial_median"],

            "Free_range_median_percent":
                row["Free_range_median"],

            "Cliffs_delta_C_vs_FR":
                row["Cliffs_delta"],

            "Exact_two_sided_P":
                row["Exact_P"],
        }


        for s in samples:

            out[s] = (
                row[
                    "Values"
                ][s]
            )


        writer.writerow(
            out
        )


# ============================================================
# FIGURE
# ============================================================

fig, ax = plt.subplots(
    figsize=(
        13.8,
        10.5
    )
)


fig.suptitle(
    "Relative abundance of the 20 most abundant species across poultry production systems",
    fontsize=16,
    fontweight="bold",
    y=0.97
)


# Reverse so highest abundance species appears at top
plot_rows = list(
    reversed(
        top20
    )
)


y_positions = np.arange(
    len(
        plot_rows
    )
)


offset = 0.18


# ============================================================
# DRAW EACH SPECIES
# ============================================================

for y, row in enumerate(
    plot_rows
):

    cvals = [
        row[
            "Values"
        ][s]
        for s in commercial
    ]

    fvals = [
        row[
            "Values"
        ][s]
        for s in free_range
    ]


    # --------------------------------------------------------
    # Commercial box
    # --------------------------------------------------------

    bp_c = ax.boxplot(
        [cvals],
        positions=[
            y + offset
        ],
        widths=0.28,
        vert=False,
        patch_artist=True,
        showfliers=False,

        medianprops={
            "color": "black",
            "linewidth": 0.9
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
        0.24
    )

    bp_c[
        "boxes"
    ][0].set_edgecolor(
        COMMERCIAL
    )


    # --------------------------------------------------------
    # Free-range box
    # --------------------------------------------------------

    bp_f = ax.boxplot(
        [fvals],
        positions=[
            y - offset
        ],
        widths=0.28,
        vert=False,
        patch_artist=True,
        showfliers=False,

        medianprops={
            "color": "black",
            "linewidth": 0.9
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
        0.24
    )

    bp_f[
        "boxes"
    ][0].set_edgecolor(
        FREE_RANGE
    )


    # --------------------------------------------------------
    # Individual commercial farms
    # --------------------------------------------------------

    jitter = [
        -0.055,
        0,
        0.055
    ]


    for j, value in enumerate(
        cvals
    ):

        ax.scatter(
            value,
            y + offset + jitter[j],
            marker="s",
            s=28,
            color=COMMERCIAL,
            edgecolor="black",
            linewidth=0.35,
            zorder=5
        )


    # --------------------------------------------------------
    # Individual free-range farms
    # --------------------------------------------------------

    for j, value in enumerate(
        fvals
    ):

        ax.scatter(
            value,
            y - offset + jitter[j],
            marker="o",
            s=28,
            color=FREE_RANGE,
            edgecolor="black",
            linewidth=0.35,
            zorder=5
        )


    # --------------------------------------------------------
    # GROUP MEANS
    # Larger black-edged markers
    # --------------------------------------------------------

    ax.scatter(
        row[
            "Commercial_mean"
        ],
        y + offset,
        marker="s",
        s=72,
        facecolor=COMMERCIAL,
        edgecolor="black",
        linewidth=1.0,
        zorder=7
    )


    ax.scatter(
        row[
            "Free_range_mean"
        ],
        y - offset,
        marker="o",
        s=72,
        facecolor=FREE_RANGE,
        edgecolor="black",
        linewidth=1.0,
        zorder=7
    )


# ============================================================
# LABELS
# ============================================================

ax.set_yticks(
    y_positions
)

ax.set_yticklabels(
    [
        row[
            "Display"
        ]
        for row in plot_rows
    ],
    fontstyle="italic"
)


ax.set_xscale(
    "symlog",
    linthresh=0.10,
    linscale=0.8,
    base=10
)

ax.set_xlabel(
    "MetaPhlAn relative abundance (%) — symmetric log scale"
)


ax.set_title(
    "Top 20 species ranked by mean abundance across all six farms",
    loc="left",
    fontweight="bold",
    pad=12
)


# faint horizontal row guides
for y in y_positions:

    ax.axhline(
        y,
        color="#EEEEEE",
        linewidth=0.7,
        zorder=0
    )


ax.set_axisbelow(
    True
)


# ============================================================
# RIGHT-HAND STATISTICS
# ============================================================

all_values = [
    row[
        "Values"
    ][s]
    for row in top20
    for s in samples
]

data_max = max(
    all_values
)

stat_x_delta = (
    data_max * 1.16
)

stat_x_p = (
    data_max * 1.38
)


ax.axvline(
    data_max * 1.10,
    color="#C7C7C7",
    linestyle=":",
    linewidth=0.8
)


for y, row in enumerate(
    plot_rows
):

    delta = row[
        "Cliffs_delta"
    ]

    p = row[
        "Exact_P"
    ]


    ax.text(
        stat_x_delta,
        y,
        f"{delta:+.2f}",
        ha="center",
        va="center",
        fontsize=7.6
    )


    ax.text(
        stat_x_p,
        y,
        f"{p:.2f}",
        ha="center",
        va="center",
        fontsize=7.6
    )


ax.text(
    stat_x_delta,
    len(plot_rows) - 0.02,
    "Cliff's δ",
    ha="center",
    va="bottom",
    fontweight="bold",
    fontsize=8
)


ax.text(
    stat_x_p,
    len(plot_rows) - 0.02,
    "Exact P",
    ha="center",
    va="bottom",
    fontweight="bold",
    fontsize=8
)


ax.set_xlim(
    0,
    data_max * 1.55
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
        markerfacecolor=COMMERCIAL,
        markeredgecolor="black",
        markersize=7,
        label="Commercial farm"
    ),

    Line2D(
        [0],
        [0],
        marker="o",
        linestyle="None",
        markerfacecolor=FREE_RANGE,
        markeredgecolor="black",
        markersize=7,
        label="Free-range farm"
    ),

    Line2D(
        [0],
        [0],
        marker="s",
        linestyle="None",
        markerfacecolor=COMMERCIAL,
        markeredgecolor="black",
        markeredgewidth=1.2,
        markersize=10,
        label="Commercial mean"
    ),

    Line2D(
        [0],
        [0],
        marker="o",
        linestyle="None",
        markerfacecolor=FREE_RANGE,
        markeredgecolor="black",
        markeredgewidth=1.2,
        markersize=10,
        label="Free-range mean"
    ),
]


ax.legend(
    handles=legend_handles,
    frameon=False,
    loc="upper center",
    bbox_to_anchor=(
        0.50,
        -0.10
    ),
    ncol=4,
    columnspacing=1.4,
    handletextpad=0.5
)


# ============================================================
# FOOTER
# ============================================================

fig.text(
    0.5,
    0.025,
    (
        "Boxes summarize the three independent farm-level composite "
        "metagenomes per production system; small symbols denote individual "
        "farms and larger black-edged symbols denote group means. Species "
        "were selected by overall mean relative abundance across all six farms. "
        "The abundance axis uses a symmetric-log transformation to retain zero "
        "values while improving visibility of lower-abundance species. With n=3 "
        "farms per system, the minimum possible two-sided exact P value is 0.10."
    ),
    ha="center",
    va="bottom",
    fontsize=8.3
)


# ============================================================
# LAYOUT
# ============================================================

fig.subplots_adjust(
    left=0.25,
    right=0.97,
    top=0.90,
    bottom=0.18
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
# CONSOLE OUTPUT
# ============================================================

print(
    "===== TOP 20 SPECIES BOXPLOT COMPLETE ====="
)

print()

print(
    "Rank\tSpecies\tOverall_mean\tCommercial_mean\t"
    "Free_range_mean\tDelta\tExact_P"
)


for rank, row in enumerate(
    top20,
    start=1
):

    print(
        f"{rank}\t"
        f"{row['Species']}\t"
        f"{row['Overall_mean']:.3f}\t"
        f"{row['Commercial_mean']:.3f}\t"
        f"{row['Free_range_mean']:.3f}\t"
        f"{row['Cliffs_delta']:+.3f}\t"
        f"{row['Exact_P']:.3f}"
    )


print()

print(
    "Files:"
)

print(PNG)
print(PDF)
print(SOURCE_TSV)
