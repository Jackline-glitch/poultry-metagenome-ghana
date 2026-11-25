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
    "FigureS3_top20_species_commercial_vs_free_range_v4.png"
)

PDF = (
    OUTDIR /
    "FigureS3_top20_species_commercial_vs_free_range_v4.pdf"
)

SOURCE_TSV = (
    SOURCEDIR /
    "FigureS3_top20_species_commercial_vs_free_range_source_v4.tsv"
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
                statistics.mean(
                    vals.values()
                ),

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
# SELECT TOP 20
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

fig = plt.figure(
    figsize=(
        13.2,
        10.3
    )
)

gs = fig.add_gridspec(
    1,
    2,
    width_ratios=[
        7.2,
        1.25
    ],
    wspace=0.025
)

ax = fig.add_subplot(
    gs[0, 0]
)

axStat = fig.add_subplot(
    gs[0, 1],
    sharey=ax
)


fig.suptitle(
    "Relative abundance of the 20 most abundant species across poultry production systems",
    fontsize=16,
    fontweight="bold",
    y=0.975
)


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
# DRAW BOXPLOTS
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


    # Commercial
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
            "color": "#666666",
            "linewidth": 0.7
        },

        capprops={
            "color": "#666666",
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
        0.22
    )

    bp_c[
        "boxes"
    ][0].set_edgecolor(
        COMMERCIAL
    )


    # Free-range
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
            "color": "#666666",
            "linewidth": 0.7
        },

        capprops={
            "color": "#666666",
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
        0.22
    )

    bp_f[
        "boxes"
    ][0].set_edgecolor(
        FREE_RANGE
    )


    jitter = [
        -0.05,
        0,
        0.05
    ]


    # Commercial farm values
    for j, value in enumerate(
        cvals
    ):

        ax.scatter(
            value,
            y + offset + jitter[j],
            marker="s",
            s=26,
            color=COMMERCIAL,
            edgecolor="black",
            linewidth=0.35,
            zorder=5
        )


    # Free-range farm values
    for j, value in enumerate(
        fvals
    ):

        ax.scatter(
            value,
            y - offset + jitter[j],
            marker="o",
            s=26,
            color=FREE_RANGE,
            edgecolor="black",
            linewidth=0.35,
            zorder=5
        )


    # Commercial mean
    ax.scatter(
        row[
            "Commercial_mean"
        ],
        y + offset,
        marker="s",
        s=58,
        facecolor=COMMERCIAL,
        edgecolor="black",
        linewidth=0.9,
        zorder=7
    )


    # Free-range mean
    ax.scatter(
        row[
            "Free_range_mean"
        ],
        y - offset,
        marker="o",
        s=58,
        facecolor=FREE_RANGE,
        edgecolor="black",
        linewidth=0.9,
        zorder=7
    )


# ============================================================
# MAIN AXIS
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
    fontstyle="italic",
    fontsize=9
)


ax.set_xscale(
    "symlog",
    linthresh=0.10,
    linscale=0.8,
    base=10
)


ax.set_xlabel(
    "MetaPhlAn relative abundance (%) — symmetric log scale",
    labelpad=8
)


ax.set_title(
    "Top 20 species ranked by mean abundance across all six farms",
    loc="left",
    fontweight="bold",
    pad=11
)


for y in y_positions:

    ax.axhline(
        y,
        color="#EFEFEF",
        linewidth=0.7,
        zorder=0
    )


ax.set_axisbelow(
    True
)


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


ax.set_xlim(
    0,
    data_max * 1.20
)


# ============================================================
# STATISTICS PANEL
# ============================================================

axStat.set_xlim(
    0,
    2
)

axStat.set_ylim(
    ax.get_ylim()
)

axStat.set_xticks([
    0.55,
    1.50
])

axStat.set_xticklabels(
    [
        "Cliff's δ",
        "Exact P"
    ],
    fontweight="bold",
    fontsize=9
)

axStat.xaxis.tick_top()

axStat.tick_params(
    axis="x",
    length=0,
    pad=7
)

axStat.tick_params(
    axis="y",
    left=False,
    labelleft=False
)


for y, row in enumerate(
    plot_rows
):

    axStat.axhline(
        y,
        color="#EFEFEF",
        linewidth=0.7,
        zorder=0
    )


    axStat.text(
        0.55,
        y,
        f"{row['Cliffs_delta']:+.2f}",
        ha="center",
        va="center",
        fontsize=8.3
    )


    axStat.text(
        1.50,
        y,
        f"{row['Exact_P']:.2f}",
        ha="center",
        va="center",
        fontsize=8.3
    )


axStat.axvline(
    1.02,
    color="#DDDDDD",
    linewidth=0.8
)


for spine in [
    "top",
    "right",
    "bottom"
]:

    axStat.spines[
        spine
    ].set_visible(
        False
    )


axStat.spines[
    "left"
].set_color(
    "#BDBDBD"
)

axStat.spines[
    "left"
].set_linewidth(
    0.8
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
        markeredgewidth=0.6,
        markersize=5.5,
        label="Commercial farm"
    ),

    Line2D(
        [0],
        [0],
        marker="o",
        linestyle="None",
        markerfacecolor=FREE_RANGE,
        markeredgecolor="black",
        markeredgewidth=0.6,
        markersize=5.5,
        label="Free-range farm"
    ),

    Line2D(
        [0],
        [0],
        marker="s",
        linestyle="None",
        markerfacecolor=COMMERCIAL,
        markeredgecolor="black",
        markeredgewidth=1.0,
        markersize=8,
        label="Commercial mean"
    ),

    Line2D(
        [0],
        [0],
        marker="o",
        linestyle="None",
        markerfacecolor=FREE_RANGE,
        markeredgecolor="black",
        markeredgewidth=1.0,
        markersize=8,
        label="Free-range mean"
    ),
]


ax.legend(
    handles=legend_handles,
    frameon=False,
    loc="upper center",
    bbox_to_anchor=(
        0.58,
        -0.08
    ),
    ncol=4,
    columnspacing=1.2,
    handletextpad=0.4,
    borderaxespad=0
)


# ============================================================
# FOOTER
# ============================================================

fig.text(
    0.5,
    0.024,
    (
        "Boxes summarize the three independent farm-level composite metagenomes "
        "per production system; small symbols denote individual farms and "
        "larger black-edged symbols denote group means. Species were ranked "
        "by overall mean relative abundance across all six farms. "
        "With n=3 farms per system, the minimum possible two-sided exact "
        "P value is 0.10."
    ),
    ha="center",
    va="bottom",
    fontsize=7.7
)


# ============================================================
# LAYOUT
# ============================================================

fig.subplots_adjust(
    left=0.32,
    right=0.985,
    top=0.90,
    bottom=0.14
)


# ============================================================
# SAVE
# ============================================================

fig.savefig(
    PNG,
    dpi=600,
    bbox_inches="tight",
    pad_inches=0.08
)

fig.savefig(
    PDF,
    bbox_inches="tight",
    pad_inches=0.08
)

plt.close(
    fig
)


# ============================================================
# CONSOLE
# ============================================================

print(
    "===== TOP 20 SPECIES BOXPLOT V4 COMPLETE ====="
)

print()

print(
    "Top 20 species:"
)

for rank, row in enumerate(
    top20,
    start=1
):

    print(
        f"{rank:2d}. "
        f"{row['Species']:<45s} "
        f"C={row['Commercial_mean']:.3f}%  "
        f"FR={row['Free_range_mean']:.3f}%  "
        f"delta={row['Cliffs_delta']:+.3f}  "
        f"P={row['Exact_P']:.2f}"
    )


print()

print(
    "Files:"
)

print(PNG)
print(PDF)
print(SOURCE_TSV)
