#!/usr/bin/env python3

import csv
import re
import statistics
from pathlib import Path

import matplotlib.pyplot as plt
import matplotlib as mpl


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
    "FigureS1_top20_shared_HUMAnN_MetaCyc_pathways_FINAL.png"
)

PDF = (
    OUTDIR /
    "FigureS1_top20_shared_HUMAnN_MetaCyc_pathways_FINAL.pdf"
)

SOURCE_TSV = (
    SOURCEDIR /
    "FigureS1_top20_shared_HUMAnN_MetaCyc_pathways_source.tsv"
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

short_label = {
    "GHJTC01A": "C1",
    "GHJTC02A": "C2",
    "GHJTC03A": "C3",
    "GHJTF01A": "F1",
    "GHJTF02A": "F2",
    "GHJTF03A": "F3",
}


# ============================================================
# STYLE
# ============================================================

mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.size": 10,
    "axes.titlesize": 12,
    "axes.labelsize": 11,
    "xtick.labelsize": 10,
    "ytick.labelsize": 10,
    "legend.fontsize": 8,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.facecolor": "white",
})


# ============================================================
# HELPER
# ============================================================

def shorten_pathway(
    pathway,
    max_description=55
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


        # ----------------------------------------------------
        # Require pathway to be present in BOTH systems
        # ----------------------------------------------------

        commercial_total = sum(
            vals[s]
            for s in commercial
        )

        free_range_total = sum(
            vals[s]
            for s in free_range
        )

        if commercial_total <= 0:

            continue

        if free_range_total <= 0:

            continue


        mean_all = (
            statistics.mean(
                vals.values()
            )
        )

        commercial_mean = (
            statistics.mean(
                vals[s]
                for s in commercial
            )
        )

        free_range_mean = (
            statistics.mean(
                vals[s]
                for s in free_range
            )
        )


        pathways.append({
            "Pathway":
                pathway,

            "Values":
                vals,

            "Mean_all":
                mean_all,

            "Commercial_mean":
                commercial_mean,

            "Free_range_mean":
                free_range_mean,
        })


# ============================================================
# RANK AND SELECT TOP 20
# ============================================================

pathways.sort(
    key=lambda x: x["Mean_all"],
    reverse=True
)

top20 = pathways[:20]


# ============================================================
# WRITE SOURCE TABLE
# ============================================================

with open(
    SOURCE_TSV,
    "w",
    newline=""
) as f:

    writer = csv.writer(
        f,
        delimiter="\t"
    )

    writer.writerow([
        "Rank",
        "Pathway",
        "Mean_all_CPM",
        "Commercial_mean_CPM",
        "Free_range_mean_CPM",
        *samples,
    ])

    for rank, row in enumerate(
        top20,
        start=1
    ):

        writer.writerow([
            rank,
            row["Pathway"],
            row["Mean_all"],
            row["Commercial_mean"],
            row["Free_range_mean"],
            *[
                row["Values"][s]
                for s in samples
            ],
        ])


# ============================================================
# COLORS
# ============================================================

palette = []

for cmap_name in [
    "tab20",
    "tab20b"
]:

    cmap = plt.get_cmap(
        cmap_name
    )

    palette.extend(
        cmap.colors
    )


pathway_colors = {
    row["Pathway"]:
        palette[i]
    for i, row in enumerate(
        top20
    )
}


# ============================================================
# FIGURE
# ============================================================

fig, ax = plt.subplots(
    figsize=(
        15,
        9
    )
)


fig.suptitle(
    "Top 20 shared HUMAnN MetaCyc functional pathways in poultry microbiomes",
    fontsize=17,
    fontweight="bold",
    y=0.97
)


# Visual gap between management systems
x_positions = [
    0,
    1,
    2,
    4,
    5,
    6,
]


bottom = [
    0.0
] * len(samples)


# Reverse drawing order so rank 1 is toward top of bars
for rank, row in reversed(
    list(
        enumerate(
            top20,
            start=1
        )
    )
):

    vals = [
        row[
            "Values"
        ][s]
        for s in samples
    ]

    ax.bar(
        x_positions,
        vals,
        width=0.72,
        bottom=bottom,
        color=pathway_colors[
            row["Pathway"]
        ],
        edgecolor="white",
        linewidth=0.30,
        label=(
            f"{rank}. "
            f"{shorten_pathway(row['Pathway'])}"
        )
    )

    bottom = [
        a + b
        for a, b in zip(
            bottom,
            vals
        )
    ]


# ============================================================
# AXES
# ============================================================

ax.set_xticks(
    x_positions
)

ax.set_xticklabels([
    short_label[s]
    for s in samples
])

ax.set_ylabel(
    "Cumulative abundance of top 20 pathways (CPM)"
)

ax.set_xlim(
    -0.65,
    6.65
)


max_total = max(
    bottom
)

ax.set_ylim(
    0,
    max_total * 1.09
)


# Production-system separator
ax.axvline(
    3,
    color="black",
    linewidth=1.0
)


# Group labels
ax.text(
    1,
    max_total * 1.045,
    "Commercial",
    ha="center",
    va="center",
    fontweight="bold",
    fontsize=11
)

ax.text(
    5,
    max_total * 1.045,
    "Free-range",
    ha="center",
    va="center",
    fontweight="bold",
    fontsize=11
)


# ============================================================
# LEGEND
# ============================================================

handles, labels = (
    ax.get_legend_handles_labels()
)

ax.legend(
    handles[::-1],
    labels[::-1],
    title="Top 20 pathways shared by both systems",
    bbox_to_anchor=(
        1.01,
        1.0
    ),
    loc="upper left",
    frameon=False,
    ncol=1,
    fontsize=7.4,
    title_fontsize=9,
    handlelength=1.4,
    handletextpad=0.45
)


# ============================================================
# FOOTER
# ============================================================

fig.text(
    0.5,
    0.025,
    (
        "Pathways were required to have non-zero characterized CPM in both "
        "commercial and free-range production systems and were ranked by "
        "mean abundance across all six farm-level composite metagenomes."
    ),
    ha="center",
    fontsize=9
)


# ============================================================
# LAYOUT
# ============================================================

fig.subplots_adjust(
    left=0.08,
    right=0.70,
    top=0.89,
    bottom=0.11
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
# PRINT RANKED LIST
# ============================================================

print(
    "===== TOP 20 PATHWAYS PRESENT IN BOTH SYSTEMS ====="
)

print()

print(
    "Rank\tMean_CPM\tCommercial_mean\tFree_range_mean\tPathway"
)

for rank, row in enumerate(
    top20,
    start=1
):

    print(
        f"{rank}\t"
        f"{row['Mean_all']:.2f}\t"
        f"{row['Commercial_mean']:.2f}\t"
        f"{row['Free_range_mean']:.2f}\t"
        f"{row['Pathway']}"
    )


print()

print(
    "Files:"
)

print(PNG)
print(PDF)
print(SOURCE_TSV)
