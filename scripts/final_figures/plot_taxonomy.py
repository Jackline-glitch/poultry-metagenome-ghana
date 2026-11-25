#!/usr/bin/env python3
import os

import csv
import itertools
import statistics
from pathlib import Path

import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.lines import Line2D
from matplotlib.patches import Polygon


# ============================================================
# PATHS
# ============================================================

PROJECT = Path(os.environ.get("POULTRY_PROJECT", "/data/poultry_metagenome"))

GENUS_FILE = (
    PROJECT /
    "results/taxonomy/metaphlan/rank_tables/metaphlan_genus.tsv"
)

ALPHA_FILE = (
    PROJECT /
    "results/taxonomy/metaphlan/diversity/alpha_diversity_species.tsv"
)

PCOA_FILE = (
    PROJECT /
    "results/taxonomy/metaphlan/diversity/bray_curtis_pcoa_species.tsv"
)

PERMANOVA_FILE = (
    PROJECT /
    "results/taxonomy/metaphlan/diversity/exact_permanova_species.tsv"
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

short_label = {
    "GHJTC01A": "C1",
    "GHJTC02A": "C2",
    "GHJTC03A": "C3",
    "GHJTF01A": "F1",
    "GHJTF02A": "F2",
    "GHJTF03A": "F3",
}


# ============================================================
# COLORS
# Keep consistent with the figure style you showed:
# Commercial = orange squares
# Free-range = blue circles
# ============================================================

COMMERCIAL_COLOR = "#F28E2B"
FREE_RANGE_COLOR = "#2C7BB6"


# ============================================================
# GENERAL PLOT STYLE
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
# HELPER FUNCTIONS
# ============================================================

def exact_two_group_p(values):
    """
    Exact two-sided permutation test using absolute
    difference in group means.

    n = 3 farms per system gives 20 possible 3-vs-3
    assignments.
    """

    observed = abs(
        statistics.mean(
            values[s]
            for s in commercial
        )
        -
        statistics.mean(
            values[s]
            for s in free_range
        )
    )

    extreme = 0
    total = 0

    for comb in itertools.combinations(
        samples,
        3
    ):

        group_a = set(comb)

        x = [
            values[s]
            for s in samples
            if s in group_a
        ]

        y = [
            values[s]
            for s in samples
            if s not in group_a
        ]

        diff = abs(
            statistics.mean(x)
            -
            statistics.mean(y)
        )

        if diff >= observed - 1e-12:
            extreme += 1

        total += 1

    return extreme / total


def convex_hull(points):
    """
    Monotonic-chain convex hull.
    """

    pts = sorted(
        set(points)
    )

    if len(pts) <= 2:
        return pts

    def cross(o, a, b):
        return (
            (a[0] - o[0]) *
            (b[1] - o[1])
            -
            (a[1] - o[1]) *
            (b[0] - o[0])
        )

    lower = []

    for p in pts:

        while (
            len(lower) >= 2
            and
            cross(
                lower[-2],
                lower[-1],
                p
            ) <= 0
        ):
            lower.pop()

        lower.append(p)

    upper = []

    for p in reversed(pts):

        while (
            len(upper) >= 2
            and
            cross(
                upper[-2],
                upper[-1],
                p
            ) <= 0
        ):
            upper.pop()

        upper.append(p)

    return (
        lower[:-1]
        +
        upper[:-1]
    )


# ============================================================
# PANEL A DATA:
# TOP 30 GENERA + OTHER
# ============================================================

genus_rows = []

with open(
    GENUS_FILE,
    newline=""
) as f:

    reader = csv.DictReader(
        f,
        delimiter="\t"
    )

    for row in reader:

        genus = (
            row["clade_name"]
            .split("|")[-1]
            .replace("g__", "")
        )

        vals = {
            s: float(row[s])
            for s in samples
        }

        mean_abundance = (
            statistics.mean(
                vals.values()
            )
        )

        genus_rows.append({
            "Genus": genus,
            "Mean": mean_abundance,
            "Values": vals,
        })


genus_rows.sort(
    key=lambda x: x["Mean"],
    reverse=True
)

TOP_N = 30

top_rows = genus_rows[:TOP_N]

top_genera = [
    r["Genus"]
    for r in top_rows
]


# ============================================================
# CREATE OTHER CATEGORY
# ============================================================

other_values = {}

for s in samples:

    top_sum = sum(
        r["Values"][s]
        for r in top_rows
    )

    # MetaPhlAn relative abundances should sum to about 100
    other_values[s] = max(
        0.0,
        100.0 - top_sum
    )


# ============================================================
# WRITE FIGURE SOURCE DATA
# ============================================================

source_file = (
    SOURCEDIR /
    "Figure1_top30_genera_plus_other.tsv"
)

with open(
    source_file,
    "w",
    newline=""
) as f:

    writer = csv.writer(
        f,
        delimiter="\t"
    )

    writer.writerow(
        [
            "Genus",
            *samples,
            "Mean_percent"
        ]
    )

    for r in top_rows:

        vals = [
            r["Values"][s]
            for s in samples
        ]

        writer.writerow(
            [
                r["Genus"],
                *[
                    f"{x:.8f}"
                    for x in vals
                ],
                f"{r['Mean']:.8f}"
            ]
        )

    other_mean = statistics.mean(
        other_values.values()
    )

    writer.writerow(
        [
            "Other",
            *[
                f"{other_values[s]:.8f}"
                for s in samples
            ],
            f"{other_mean:.8f}"
        ]
    )


# ============================================================
# PANEL B DATA:
# ALPHA DIVERSITY
# ============================================================

alpha = {}

with open(
    ALPHA_FILE,
    newline=""
) as f:

    reader = csv.DictReader(
        f,
        delimiter="\t"
    )

    for row in reader:

        alpha[
            row["SampleID"]
        ] = float(
            row["Shannon"]
        )


shannon_p = exact_two_group_p(
    alpha
)


# ============================================================
# PANEL C DATA:
# PCoA
# ============================================================

pcoa = {}

with open(
    PCOA_FILE,
    newline=""
) as f:

    reader = csv.DictReader(
        f,
        delimiter="\t"
    )

    for row in reader:

        pcoa[
            row["SampleID"]
        ] = {
            "x": float(
                row["PCoA1"]
            ),
            "y": float(
                row["PCoA2"]
            ),
            "xvar": float(
                row[
                    "PCoA1_variance_percent"
                ]
            ),
            "yvar": float(
                row[
                    "PCoA2_variance_percent"
                ]
            ),
        }


pc1_variance = (
    pcoa[samples[0]]["xvar"]
)

pc2_variance = (
    pcoa[samples[0]]["yvar"]
)


# ============================================================
# PERMANOVA
# ============================================================

with open(
    PERMANOVA_FILE,
    newline=""
) as f:

    row = next(
        csv.DictReader(
            f,
            delimiter="\t"
        )
    )


pseudo_f = float(
    row["Observed_Pseudo_F"]
)

r2 = float(
    row["R2"]
)

permanova_p = float(
    row["Exact_P"]
)


# ============================================================
# GENUS COLORS
# ============================================================

palette = []

for cmap_name in [
    "tab20",
    "tab20b",
    "tab20c",
]:

    cmap = plt.get_cmap(
        cmap_name
    )

    palette.extend(
        cmap.colors
    )


genus_colors = {
    genus: palette[i]
    for i, genus in enumerate(
        top_genera
    )
}

genus_colors[
    "Other"
] = "#C7C7C7"


# ============================================================
# CREATE FIGURE
# ============================================================

fig = plt.figure(
    figsize=(16, 10.5)
)

gs = fig.add_gridspec(
    2,
    2,
    height_ratios=[
        1.15,
        1.0
    ],
    width_ratios=[
        1.0,
        1.0
    ],
    hspace=0.40,
    wspace=0.28
)


axA = fig.add_subplot(
    gs[0, :]
)

axB = fig.add_subplot(
    gs[1, 0]
)

axC = fig.add_subplot(
    gs[1, 1]
)


fig.suptitle(
    "Taxonomic composition and diversity of poultry faecal microbiomes",
    fontsize=17,
    fontweight="bold",
    y=0.975
)


# ============================================================
# PANEL A
# TOP 30 GENERA STACKED BARS
# ============================================================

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
] * 6


for r in top_rows:

    vals = [
        r["Values"][s]
        for s in samples
    ]

    axA.bar(
        x_positions,
        vals,
        width=0.72,
        bottom=bottom,
        color=genus_colors[
            r["Genus"]
        ],
        edgecolor="white",
        linewidth=0.25,
        label=r["Genus"]
    )

    bottom = [
        a + b
        for a, b in zip(
            bottom,
            vals
        )
    ]


other_vals = [
    other_values[s]
    for s in samples
]

axA.bar(
    x_positions,
    other_vals,
    width=0.72,
    bottom=bottom,
    color=genus_colors["Other"],
    edgecolor="white",
    linewidth=0.25,
    label="Other"
)


axA.set_xlim(
    -0.6,
    6.6
)

axA.set_ylim(
    0,
    108
)

axA.set_yticks(
    [0, 20, 40, 60, 80, 100]
)

axA.set_xticks(
    x_positions
)

axA.set_xticklabels([
    "C1",
    "C2",
    "C3",
    "F1",
    "F2",
    "F3",
])

axA.set_ylabel(
    "Relative abundance (%)"
)

axA.set_title(
    "A   Genus-level microbial community composition",
    loc="left",
    fontweight="bold",
    pad=14
)


# divider between management systems
axA.axvline(
    3,
    color="black",
    linewidth=0.9
)


# system labels
axA.text(
    1,
    103,
    "Commercial",
    ha="center",
    va="center",
    fontweight="bold",
    fontsize=11
)

axA.text(
    5,
    103,
    "Free-range",
    ha="center",
    va="center",
    fontweight="bold",
    fontsize=11
)


# legend
axA.legend(
    title="Top 30 genera",
    bbox_to_anchor=(
        1.01,
        1.0
    ),
    loc="upper left",
    frameon=False,
    ncol=2,
    fontsize=9,
    title_fontsize=10,
    columnspacing=0.9,
    handletextpad=0.45,
    handlelength=1.4
)


# ============================================================
# PANEL B
# SHANNON BOXPLOT + INDIVIDUAL FARMS
# ============================================================

commercial_shannon = [
    alpha[s]
    for s in commercial
]

free_range_shannon = [
    alpha[s]
    for s in free_range
]


bp = axB.boxplot(
    [
        commercial_shannon,
        free_range_shannon
    ],
    positions=[
        1,
        2
    ],
    widths=0.55,
    patch_artist=True,
    showfliers=False,
    medianprops={
        "color": "black",
        "linewidth": 1.5
    },
    whiskerprops={
        "color": "black",
        "linewidth": 1.0
    },
    capprops={
        "color": "black",
        "linewidth": 1.0
    }
)


# Commercial = orange
bp["boxes"][0].set_facecolor(
    COMMERCIAL_COLOR
)
bp["boxes"][0].set_alpha(
    0.25
)
bp["boxes"][0].set_edgecolor(
    COMMERCIAL_COLOR
)


# Free-range = blue
bp["boxes"][1].set_facecolor(
    FREE_RANGE_COLOR
)
bp["boxes"][1].set_alpha(
    0.25
)
bp["boxes"][1].set_edgecolor(
    FREE_RANGE_COLOR
)


jitter = [
    -0.08,
    0.00,
    0.08
]


# commercial points = squares
for offset, s in zip(
    jitter,
    commercial
):

    x = 1 + offset
    y = alpha[s]

    axB.scatter(
        x,
        y,
        s=75,
        marker="s",
        color=COMMERCIAL_COLOR,
        edgecolor="black",
        linewidth=0.5,
        zorder=4
    )

    axB.annotate(
        short_label[s],
        (x, y),
        xytext=(6, 5),
        textcoords="offset points",
        fontsize=10
    )


# free-range points = circles
for offset, s in zip(
    jitter,
    free_range
):

    x = 2 + offset
    y = alpha[s]

    axB.scatter(
        x,
        y,
        s=75,
        marker="o",
        color=FREE_RANGE_COLOR,
        edgecolor="black",
        linewidth=0.5,
        zorder=4
    )

    axB.annotate(
        short_label[s],
        (x, y),
        xytext=(6, 5),
        textcoords="offset points",
        fontsize=10
    )


axB.set_xticks([
    1,
    2
])

axB.set_xticklabels([
    "Commercial",
    "Free-range"
])

axB.set_ylabel(
    "Shannon diversity index"
)

axB.set_title(
    "B   Species-level alpha diversity",
    loc="left",
    fontweight="bold"
)


# exact-P bracket
max_shannon = max(
    commercial_shannon
    +
    free_range_shannon
)

bracket_y = (
    max_shannon
    +
    0.38
)

bracket_h = 0.12


axB.plot(
    [
        1,
        1,
        2,
        2
    ],
    [
        bracket_y,
        bracket_y + bracket_h,
        bracket_y + bracket_h,
        bracket_y
    ],
    color="black",
    linewidth=1.0
)


axB.text(
    1.5,
    bracket_y + bracket_h + 0.05,
    f"Exact P = {shannon_p:.2f}",
    ha="center",
    va="bottom",
    fontsize=11
)


axB.set_ylim(
    min(
        commercial_shannon
        +
        free_range_shannon
    ) - 0.25,
    max_shannon + 0.85
)


# ============================================================
# PANEL C
# BRAY-CURTIS PCoA + CONVEX HULLS
# ============================================================

axC.axhline(
    0,
    color="grey",
    linewidth=0.7,
    alpha=0.7
)

axC.axvline(
    0,
    color="grey",
    linewidth=0.7,
    alpha=0.7
)


def draw_hull(sample_list, color):

    points = [
        (
            pcoa[s]["x"],
            pcoa[s]["y"]
        )
        for s in sample_list
    ]

    hull = convex_hull(
        points
    )

    if len(hull) >= 3:

        polygon = Polygon(
            hull,
            closed=True,
            facecolor=color,
            edgecolor="none",
            alpha=0.12,
            zorder=1
        )

        axC.add_patch(
            polygon
        )

        hull_closed = (
            hull
            +
            [hull[0]]
        )

        axC.plot(
            [
                p[0]
                for p in hull_closed
            ],
            [
                p[1]
                for p in hull_closed
            ],
            linestyle="--",
            linewidth=1.2,
            color=color,
            alpha=0.9,
            zorder=2
        )


draw_hull(
    commercial,
    COMMERCIAL_COLOR
)

draw_hull(
    free_range,
    FREE_RANGE_COLOR
)


# Commercial points = orange squares
for s in commercial:

    x = pcoa[s]["x"]
    y = pcoa[s]["y"]

    axC.scatter(
        x,
        y,
        s=75,
        marker="s",
        color=COMMERCIAL_COLOR,
        edgecolor="black",
        linewidth=0.5,
        zorder=4
    )

    axC.annotate(
        short_label[s],
        (x, y),
        xytext=(6, 5),
        textcoords="offset points",
        fontsize=10
    )


# Free-range points = blue circles
for s in free_range:

    x = pcoa[s]["x"]
    y = pcoa[s]["y"]

    axC.scatter(
        x,
        y,
        s=75,
        marker="o",
        color=FREE_RANGE_COLOR,
        edgecolor="black",
        linewidth=0.5,
        zorder=4
    )

    axC.annotate(
        short_label[s],
        (x, y),
        xytext=(6, 5),
        textcoords="offset points",
        fontsize=10
    )


axC.set_xlabel(
    f"PCoA1 ({pc1_variance:.1f}% variation)"
)

axC.set_ylabel(
    f"PCoA2 ({pc2_variance:.1f}% variation)"
)

axC.set_title(
    "C   Species-level Bray-Curtis community structure",
    loc="left",
    fontweight="bold"
)


# PERMANOVA annotation
axC.text(
    0.03,
    0.97,
    (
        "PERMANOVA\n"
        f"Pseudo-F = {pseudo_f:.3f}\n"
        f"R² = {r2:.3f}\n"
        f"Exact P = {permanova_p:.3f}"
    ),
    transform=axC.transAxes,
    ha="left",
    va="top",
    fontsize=10
)


legend_handles = [
    Line2D(
        [0],
        [0],
        marker="s",
        linestyle="None",
        markerfacecolor=COMMERCIAL_COLOR,
        markeredgecolor="black",
        markersize=8,
        label="Commercial"
    ),
    Line2D(
        [0],
        [0],
        marker="o",
        linestyle="None",
        markerfacecolor=FREE_RANGE_COLOR,
        markeredgecolor="black",
        markersize=8,
        label="Free-range"
    ),
]


axC.legend(
    handles=legend_handles,
    title="Management system",
    frameon=False,
    loc="lower right",
    fontsize=9,
    title_fontsize=10
)


# ============================================================
# SHORT FOOTER ONLY
# ============================================================

fig.text(
    0.5,
    0.025,
    "C1–C3: commercial farms; F1–F3: free-range farms.",
    ha="center",
    fontsize=10
)


# ============================================================
# MANUAL LAYOUT
# Avoid tight_layout warning
# ============================================================

fig.subplots_adjust(
    left=0.07,
    right=0.82,
    top=0.90,
    bottom=0.10
)


# ============================================================
# SAVE
# ============================================================

png_file = (
    OUTDIR /
    "Figure1_taxonomic_composition_diversity_FINAL.png"
)

pdf_file = (
    OUTDIR /
    "Figure1_taxonomic_composition_diversity_FINAL.pdf"
)


fig.savefig(
    png_file,
    dpi=600,
    bbox_inches="tight"
)

fig.savefig(
    pdf_file,
    bbox_inches="tight"
)

plt.close(fig)


# ============================================================
# CONSOLE SUMMARY
# ============================================================

print(
    "===== FINAL FIGURE 1 COMPLETE ====="
)

print()

print(
    "Top 30 genera:"
)

for i, r in enumerate(
    top_rows,
    start=1
):

    print(
        f"{i:2d}. "
        f"{r['Genus']:<20s} "
        f"mean={r['Mean']:.4f}%"
    )


print()

print(
    f"Shannon exact P = "
    f"{shannon_p:.3f}"
)

print(
    "PERMANOVA: "
    f"Pseudo-F={pseudo_f:.4f} "
    f"R2={r2:.4f} "
    f"Exact_P={permanova_p:.3f}"
)

print()

print(
    "Files:"
)

print(
    png_file
)

print(
    pdf_file
)

print(
    source_file
)
