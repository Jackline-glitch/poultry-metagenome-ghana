#!/usr/bin/env python3

import csv
import itertools
import statistics
from pathlib import Path

import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.lines import Line2D

ROOT = Path("results/final_thesis")

SRC = ROOT / "source_data/taxonomy"
OUTDIR = ROOT / "figures"
OUTDIR.mkdir(parents=True, exist_ok=True)

samples = [
    "GHJTC01A",
    "GHJTC02A",
    "GHJTC03A",
    "GHJTF01A",
    "GHJTF02A",
    "GHJTF03A",
]

short_labels = [
    "C1", "C2", "C3",
    "F1", "F2", "F3",
]

commercial = samples[:3]
free_range = samples[3:]

TOP_N = 30

# ============================================================
# General figure formatting
# ============================================================

mpl.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 12,
    "axes.labelsize": 11,
    "xtick.labelsize": 10,
    "ytick.labelsize": 10,
    "legend.fontsize": 8,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})


# ============================================================
# 1. GENUS-LEVEL DATA
# ============================================================

genus_file = SRC / "metaphlan_genus.tsv"

genus_rows = []

with open(genus_file, newline="") as f:

    reader = csv.DictReader(
        f,
        delimiter="\t"
    )

    for r in reader:

        genus = (
            r["clade_name"]
            .split("|")[-1]
            .replace("g__", "")
        )

        vals = {
            s: float(r[s])
            for s in samples
        }

        mean_abundance = statistics.mean(
            vals.values()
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

top_genera = genus_rows[:TOP_N]

stack_data = {}

for r in top_genera:

    stack_data[
        r["Genus"]
    ] = [
        r["Values"][s]
        for s in samples
    ]


# ------------------------------------------------------------
# Remaining genera = Other
# ------------------------------------------------------------

other = []

for s in samples:

    top_sum = sum(
        r["Values"][s]
        for r in top_genera
    )

    other.append(
        max(0.0, 100.0 - top_sum)
    )

stack_data["Other"] = other


# ------------------------------------------------------------
# Freeze exact Figure 1 composition data
# ------------------------------------------------------------

plot_data_file = (
    SRC /
    "Figure1_top30_genera_plus_other.tsv"
)

with open(
    plot_data_file,
    "w",
    newline=""
) as f:

    writer = csv.writer(
        f,
        delimiter="\t"
    )

    writer.writerow(
        ["Genus", *samples]
    )

    for genus, vals in stack_data.items():

        writer.writerow([
            genus,
            *[
                f"{x:.8f}"
                for x in vals
            ]
        ])


# ============================================================
# 2. ALPHA DIVERSITY
# ============================================================

alpha_file = (
    SRC /
    "alpha_diversity_species.tsv"
)

alpha = {}

with open(alpha_file, newline="") as f:

    reader = csv.DictReader(
        f,
        delimiter="\t"
    )

    for r in reader:

        alpha[
            r["SampleID"]
        ] = r


shannon = {
    s: float(
        alpha[s]["Shannon"]
    )
    for s in samples
}


def exact_two_group_p(vals):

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

    for comb in itertools.combinations(
        samples,
        3
    ):

        group_a = set(comb)

        x = [
            vals[s]
            for s in samples
            if s in group_a
        ]

        y = [
            vals[s]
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


shannon_p = exact_two_group_p(
    shannon
)


# ============================================================
# 3. PCoA
# ============================================================

pcoa_file = (
    SRC /
    "bray_curtis_pcoa_species.tsv"
)

pcoa = {}

with open(pcoa_file, newline="") as f:

    reader = csv.DictReader(
        f,
        delimiter="\t"
    )

    for r in reader:

        pcoa[
            r["SampleID"]
        ] = r


first = pcoa[samples[0]]

pc1_var = float(
    first["PCoA1_variance_percent"]
)

pc2_var = float(
    first["PCoA2_variance_percent"]
)


# ============================================================
# 4. PERMANOVA
# ============================================================

permanova_file = (
    SRC /
    "exact_permanova_species.tsv"
)

with open(permanova_file, newline="") as f:

    permanova = next(
        csv.DictReader(
            f,
            delimiter="\t"
        )
    )

pseudo_f = float(
    permanova["Observed_Pseudo_F"]
)

r2 = float(
    permanova["R2"]
)

permanova_p = float(
    permanova["Exact_P"]
)


# ============================================================
# FIGURE LAYOUT
# ============================================================

fig = plt.figure(
    figsize=(16, 12)
)

gs = fig.add_gridspec(
    2,
    2,
    height_ratios=[
        1.45,
        1.0
    ],
    width_ratios=[
        0.9,
        1.15
    ],
    hspace=0.48,
    wspace=0.32
)


# ============================================================
# PANEL A — TOP 30 GENERA STACKED BAR
# ============================================================

axA = fig.add_subplot(
    gs[0, :]
)

bottom = [
    0.0
] * len(samples)


# Build 30+ distinguishable plotting colours
palette = []

for cmap_name in [
    "tab20",
    "tab20b"
]:
    cmap = plt.get_cmap(
        cmap_name
    )

    for i in range(cmap.N):
        palette.append(
            cmap(i)
        )

# Last category = Other
palette = palette[:TOP_N] + [
    (0.82, 0.82, 0.82, 1.0)
]


for i, (genus, vals) in enumerate(
    stack_data.items()
):

    axA.bar(
        range(len(samples)),
        vals,
        bottom=bottom,
        width=0.72,
        label=genus,
        color=palette[i],
        edgecolor="none"
    )

    bottom = [
        a + b
        for a, b in zip(
            bottom,
            vals
        )
    ]


# Divider between systems
axA.axvline(
    2.5,
    linewidth=1.3,
    color="black"
)

axA.set_xticks(
    range(len(samples))
)

axA.set_xticklabels(
    short_labels
)

# Extra space above 100% for system labels
axA.set_ylim(
    0,
    108
)

axA.set_yticks(
    [0, 20, 40, 60, 80, 100]
)

axA.set_ylabel(
    "Relative abundance (%)"
)

axA.set_title(
    "A   Genus-level microbial community composition",
    loc="left",
    fontweight="bold",
    pad=24
)


# Production-system labels in dedicated space
axA.text(
    1.0,
    102.5,
    "Commercial",
    ha="center",
    va="center",
    fontsize=11,
    fontweight="bold"
)

axA.text(
    4.0,
    102.5,
    "Free-range",
    ha="center",
    va="center",
    fontsize=11,
    fontweight="bold"
)


axA.legend(
    title="Top 30 genera",
    bbox_to_anchor=(
        1.01,
        1.0
    ),
    loc="upper left",
    frameon=False,
    ncol=2,
    fontsize=8,
    title_fontsize=9,
    columnspacing=1.0,
    handletextpad=0.5
)


# ============================================================
# PANEL B — SHANNON DIVERSITY DOT PLOT
# ============================================================

axB = fig.add_subplot(
    gs[1, 0]
)

commercial_color = "#2878B5"
free_range_color = "#F28E2B"

c_vals = [
    shannon[s]
    for s in commercial
]

f_vals = [
    shannon[s]
    for s in free_range
]


# Small horizontal offsets so all farms remain visible
c_x = [
    0.92,
    1.00,
    1.08
]

f_x = [
    1.92,
    2.00,
    2.08
]


axB.scatter(
    c_x,
    c_vals,
    marker="o",
    s=95,
    color=commercial_color,
    edgecolor="black",
    linewidth=0.4,
    zorder=3
)

axB.scatter(
    f_x,
    f_vals,
    marker="^",
    s=110,
    color=free_range_color,
    edgecolor="black",
    linewidth=0.4,
    zorder=3
)


# Group means
axB.hlines(
    statistics.mean(c_vals),
    0.76,
    1.24,
    linewidth=2.5,
    color=commercial_color,
    zorder=2
)

axB.hlines(
    statistics.mean(f_vals),
    1.76,
    2.24,
    linewidth=2.5,
    color=free_range_color,
    zorder=2
)


# Sample labels
for x, y, label in zip(
    c_x,
    c_vals,
    ["C1", "C2", "C3"]
):

    axB.annotate(
        label,
        (x, y),
        xytext=(5, 5),
        textcoords="offset points",
        fontsize=9
    )


for x, y, label in zip(
    f_x,
    f_vals,
    ["F1", "F2", "F3"]
):

    axB.annotate(
        label,
        (x, y),
        xytext=(5, 5),
        textcoords="offset points",
        fontsize=9
    )


axB.set_xticks(
    [1, 2]
)

axB.set_xticklabels([
    "Commercial",
    "Free-range"
])

axB.set_xlim(
    0.55,
    2.45
)

axB.set_ylabel(
    "Shannon diversity index"
)

axB.set_title(
    "B   Species-level alpha diversity",
    loc="left",
    fontweight="bold"
)

axB.text(
    0.04,
    0.95,
    f"Exact P = {shannon_p:.2f}",
    transform=axB.transAxes,
    ha="left",
    va="top",
    fontsize=10
)

axB.spines[
    "top"
].set_visible(False)

axB.spines[
    "right"
].set_visible(False)


# ============================================================
# PANEL C — BRAY–CURTIS PCoA
# ============================================================

axC = fig.add_subplot(
    gs[1, 1]
)


for s, label in zip(
    commercial,
    ["C1", "C2", "C3"]
):

    x = float(
        pcoa[s]["PCoA1"]
    )

    y = float(
        pcoa[s]["PCoA2"]
    )

    axC.scatter(
        x,
        y,
        marker="o",
        s=105,
        color=commercial_color,
        edgecolor="black",
        linewidth=0.4,
        zorder=3
    )

    axC.annotate(
        label,
        (x, y),
        xytext=(6, 5),
        textcoords="offset points",
        fontsize=10
    )


for s, label in zip(
    free_range,
    ["F1", "F2", "F3"]
):

    x = float(
        pcoa[s]["PCoA1"]
    )

    y = float(
        pcoa[s]["PCoA2"]
    )

    axC.scatter(
        x,
        y,
        marker="^",
        s=120,
        color=free_range_color,
        edgecolor="black",
        linewidth=0.4,
        zorder=3
    )

    axC.annotate(
        label,
        (x, y),
        xytext=(6, 5),
        textcoords="offset points",
        fontsize=10
    )


# Zero reference lines
axC.axhline(
    0,
    linewidth=0.7,
    color="grey",
    zorder=1
)

axC.axvline(
    0,
    linewidth=0.7,
    color="grey",
    zorder=1
)


axC.set_xlabel(
    f"PCoA1 ({pc1_var:.1f}%)"
)

axC.set_ylabel(
    f"PCoA2 ({pc2_var:.1f}%)"
)

axC.set_title(
    "C   Species-level Bray–Curtis community structure",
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
        marker="o",
        linestyle="None",
        markerfacecolor=commercial_color,
        markeredgecolor="black",
        markersize=8,
        label="Commercial"
    ),
    Line2D(
        [0],
        [0],
        marker="^",
        linestyle="None",
        markerfacecolor=free_range_color,
        markeredgecolor="black",
        markersize=9,
        label="Free-range"
    ),
]

axC.legend(
    handles=legend_handles,
    frameon=False,
    loc="lower right"
)


# ============================================================
# OVERALL FIGURE
# ============================================================

fig.suptitle(
    "Taxonomic composition and diversity of poultry faecal microbiomes",
    fontsize=16,
    fontweight="bold",
    y=0.985
)

fig.text(
    0.5,
    0.018,
    (
        "C1–C3: commercial farms; F1–F3: free-range farms. "
        "Each point or bar represents one farm-level composite metagenome."
    ),
    ha="center",
    fontsize=10
)


# ============================================================
# SAVE
# ============================================================

png = (
    OUTDIR /
    "Figure1_taxonomic_composition_diversity.png"
)

pdf = (
    OUTDIR /
    "Figure1_taxonomic_composition_diversity.pdf"
)

fig.savefig(
    png,
    dpi=600,
    bbox_inches="tight"
)

fig.savefig(
    pdf,
    bbox_inches="tight"
)

plt.close(fig)


# ============================================================
# CONSOLE SUMMARY
# ============================================================

print(
    "===== FIGURE 1 REVISED COMPLETE ====="
)

print()
print(
    "Top 30 genera:"
)

for i, r in enumerate(
    top_genera,
    start=1
):

    print(
        f"{i:2d}. "
        f"{r['Genus']:<22s} "
        f"mean={r['Mean']:.4f}%"
    )


print()
print(
    f"Shannon exact P = {shannon_p:.3f}"
)

print(
    "PERMANOVA:",
    f"Pseudo-F={pseudo_f:.4f}",
    f"R2={r2:.4f}",
    f"Exact_P={permanova_p:.3f}"
)

print()
print("Files:")
print(png)
print(pdf)
print(plot_data_file)
