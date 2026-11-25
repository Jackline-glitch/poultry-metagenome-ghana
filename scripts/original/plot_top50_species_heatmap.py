#!/usr/bin/env python3

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from pathlib import Path

# ============================================================
# PATHS
# ============================================================

BASE = Path("/data/poultry_metagenome")

INFILE = (
    BASE
    / "results"
    / "taxonomy"
    / "metaphlan"
    / "diversity"
    / "species_relative_abundance_normalized.tsv"
)

OUTDIR = (
    BASE
    / "results"
    / "taxonomy"
    / "metaphlan"
    / "figures"
)

OUTDIR.mkdir(
    parents=True,
    exist_ok=True
)

# ============================================================
# SAMPLE ORDER
# ============================================================

samples = [
    "GHJTF01A",
    "GHJTF02A",
    "GHJTF03A",
    "GHJTC01A",
    "GHJTC02A",
    "GHJTC03A"
]

free_range_samples = [
    "GHJTF01A",
    "GHJTF02A",
    "GHJTF03A"
]

commercial_samples = [
    "GHJTC01A",
    "GHJTC02A",
    "GHJTC03A"
]

# Management-system colours
free_color = "#2C7FB8"
commercial_color = "#F28E2B"

# ============================================================
# READ NORMALIZED METAPHLAN SPECIES TABLE
# ============================================================

df = pd.read_csv(
    INFILE,
    sep="\t",
    index_col=0
)

# Keep only the six samples in the desired order
df = df[samples].copy()

# ============================================================
# EXTRACT TERMINAL SPECIES / SGB NAME
# ============================================================

species_names = (
    df.index
    .to_series()
    .str.split("|")
    .str[-1]
    .str.replace(
        "^s__",
        "",
        regex=True
    )
)

df["Species"] = species_names.values

# ============================================================
# SELECT TOP 50 TAXA
# ============================================================

# Mean normalized abundance across all six farm composites
df["Mean_abundance"] = (
    df[samples]
    .mean(axis=1)
)

top50 = (
    df
    .sort_values(
        "Mean_abundance",
        ascending=False
    )
    .head(50)
    .copy()
)

# ============================================================
# SAVE ORIGINAL ABUNDANCES USED FOR FIGURE
# ============================================================

raw_output = (
    OUTDIR
    / "Figure_top50_species_heatmap_raw_abundance.tsv"
)

top50[
    ["Species"]
    + samples
    + ["Mean_abundance"]
].to_csv(
    raw_output,
    sep="\t",
    index=False
)

# ============================================================
# LOG10 TRANSFORMATION
# ============================================================

X = top50[
    samples
].astype(float)

# Small pseudocount because some taxa have zero abundance
pseudocount = 0.001

logX = np.log10(
    X + pseudocount
)

# ============================================================
# ROW-WISE Z-SCORE
# ============================================================

row_mean = logX.mean(
    axis=1
)

row_sd = logX.std(
    axis=1,
    ddof=0
)

# Prevent division-by-zero for taxa with identical abundance
row_sd = row_sd.replace(
    0,
    1
)

Z = (
    logX
    .sub(
        row_mean,
        axis=0
    )
    .div(
        row_sd,
        axis=0
    )
)

# Clip extremes only for visualization
Z_plot = Z.clip(
    lower=-2,
    upper=2
)

# ============================================================
# SAVE Z-SCORE MATRIX
# ============================================================

zscore_output = (
    OUTDIR
    / "Figure_top50_species_heatmap_zscores.tsv"
)

Zsave = Z.copy()

Zsave.insert(
    0,
    "Species",
    top50["Species"].values
)

Zsave.to_csv(
    zscore_output,
    sep="\t",
    index=False
)

# ============================================================
# PREPARE DISPLAY LABELS
# ============================================================

labels = []

italic_flags = []

for name in top50["Species"]:

    # --------------------------------------------------------
    # Database identifiers / unnamed taxa
    # Preserve underscores exactly
    # --------------------------------------------------------

    if (
        name.startswith("GGB")
        or name.startswith("SGB")
        or "_SGB" in name
        or "_GGB" in name
    ):

        labels.append(
            name
        )

        italic_flags.append(
            False
        )

    # --------------------------------------------------------
    # "sp." designations
    # Convert for readability but do not italicize entire label
    # --------------------------------------------------------

    elif "_sp_" in name:

        display = (
            name
            .replace(
                "_sp_",
                " sp. "
            )
            .replace(
                "_",
                " "
            )
        )

        labels.append(
            display
        )

        italic_flags.append(
            False
        )

    # --------------------------------------------------------
    # Conventional named species
    # Replace underscores with spaces and italicize
    # --------------------------------------------------------

    else:

        display = name.replace(
            "_",
            " "
        )

        labels.append(
            display
        )

        italic_flags.append(
            True
        )

# ============================================================
# FIGURE SETUP
# ============================================================

fig = plt.figure(
    figsize=(11.5, 14)
)

# Main heatmap axis
ax = fig.add_axes([
    0.07,   # left
    0.10,   # bottom
    0.55,   # width
    0.82    # height
])

# ============================================================
# DRAW HEATMAP
# ============================================================

im = ax.imshow(
    Z_plot.values,
    aspect="auto",
    cmap="coolwarm",
    vmin=-2,
    vmax=2,
    interpolation="nearest"
)

# ============================================================
# X-AXIS: SAMPLE LABELS
# ============================================================

ax.set_xticks(
    np.arange(
        len(samples)
    )
)

ax.set_xticklabels(
    samples,
    rotation=45,
    ha="right",
    fontsize=10
)

# ============================================================
# Y-AXIS: SPECIES LABELS
# ============================================================

ax.set_yticks(
    np.arange(
        len(labels)
    )
)

ax.set_yticklabels(
    labels,
    fontsize=9.2
)

# Put species names on right
ax.yaxis.tick_right()

ax.tick_params(
    axis="y",
    length=0,
    pad=8
)

# ============================================================
# ITALICIZE ONLY CONVENTIONAL SPECIES NAMES
# ============================================================

for tick, should_italicize in zip(
    ax.get_yticklabels(),
    italic_flags
):

    if should_italicize:

        tick.set_fontstyle(
            "italic"
        )

    else:

        tick.set_fontstyle(
            "normal"
        )

# ============================================================
# CELL BORDERS
# ============================================================

ax.set_xticks(
    np.arange(
        -0.5,
        len(samples),
        1
    ),
    minor=True
)

ax.set_yticks(
    np.arange(
        -0.5,
        len(top50),
        1
    ),
    minor=True
)

ax.grid(
    which="minor",
    color="white",
    linewidth=0.35
)

ax.tick_params(
    which="minor",
    bottom=False,
    left=False
)

# ============================================================
# MANAGEMENT-SYSTEM DIVIDER
# ============================================================

ax.axvline(
    2.5,
    color="black",
    linestyle="--",
    linewidth=0.9
)

# ============================================================
# TOP MANAGEMENT ANNOTATION BAR
# ============================================================

barax = fig.add_axes([
    0.07,
    0.925,
    0.55,
    0.022
])

barax.set_xlim(
    -0.5,
    5.5
)

barax.set_ylim(
    0,
    1
)

# Free-range annotation blocks
for i in range(3):

    barax.add_patch(
        Rectangle(
            (i - 0.5, 0),
            1,
            1,
            facecolor=free_color,
            edgecolor="white",
            linewidth=1
        )
    )

# Commercial annotation blocks
for i in range(
    3,
    6
):

    barax.add_patch(
        Rectangle(
            (i - 0.5, 0),
            1,
            1,
            facecolor=commercial_color,
            edgecolor="white",
            linewidth=1
        )
    )

# Divider on annotation bar
barax.axvline(
    2.5,
    color="black",
    linestyle="--",
    linewidth=0.9
)

barax.axis(
    "off"
)

# ============================================================
# MANAGEMENT HEADINGS
# ============================================================

fig.text(
    0.205,
    0.958,
    "Free-range",
    ha="center",
    va="center",
    fontsize=13,
    fontweight="bold"
)

fig.text(
    0.485,
    0.958,
    "Commercial",
    ha="center",
    va="center",
    fontsize=13,
    fontweight="bold"
)

# ============================================================
# COLOR BAR
# ============================================================

cax = fig.add_axes([
    0.885,
    0.55,
    0.027,
    0.25
])

cbar = fig.colorbar(
    im,
    cax=cax
)

cbar.set_ticks([
    -2,
    -1,
    0,
    1,
    2
])

cbar.ax.tick_params(
    labelsize=9
)

cbar.set_label(
    r"Row z-score of $\log_{10}$ relative abundance",
    rotation=90,
    labelpad=14,
    fontsize=11
)

# ============================================================
# FIGURE FOOTNOTE
# ============================================================

fig.text(
    0.50,
    0.030,
    (
        "Top 50 taxa selected from MetaPhlAn species-level profiles; "
        "values displayed as row z-scores of "
        r"$\log_{10}$ relative abundance."
    ),
    ha="center",
    va="center",
    fontsize=8.8
)

# ============================================================
# OUTPUT FILES
# ============================================================

png_output = (
    OUTDIR
    / "Figure_top50_species_heatmap_PUBLICATION_FINAL.png"
)

pdf_output = (
    OUTDIR
    / "Figure_top50_species_heatmap_PUBLICATION_FINAL.pdf"
)

fig.savefig(
    png_output,
    dpi=600,
    bbox_inches="tight"
)

fig.savefig(
    pdf_output,
    bbox_inches="tight"
)

plt.close(fig)

# ============================================================
# TERMINAL SUMMARY
# ============================================================

print()
print("=" * 70)
print("TOP-50 SPECIES HEATMAP COMPLETED")
print("=" * 70)

print()
print("PNG:")
print(png_output)

print()
print("PDF:")
print(pdf_output)

print()
print("Raw abundance data:")
print(raw_output)

print()
print("Z-score matrix:")
print(zscore_output)

print()
print("=" * 70)
print("TOP 50 TAXA PLOTTED")
print("=" * 70)
print()

for i, species in enumerate(
    top50["Species"],
    1
):

    if (
        species.startswith("GGB")
        or species.startswith("SGB")
        or "_SGB" in species
        or "_GGB" in species
    ):

        display = species

    elif "_sp_" in species:

        display = (
            species
            .replace(
                "_sp_",
                " sp. "
            )
            .replace(
                "_",
                " "
            )
        )

    else:

        display = species.replace(
            "_",
            " "
        )

    print(
        f"{i:2d}. {display}"
    )

print()
print("=" * 70)
print("DONE")
print("=" * 70)
