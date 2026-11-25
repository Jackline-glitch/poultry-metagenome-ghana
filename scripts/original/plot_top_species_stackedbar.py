#!/usr/bin/env python3

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path

BASE = Path("/data/poultry_metagenome")

INFILE = (
    BASE /
    "results/taxonomy/metaphlan/diversity/"
    "species_relative_abundance_normalized.tsv"
)

OUTDIR = (
    BASE /
    "results/taxonomy/metaphlan/figures"
)

OUTDIR.mkdir(parents=True, exist_ok=True)

samples = [
    "GHJTF01A",
    "GHJTF02A",
    "GHJTF03A",
    "GHJTC01A",
    "GHJTC02A",
    "GHJTC03A"
]

group_labels = [
    "Free-range",
    "Free-range",
    "Free-range",
    "Commercial",
    "Commercial",
    "Commercial"
]

# ------------------------------------------------------------
# Read normalized species table
# ------------------------------------------------------------

df = pd.read_csv(
    INFILE,
    sep="\t",
    index_col=0
)

df = df[samples].copy()

# Extract species name from full MetaPhlAn lineage
species_names = (
    df.index
    .to_series()
    .str.split("|")
    .str[-1]
    .str.replace("^s__", "", regex=True)
)

df["Species"] = species_names.values

# ------------------------------------------------------------
# Select named taxa for the main figure
# ------------------------------------------------------------

# Exclude unnamed SGB/GGB-only labels from individual legend entries.
# They are retained quantitatively in "Other classified species".
named = df[
    ~df["Species"].str.match(
        r"^(GGB|SGB)",
        na=False
    )
].copy()

# Mean abundance across all six farm composites
named["Mean"] = named[samples].mean(axis=1)

top12 = (
    named
    .sort_values("Mean", ascending=False)
    .head(12)
)

top_species = top12["Species"].tolist()

# ------------------------------------------------------------
# Build plotting matrix
# ------------------------------------------------------------

plot_df = (
    top12
    .set_index("Species")[samples]
    .T
)

# Calculate everything not shown individually as "Other"
top_sum = plot_df.sum(axis=1)

plot_df["Other classified species"] = 100.0 - top_sum

# Ensure no floating-point negatives
plot_df["Other classified species"] = (
    plot_df["Other classified species"]
    .clip(lower=0)
)

# Save underlying figure data
plot_df.to_csv(
    OUTDIR / "Figure_top_species_stackedbar_data.tsv",
    sep="\t"
)

# ------------------------------------------------------------
# Plot
# ------------------------------------------------------------

fig, ax = plt.subplots(
    figsize=(11, 6.5)
)

x = np.arange(len(samples))

bottom = np.zeros(len(samples))

for species in top_species:

    values = plot_df[species].values

    ax.bar(
        x,
        values,
        bottom=bottom,
        width=0.72,
        label=species.replace("_", " ")
    )

    bottom += values

# Other category
values = plot_df["Other classified species"].values

ax.bar(
    x,
    values,
    bottom=bottom,
    width=0.72,
    label="Other classified species"
)

# ------------------------------------------------------------
# Sample and management labels
# ------------------------------------------------------------

ax.set_xticks(x)

ax.set_xticklabels(
    samples,
    rotation=45,
    ha="right"
)

ax.set_ylabel(
    "Relative abundance of classified species (%)"
)

ax.set_ylim(0, 100)

# Divider between management systems
ax.axvline(
    2.5,
    linestyle="--",
    linewidth=1
)

# Group labels above plot
ax.text(
    1,
    102,
    "Free-range",
    ha="center",
    va="bottom",
    fontweight="bold",
    clip_on=False
)

ax.text(
    4,
    102,
    "Commercial",
    ha="center",
    va="bottom",
    fontweight="bold",
    clip_on=False
)

# ------------------------------------------------------------
# Legend and appearance
# ------------------------------------------------------------

ax.legend(
    title="Species",
    bbox_to_anchor=(1.02, 1),
    loc="upper left",
    frameon=False,
    fontsize=8
)

ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)

fig.tight_layout()

# ------------------------------------------------------------
# Save
# ------------------------------------------------------------

fig.savefig(
    OUTDIR /
    "Figure_top_species_stackedbar_PUBLICATION.pdf",
    bbox_inches="tight"
)

fig.savefig(
    OUTDIR /
    "Figure_top_species_stackedbar_PUBLICATION.png",
    dpi=600,
    bbox_inches="tight"
)

plt.close(fig)

print("Top-species stacked bar plot generated successfully.")
print()
print("Species displayed:")
for i, sp in enumerate(top_species, 1):
    print(f"{i:2d}. {sp.replace('_', ' ')}")
