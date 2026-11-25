#!/usr/bin/env python3

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path

BASE = Path("/data/poultry_metagenome")

INFILE = BASE / "results/taxonomy/metaphlan/diversity/species_relative_abundance_normalized.tsv"
OUTDIR = BASE / "results/taxonomy/metaphlan/figures"
OUTDIR.mkdir(parents=True, exist_ok=True)

samples = [
    "GHJTF01A", "GHJTF02A", "GHJTF03A",
    "GHJTC01A", "GHJTC02A", "GHJTC03A"
]

df = pd.read_csv(INFILE, sep="\t", index_col=0)
df = df[samples].copy()

# Extract species names from MetaPhlAn clade names
df["Species"] = (
    df.index.to_series()
    .str.split("|").str[-1]
    .str.replace("^s__", "", regex=True)
    .values
)

# Mean abundance across samples
df["Mean"] = df[samples].mean(axis=1)

# Select top 50 species
top = df.sort_values("Mean", ascending=False).head(50).copy()
top_species = top["Species"].tolist()

# Build plotting table
plot_df = top.set_index("Species")[samples].T
plot_df["Other classified species"] = (100.0 - plot_df.sum(axis=1)).clip(lower=0)

# Save plotted data
plot_df.to_csv(
    OUTDIR / "Figure_top50_species_stackedbar_data.tsv",
    sep="\t"
)

# Large combined palette
cmap1 = list(plt.get_cmap("tab20").colors)
cmap2 = list(plt.get_cmap("tab20b").colors)
cmap3 = list(plt.get_cmap("tab20c").colors)
all_colors = cmap1 + cmap2 + cmap3

species_colors = all_colors[:50]
other_color = (0.80, 0.80, 0.80, 1.0)

fig, ax = plt.subplots(figsize=(18, 9))

x = np.arange(len(samples))
bottom = np.zeros(len(samples))

for i, species in enumerate(top_species):
    values = plot_df[species].values
    ax.bar(
        x,
        values,
        bottom=bottom,
        width=0.72,
        color=species_colors[i],
        edgecolor="white",
        linewidth=0.2,
        label=species.replace("_", " ")
    )
    bottom += values

# Plot remainder
values = plot_df["Other classified species"].values
ax.bar(
    x,
    values,
    bottom=bottom,
    width=0.72,
    color=other_color,
    edgecolor="white",
    linewidth=0.2,
    label="Other classified species"
)

ax.set_xticks(x)
ax.set_xticklabels(samples, rotation=45, ha="right")
ax.set_ylabel("Relative abundance of classified species (%)", fontsize=12)
ax.set_ylim(0, 100)

# Group separator
ax.axvline(2.5, linestyle="--", linewidth=1, color="grey")

# Group labels
ax.text(1, 102, "Free-range", ha="center", va="bottom", fontweight="bold", fontsize=13, clip_on=False)
ax.text(4, 102, "Commercial", ha="center", va="bottom", fontweight="bold", fontsize=13, clip_on=False)

# Legend
leg = ax.legend(
    title="Species",
    bbox_to_anchor=(1.02, 1),
    loc="upper left",
    frameon=False,
    fontsize=8,
    title_fontsize=10,
    ncol=2
)

for text in leg.get_texts():
    if text.get_text() != "Other classified species":
        text.set_fontstyle("italic")

ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)

fig.tight_layout()

fig.savefig(
    OUTDIR / "Figure_top50_species_stackedbar_PUBLICATION.png",
    dpi=600,
    bbox_inches="tight"
)
fig.savefig(
    OUTDIR / "Figure_top50_species_stackedbar_PUBLICATION.pdf",
    bbox_inches="tight"
)

plt.close(fig)

print("Top-50 species stacked bar figure generated.")
print()
print("Top 50 species included:")
for i, s in enumerate(top_species, 1):
    print(f"{i:2d}. {s.replace('_', ' ')}")
