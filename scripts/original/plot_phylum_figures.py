#!/usr/bin/env python3

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from pathlib import Path

BASE = Path("/data/poultry_metagenome")
INFILE = BASE / "results/taxonomy/metaphlan/rank_tables/metaphlan_phylum.tsv"
OUTDIR = BASE / "results/taxonomy/metaphlan/figures"
OUTDIR.mkdir(parents=True, exist_ok=True)

samples = [
    "GHJTF01A", "GHJTF02A", "GHJTF03A",
    "GHJTC01A", "GHJTC02A", "GHJTC03A"
]

free_color = "#2C7FB8"
commercial_color = "#F28E2B"

# ============================================================
# READ DATA
# ============================================================

df = pd.read_csv(INFILE, sep="\t")

df["Phylum"] = (
    df["clade_name"]
    .str.split("|")
    .str[-1]
    .str.replace("^p__", "", regex=True)
)

X = df[samples].astype(float)

# Renormalize classified phyla to 100%
Xnorm = X.div(X.sum(axis=0), axis=1) * 100

df["Mean_abundance"] = Xnorm.mean(axis=1)

order = (
    df["Mean_abundance"]
    .sort_values(ascending=False)
    .index
)

df = df.loc[order].reset_index(drop=True)
Xnorm = Xnorm.loc[order].reset_index(drop=True)

# Save abundance table
abundance = Xnorm.copy()
abundance.insert(0, "Phylum", df["Phylum"])
abundance["Mean_abundance"] = Xnorm.mean(axis=1)

abundance.to_csv(
    OUTDIR / "Figure_phylum_abundance_data.tsv",
    sep="\t",
    index=False
)

# ============================================================
# STACKED BAR
# ============================================================

cmap1 = list(plt.get_cmap("tab20").colors)
cmap2 = list(plt.get_cmap("tab20b").colors)
colors = (cmap1 + cmap2)[:len(df)]

fig, ax = plt.subplots(figsize=(13, 7))

x = np.arange(len(samples))
bottom = np.zeros(len(samples))

for i, phylum in enumerate(df["Phylum"]):

    values = Xnorm.iloc[i].values

    ax.bar(
        x,
        values,
        bottom=bottom,
        width=0.72,
        color=colors[i],
        edgecolor="white",
        linewidth=0.25,
        label=phylum.replace("_", " ")
    )

    bottom += values

ax.set_xticks(x)
ax.set_xticklabels(samples, rotation=45, ha="right")

ax.set_ylabel(
    "Relative abundance of classified phyla (%)",
    fontsize=12
)

ax.set_ylim(0, 100)

ax.axvline(
    2.5,
    color="grey",
    linestyle="--",
    linewidth=1
)

ax.text(
    1, 102,
    "Free-range",
    ha="center",
    fontweight="bold",
    fontsize=13,
    clip_on=False
)

ax.text(
    4, 102,
    "Commercial",
    ha="center",
    fontweight="bold",
    fontsize=13,
    clip_on=False
)

ax.legend(
    title="Phylum",
    bbox_to_anchor=(1.02, 1),
    loc="upper left",
    frameon=False,
    fontsize=8.5
)

ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)

fig.tight_layout()

fig.savefig(
    OUTDIR / "Figure_phylum_stackedbar_PUBLICATION_FINAL.png",
    dpi=600,
    bbox_inches="tight"
)

fig.savefig(
    OUTDIR / "Figure_phylum_stackedbar_PUBLICATION_FINAL.pdf",
    bbox_inches="tight"
)

plt.close(fig)

# ============================================================
# HEATMAP: LOG10 + ROW Z-SCORE
# ============================================================

pseudocount = 0.001

logX = np.log10(Xnorm + pseudocount)

row_mean = logX.mean(axis=1)
row_sd = logX.std(axis=1, ddof=0).replace(0, 1)

Z = logX.sub(row_mean, axis=0).div(row_sd, axis=0)

Zplot = Z.clip(-2, 2)

zsave = Z.copy()
zsave.insert(0, "Phylum", df["Phylum"])

zsave.to_csv(
    OUTDIR / "Figure_phylum_heatmap_zscores.tsv",
    sep="\t",
    index=False
)

fig = plt.figure(figsize=(10, 9))

ax = fig.add_axes([
    0.08, 0.13, 0.55, 0.74
])

im = ax.imshow(
    Zplot.values,
    aspect="auto",
    cmap="coolwarm",
    vmin=-2,
    vmax=2,
    interpolation="nearest"
)

ax.set_xticks(np.arange(len(samples)))
ax.set_xticklabels(
    samples,
    rotation=45,
    ha="right",
    fontsize=10
)

labels = [
    x.replace("_", " ")
    for x in df["Phylum"]
]

ax.set_yticks(np.arange(len(labels)))
ax.set_yticklabels(labels, fontsize=9.5)

ax.yaxis.tick_right()
ax.tick_params(axis="y", length=0, pad=8)

ax.set_xticks(
    np.arange(-0.5, len(samples), 1),
    minor=True
)

ax.set_yticks(
    np.arange(-0.5, len(df), 1),
    minor=True
)

ax.grid(
    which="minor",
    color="white",
    linewidth=0.4
)

ax.tick_params(
    which="minor",
    bottom=False,
    left=False
)

ax.axvline(
    2.5,
    color="black",
    linestyle="--",
    linewidth=0.9
)

# Management annotation bar
barax = fig.add_axes([
    0.08, 0.885, 0.55, 0.025
])

barax.set_xlim(-0.5, 5.5)
barax.set_ylim(0, 1)

for i in range(3):
    barax.add_patch(
        Rectangle(
            (i - 0.5, 0), 1, 1,
            facecolor=free_color,
            edgecolor="white"
        )
    )

for i in range(3, 6):
    barax.add_patch(
        Rectangle(
            (i - 0.5, 0), 1, 1,
            facecolor=commercial_color,
            edgecolor="white"
        )
    )

barax.axvline(
    2.5,
    color="black",
    linestyle="--",
    linewidth=0.9
)

barax.axis("off")

fig.text(
    0.215, 0.93,
    "Free-range",
    ha="center",
    fontsize=13,
    fontweight="bold"
)

fig.text(
    0.495, 0.93,
    "Commercial",
    ha="center",
    fontsize=13,
    fontweight="bold"
)

cax = fig.add_axes([
    0.87, 0.42, 0.028, 0.30
])

cbar = fig.colorbar(im, cax=cax)

cbar.set_ticks([-2, -1, 0, 1, 2])

cbar.set_label(
    r"Row z-score ($\log_{10}$ relative abundance)",
    fontsize=11,
    labelpad=14
)

fig.savefig(
    OUTDIR / "Figure_phylum_heatmap_PUBLICATION_FINAL.png",
    dpi=600,
    bbox_inches="tight"
)

fig.savefig(
    OUTDIR / "Figure_phylum_heatmap_PUBLICATION_FINAL.pdf",
    bbox_inches="tight"
)

plt.close(fig)

print("=" * 65)
print("PHYLUM FIGURES COMPLETED")
print("=" * 65)
print(f"Phyla plotted: {len(df)}")
print()
print("Stacked bar:")
print(OUTDIR / "Figure_phylum_stackedbar_PUBLICATION_FINAL.png")
print()
print("Heatmap:")
print(OUTDIR / "Figure_phylum_heatmap_PUBLICATION_FINAL.png")
