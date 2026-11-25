#!/usr/bin/env python3

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from pathlib import Path

BASE = Path("/data/poultry_metagenome")

INFILE = (
    BASE /
    "results/taxonomy/metaphlan/rank_tables/"
    "metaphlan_genus.tsv"
)

OUTDIR = (
    BASE /
    "results/taxonomy/metaphlan/figures"
)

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

df["Genus"] = (
    df["clade_name"]
    .str.split("|")
    .str[-1]
    .str.replace("^g__", "", regex=True)
)

X = df[samples].astype(float)

# ============================================================
# RENORMALIZE ALL CLASSIFIED GENERA TO 100%
# ============================================================

Xnorm_all = (
    X.div(
        X.sum(axis=0),
        axis=1
    ) * 100
)

df["Mean_abundance"] = (
    Xnorm_all.mean(axis=1)
)

# ============================================================
# TOP 50 GENERA
# ============================================================

top_indices = (
    df["Mean_abundance"]
    .sort_values(ascending=False)
    .head(50)
    .index
)

top = (
    df.loc[top_indices]
    .copy()
    .reset_index(drop=True)
)

Xtop = (
    Xnorm_all.loc[top_indices]
    .copy()
    .reset_index(drop=True)
)

# ============================================================
# DISPLAY LABELS
# ============================================================

labels = []
italic_flags = []

for genus in top["Genus"]:

    if (
        genus.startswith("GGB")
        or genus.startswith("SGB")
        or genus.startswith("FGB")
        or genus.startswith("CFGB")
        or genus.startswith("OFGB")
    ):
        labels.append(genus)
        italic_flags.append(False)

    elif "unclassified" in genus.lower():
        labels.append(
            genus.replace("_", " ")
        )
        italic_flags.append(False)

    else:
        labels.append(
            genus.replace("_", " ")
        )
        italic_flags.append(True)

# ============================================================
# SAVE ABUNDANCE TABLE
# ============================================================

raw = Xtop.copy()
raw.insert(0, "Genus", top["Genus"])

raw["Mean_abundance"] = Xtop.mean(axis=1)

raw.to_csv(
    OUTDIR / "Figure_top50_genus_abundance_data.tsv",
    sep="\t",
    index=False
)

# ============================================================
# STACKED BAR
# ============================================================

plot_df = Xtop.copy()
plot_df.index = top["Genus"]

plot_df = plot_df.T

# Everything outside top 50
other = (
    100.0 -
    plot_df.sum(axis=1)
).clip(lower=0)

plot_df["Other classified genera"] = other

# Save stacked-bar data
plot_df.to_csv(
    OUTDIR / "Figure_top50_genus_stackedbar_data.tsv",
    sep="\t"
)

cmap1 = list(plt.get_cmap("tab20").colors)
cmap2 = list(plt.get_cmap("tab20b").colors)
cmap3 = list(plt.get_cmap("tab20c").colors)

genus_colors = (
    cmap1 + cmap2 + cmap3
)[:50]

other_color = (
    0.78,
    0.78,
    0.78,
    1
)

fig, ax = plt.subplots(
    figsize=(18, 9)
)

x = np.arange(len(samples))
bottom = np.zeros(len(samples))

for i, genus in enumerate(top["Genus"]):

    values = plot_df[genus].values

    ax.bar(
        x,
        values,
        bottom=bottom,
        width=0.72,
        color=genus_colors[i],
        edgecolor="white",
        linewidth=0.2,
        label=labels[i]
    )

    bottom += values

values = plot_df[
    "Other classified genera"
].values

ax.bar(
    x,
    values,
    bottom=bottom,
    width=0.72,
    color=other_color,
    edgecolor="white",
    linewidth=0.2,
    label="Other classified genera"
)

ax.set_xticks(x)

ax.set_xticklabels(
    samples,
    rotation=45,
    ha="right"
)

ax.set_ylabel(
    "Relative abundance of classified genera (%)",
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
    fontsize=13,
    fontweight="bold",
    clip_on=False
)

ax.text(
    4, 102,
    "Commercial",
    ha="center",
    fontsize=13,
    fontweight="bold",
    clip_on=False
)

leg = ax.legend(
    title="Genus",
    bbox_to_anchor=(1.02, 1),
    loc="upper left",
    frameon=False,
    fontsize=7.5,
    ncol=2
)

# Italicize conventional genera only
for text, italic in zip(
    leg.get_texts()[:50],
    italic_flags
):
    if italic:
        text.set_fontstyle("italic")

ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)

fig.tight_layout()

fig.savefig(
    OUTDIR / "Figure_top50_genus_stackedbar_PUBLICATION_FINAL.png",
    dpi=600,
    bbox_inches="tight"
)

fig.savefig(
    OUTDIR / "Figure_top50_genus_stackedbar_PUBLICATION_FINAL.pdf",
    bbox_inches="tight"
)

plt.close(fig)

# ============================================================
# HEATMAP
# ============================================================

pseudocount = 0.001

logX = np.log10(
    Xtop + pseudocount
)

row_mean = logX.mean(axis=1)
row_sd = logX.std(axis=1, ddof=0).replace(0, 1)

Z = (
    logX
    .sub(row_mean, axis=0)
    .div(row_sd, axis=0)
)

Zplot = Z.clip(-2, 2)

zsave = Z.copy()

zsave.insert(
    0,
    "Genus",
    top["Genus"]
)

zsave.to_csv(
    OUTDIR / "Figure_top50_genus_heatmap_zscores.tsv",
    sep="\t",
    index=False
)

fig = plt.figure(
    figsize=(11.5, 14)
)

ax = fig.add_axes([
    0.07,
    0.10,
    0.55,
    0.82
])

im = ax.imshow(
    Zplot.values,
    aspect="auto",
    cmap="coolwarm",
    vmin=-2,
    vmax=2,
    interpolation="nearest"
)

ax.set_xticks(
    np.arange(len(samples))
)

ax.set_xticklabels(
    samples,
    rotation=45,
    ha="right",
    fontsize=10
)

ax.set_yticks(
    np.arange(len(labels))
)

ax.set_yticklabels(
    labels,
    fontsize=9.2
)

ax.yaxis.tick_right()

ax.tick_params(
    axis="y",
    length=0,
    pad=8
)

for tick, italic in zip(
    ax.get_yticklabels(),
    italic_flags
):

    if italic:
        tick.set_fontstyle("italic")
    else:
        tick.set_fontstyle("normal")

ax.set_xticks(
    np.arange(-0.5, len(samples), 1),
    minor=True
)

ax.set_yticks(
    np.arange(-0.5, len(top), 1),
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

ax.axvline(
    2.5,
    color="black",
    linestyle="--",
    linewidth=0.9
)

# Management annotation bar
barax = fig.add_axes([
    0.07,
    0.925,
    0.55,
    0.022
])

barax.set_xlim(-0.5, 5.5)
barax.set_ylim(0, 1)

for i in range(3):

    barax.add_patch(
        Rectangle(
            (i - 0.5, 0),
            1,
            1,
            facecolor=free_color,
            edgecolor="white"
        )
    )

for i in range(3, 6):

    barax.add_patch(
        Rectangle(
            (i - 0.5, 0),
            1,
            1,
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
    0.205,
    0.958,
    "Free-range",
    ha="center",
    fontsize=13,
    fontweight="bold"
)

fig.text(
    0.485,
    0.958,
    "Commercial",
    ha="center",
    fontsize=13,
    fontweight="bold"
)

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
    -2, -1, 0, 1, 2
])

cbar.set_label(
    r"Row z-score ($\log_{10}$ relative abundance)",
    fontsize=11,
    labelpad=14
)

fig.savefig(
    OUTDIR / "Figure_top50_genus_heatmap_PUBLICATION_FINAL.png",
    dpi=600,
    bbox_inches="tight"
)

fig.savefig(
    OUTDIR / "Figure_top50_genus_heatmap_PUBLICATION_FINAL.pdf",
    bbox_inches="tight"
)

plt.close(fig)

print("=" * 70)
print("TOP-50 GENUS FIGURES COMPLETED")
print("=" * 70)

print()
print("Stacked bar:")
print(
    OUTDIR /
    "Figure_top50_genus_stackedbar_PUBLICATION_FINAL.png"
)

print()
print("Heatmap:")
print(
    OUTDIR /
    "Figure_top50_genus_heatmap_PUBLICATION_FINAL.png"
)

print()
print("Top 50 genera plotted:")

for i, genus in enumerate(
    top["Genus"],
    1
):
    print(f"{i:2d}. {genus}")
