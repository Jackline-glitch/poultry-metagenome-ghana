#!/usr/bin/env python3

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path

BASE = Path("/data/poultry_metagenome")

DIV = BASE / "results/taxonomy/metaphlan/diversity"
SPECIES = BASE / "results/taxonomy/metaphlan/rank_tables/metaphlan_species.tsv"
OUT = BASE / "results/taxonomy/metaphlan/figures"

OUT.mkdir(parents=True, exist_ok=True)

samples = [
    "GHJTF01A",
    "GHJTF02A",
    "GHJTF03A",
    "GHJTC01A",
    "GHJTC02A",
    "GHJTC03A"
]

group_order = [
    "Free-range",
    "Commercial"
]

colors = {
    "Free-range": "#2C7FB8",
    "Commercial": "#F28E2B"
}

markers = {
    "Free-range": "o",
    "Commercial": "s"
}

# --------------------------------------------------------
# PCoA coordinates
# --------------------------------------------------------

pcoa = pd.read_csv(
    DIV / "bray_curtis_pcoa_species.tsv",
    sep="\t"
)

var1 = pcoa["PCoA1_variance_percent"].iloc[0]
var2 = pcoa["PCoA2_variance_percent"].iloc[0]

# --------------------------------------------------------
# Species abundance table
# --------------------------------------------------------

sp = pd.read_csv(
    SPECIES,
    sep="\t"
)

sp["species"] = (
    sp["clade_name"]
    .str.split("|")
    .str[-1]
    .str.replace("^s__", "", regex=True)
)

selected_species = [
    "Oceanimonas_smirnovii",
    "Comamonas_kerstersii",
    "Escherichia_coli",
    "Geopseudomonas_guangdongensis",
    "Bacteroides_fragilis",
    "Fusobacterium_mortiferum",
    "Shewanella_algae"
]

sp = sp[
    sp["species"].isin(selected_species)
].copy()

# --------------------------------------------------------
# Calculate correlations with PCoA axes
# --------------------------------------------------------

coords = (
    pcoa.set_index("SampleID")
    .loc[samples, ["PCoA1", "PCoA2"]]
)

vectors = []

for _, row in sp.iterrows():

    abundance = row[samples].astype(float).values

    r1 = np.corrcoef(
        abundance,
        coords["PCoA1"].values
    )[0, 1]

    r2 = np.corrcoef(
        abundance,
        coords["PCoA2"].values
    )[0, 1]

    vectors.append({
        "species": row["species"],
        "r1": r1,
        "r2": r2,
        "mean_abundance": abundance.mean()
    })

vectors = pd.DataFrame(vectors)

vectors.to_csv(
    OUT / "PCoA_species_vectors.tsv",
    sep="\t",
    index=False
)

# --------------------------------------------------------
# Plot
# --------------------------------------------------------

fig, ax = plt.subplots(
    figsize=(8.3, 7.0)
)

# Sample points
for group in group_order:

    subset = pcoa[
        pcoa["ManagementSystem"] == group
    ]

    ax.scatter(
        subset["PCoA1"],
        subset["PCoA2"],
        s=105,
        marker=markers[group],
        facecolor=colors[group],
        edgecolor="black",
        linewidth=0.9,
        label=group,
        zorder=5
    )

# --------------------------------------------------------
# Species vectors
# --------------------------------------------------------

# Arrow scaling for display only
scale_x = 0.28
scale_y = 0.28

for _, row in vectors.iterrows():

    x = row["r1"] * scale_x
    y = row["r2"] * scale_y

    ax.annotate(
        "",
        xy=(x, y),
        xytext=(0, 0),
        arrowprops=dict(
            arrowstyle="->",
            linewidth=1.1
        ),
        zorder=4
    )

    label = row["species"].replace("_", " ")

    ax.text(
        x * 1.08,
        y * 1.08,
        label,
        fontsize=8,
        fontstyle="italic",
        ha="center",
        va="center"
    )

# --------------------------------------------------------
# Axes and annotation
# --------------------------------------------------------

ax.axhline(
    0,
    linewidth=0.6,
    linestyle="--"
)

ax.axvline(
    0,
    linewidth=0.6,
    linestyle="--"
)

ax.set_xlabel(
    f"PCoA1 ({var1:.1f}% variation)"
)

ax.set_ylabel(
    f"PCoA2 ({var2:.1f}% variation)"
)

ax.legend(
    frameon=False,
    title="Management system",
    loc="upper right"
)

ax.text(
    0.02,
    0.97,
    "PERMANOVA: R² = 0.174, exact P = 0.80",
    transform=ax.transAxes,
    fontsize=9,
    va="top"
)

ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)

fig.tight_layout()

fig.savefig(
    OUT / "Figure_BrayCurtis_PCoA_species_biplot.pdf",
    bbox_inches="tight"
)

fig.savefig(
    OUT / "Figure_BrayCurtis_PCoA_species_biplot.png",
    dpi=600,
    bbox_inches="tight"
)

plt.close(fig)

print("Species-enhanced PCoA generated successfully.")
print()
print(vectors.sort_values(
    "mean_abundance",
    ascending=False
).to_string(index=False))
