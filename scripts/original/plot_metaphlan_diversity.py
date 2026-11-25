#!/usr/bin/env python3

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path

BASE = Path("/data/poultry_metagenome")
DIV = BASE / "results/taxonomy/metaphlan/diversity"
OUT = BASE / "results/taxonomy/metaphlan/figures"

OUT.mkdir(parents=True, exist_ok=True)

# --------------------------------------------------
# ALPHA DIVERSITY
# --------------------------------------------------

alpha = pd.read_csv(
    DIV / "alpha_diversity_species.tsv",
    sep="\t"
)

group_order = ["Free-range", "Commercial"]

metrics = [
    ("Observed_species", "Observed species"),
    ("Shannon", "Shannon diversity")
]

fig, axes = plt.subplots(
    1, 2,
    figsize=(10, 5)
)

for ax, (metric, ylabel) in zip(axes, metrics):

    for x, group in enumerate(group_order):

        subset = alpha[
            alpha["ManagementSystem"] == group
        ]

        values = subset[metric].values

        # Fixed small offsets so all three farms remain visible
        offsets = np.linspace(-0.08, 0.08, len(values))

        ax.scatter(
            np.full(len(values), x) + offsets,
            values,
            s=70,
            edgecolor="black",
            linewidth=0.7,
            zorder=3
        )

        median = np.median(values)

        ax.plot(
            [x - 0.18, x + 0.18],
            [median, median],
            linewidth=2.2,
            zorder=2
        )

    ax.set_xticks(range(len(group_order)))
    ax.set_xticklabels(group_order)
    ax.set_ylabel(ylabel)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

axes[0].set_title("A")
axes[1].set_title("B")

fig.tight_layout()

fig.savefig(
    OUT / "Figure_alpha_diversity_species.pdf",
    bbox_inches="tight"
)

fig.savefig(
    OUT / "Figure_alpha_diversity_species.png",
    dpi=600,
    bbox_inches="tight"
)

plt.close(fig)

# --------------------------------------------------
# PCoA
# --------------------------------------------------

pcoa = pd.read_csv(
    DIV / "bray_curtis_pcoa_species.tsv",
    sep="\t"
)

var1 = pcoa["PCoA1_variance_percent"].iloc[0]
var2 = pcoa["PCoA2_variance_percent"].iloc[0]

fig, ax = plt.subplots(figsize=(7, 6))

markers = {
    "Free-range": "o",
    "Commercial": "s"
}

for group in group_order:

    subset = pcoa[
        pcoa["ManagementSystem"] == group
    ]

    ax.scatter(
        subset["PCoA1"],
        subset["PCoA2"],
        s=100,
        marker=markers[group],
        edgecolor="black",
        linewidth=0.8,
        label=group
    )

    for _, row in subset.iterrows():

        ax.annotate(
            row["SampleID"],
            (row["PCoA1"], row["PCoA2"]),
            xytext=(6, 5),
            textcoords="offset points",
            fontsize=8
        )

ax.axhline(0, linewidth=0.7, linestyle="--")
ax.axvline(0, linewidth=0.7, linestyle="--")

ax.set_xlabel(
    f"PCoA1 ({var1:.1f}% variation)"
)

ax.set_ylabel(
    f"PCoA2 ({var2:.1f}% variation)"
)

ax.legend(
    frameon=False,
    title="Management system"
)

ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)

ax.text(
    0.02,
    0.02,
    "PERMANOVA: R² = 0.174, exact P = 0.80",
    transform=ax.transAxes,
    fontsize=9
)

fig.tight_layout()

fig.savefig(
    OUT / "Figure_BrayCurtis_PCoA_species.pdf",
    bbox_inches="tight"
)

fig.savefig(
    OUT / "Figure_BrayCurtis_PCoA_species.png",
    dpi=600,
    bbox_inches="tight"
)

plt.close(fig)

print("Figures generated successfully.")
