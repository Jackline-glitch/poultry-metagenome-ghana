#!/usr/bin/env python3

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from itertools import combinations
from pathlib import Path

BASE = Path("/data/poultry_metagenome")
DIV = BASE / "results/taxonomy/metaphlan/diversity"
OUT = BASE / "results/taxonomy/metaphlan/figures"

OUT.mkdir(parents=True, exist_ok=True)

# ============================================================
# GENERAL SETTINGS
# ============================================================

group_order = ["Free-range", "Commercial"]

colors = {
    "Free-range": "#2C7FB8",
    "Commercial": "#F28E2B"
}

markers = {
    "Free-range": "o",
    "Commercial": "s"
}


# ============================================================
# EXACT TWO-GROUP PERMUTATION TEST
# ============================================================

def exact_permutation_p(values, labels):

    values = np.asarray(values, dtype=float)
    labels = np.asarray(labels)

    n = len(values)
    group1 = np.where(labels == "Free-range")[0]

    observed = (
        values[labels == "Free-range"].mean()
        -
        values[labels == "Commercial"].mean()
    )

    perm_diffs = []

    for comb in combinations(range(n), len(group1)):

        idx1 = np.array(comb)
        idx2 = np.array(
            [i for i in range(n) if i not in comb]
        )

        diff = (
            values[idx1].mean()
            -
            values[idx2].mean()
        )

        perm_diffs.append(diff)

    perm_diffs = np.asarray(perm_diffs)

    p = np.mean(
        np.abs(perm_diffs) >=
        np.abs(observed) - 1e-12
    )

    return p


# ============================================================
# ALPHA DIVERSITY
# ============================================================

alpha = pd.read_csv(
    DIV / "alpha_diversity_species.tsv",
    sep="\t"
)

metrics = [
    (
        "Species_ge_0.01pct",
        "Species richness (≥0.01% relative abundance)"
    ),
    (
        "Shannon",
        "Shannon diversity"
    )
]

fig, axes = plt.subplots(
    1,
    2,
    figsize=(10, 5.5)
)

for ax, (metric, ylabel) in zip(axes, metrics):

    values_by_group = []

    for group in group_order:

        vals = alpha.loc[
            alpha["ManagementSystem"] == group,
            metric
        ].values

        values_by_group.append(vals)

    # ----------------------
    # Box plots
    # ----------------------

    bp = ax.boxplot(
        values_by_group,
        positions=[0, 1],
        widths=0.45,
        patch_artist=True,
        showfliers=False,
        medianprops=dict(
            color="black",
            linewidth=1.5
        ),
        whiskerprops=dict(
            linewidth=1.1
        ),
        capprops=dict(
            linewidth=1.1
        )
    )

    for patch, group in zip(
        bp["boxes"],
        group_order
    ):
        patch.set_facecolor(
            colors[group]
        )
        patch.set_alpha(0.25)
        patch.set_edgecolor(
            colors[group]
        )

    # ----------------------
    # Individual farm points
    # ----------------------

    for x, group in enumerate(group_order):

        subset = alpha[
            alpha["ManagementSystem"] == group
        ]

        vals = subset[metric].values

        offsets = np.array(
            [-0.07, 0.00, 0.07]
        )

        ax.scatter(
            np.full(len(vals), x) + offsets,
            vals,
            s=75,
            marker=markers[group],
            facecolor=colors[group],
            edgecolor="black",
            linewidth=0.8,
            zorder=5
        )

    # ----------------------
    # Exact permutation P
    # ----------------------

    p = exact_permutation_p(
        alpha[metric].values,
        alpha["ManagementSystem"].values
    )

    ymin, ymax = ax.get_ylim()

    yrange = ymax - ymin

    bracket_y = ymax + 0.06 * yrange

    ax.plot(
        [0, 0, 1, 1],
        [
            bracket_y - 0.015 * yrange,
            bracket_y,
            bracket_y,
            bracket_y - 0.015 * yrange
        ],
        color="black",
        linewidth=1
    )

    ax.text(
        0.5,
        bracket_y + 0.015 * yrange,
        f"Exact P = {p:.2f}",
        ha="center",
        va="bottom",
        fontsize=10
    )

    ax.set_ylim(
        ymin,
        ymax + 0.17 * yrange
    )

    ax.set_xticks([0, 1])

    ax.set_xticklabels(
        group_order
    )

    ax.set_ylabel(
        ylabel
    )

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


axes[0].text(
    -0.12,
    1.02,
    "A",
    transform=axes[0].transAxes,
    fontsize=16,
    fontweight="bold"
)

axes[1].text(
    -0.12,
    1.02,
    "B",
    transform=axes[1].transAxes,
    fontsize=16,
    fontweight="bold"
)

fig.tight_layout()

fig.savefig(
    OUT / "Figure_alpha_diversity_PUBLICATION.pdf",
    bbox_inches="tight"
)

fig.savefig(
    OUT / "Figure_alpha_diversity_PUBLICATION.png",
    dpi=600,
    bbox_inches="tight"
)

plt.close(fig)


# ============================================================
# BRAY-CURTIS PCoA
# ============================================================

pcoa = pd.read_csv(
    DIV / "bray_curtis_pcoa_species.tsv",
    sep="\t"
)

var1 = pcoa[
    "PCoA1_variance_percent"
].iloc[0]

var2 = pcoa[
    "PCoA2_variance_percent"
].iloc[0]


fig, ax = plt.subplots(
    figsize=(7.5, 6.3)
)


# ------------------------------------------------------------
# Convex-hull helper
# ------------------------------------------------------------

def convex_hull(points):

    points = sorted(
        set(map(tuple, points))
    )

    if len(points) <= 1:
        return np.array(points)

    def cross(o, a, b):

        return (
            (a[0] - o[0]) *
            (b[1] - o[1])
            -
            (a[1] - o[1]) *
            (b[0] - o[0])
        )

    lower = []

    for p in points:

        while (
            len(lower) >= 2
            and cross(
                lower[-2],
                lower[-1],
                p
            ) <= 0
        ):
            lower.pop()

        lower.append(p)

    upper = []

    for p in reversed(points):

        while (
            len(upper) >= 2
            and cross(
                upper[-2],
                upper[-1],
                p
            ) <= 0
        ):
            upper.pop()

        upper.append(p)

    return np.array(
        lower[:-1] + upper[:-1]
    )


# ------------------------------------------------------------
# Plot each management group
# ------------------------------------------------------------

for group in group_order:

    subset = pcoa[
        pcoa["ManagementSystem"] == group
    ]

    pts = subset[
        ["PCoA1", "PCoA2"]
    ].values

    # Convex hull: descriptive visual boundary only
    hull = convex_hull(pts)

    if len(hull) >= 3:

        ax.fill(
            hull[:, 0],
            hull[:, 1],
            color=colors[group],
            alpha=0.10,
            linewidth=0
        )

        hull_closed = np.vstack(
            [hull, hull[0]]
        )

        ax.plot(
            hull_closed[:, 0],
            hull_closed[:, 1],
            color=colors[group],
            linewidth=1,
            linestyle="--",
            alpha=0.75
        )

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


# ------------------------------------------------------------
# Axes
# ------------------------------------------------------------

ax.axhline(
    0,
    color="grey",
    linewidth=0.6,
    linestyle="--",
    zorder=0
)

ax.axvline(
    0,
    color="grey",
    linewidth=0.6,
    linestyle="--",
    zorder=0
)

ax.set_xlabel(
    f"PCoA1 ({var1:.1f}% variation)"
)

ax.set_ylabel(
    f"PCoA2 ({var2:.1f}% variation)"
)


# ------------------------------------------------------------
# Legend
# ------------------------------------------------------------

ax.legend(
    frameon=False,
    title="Management system",
    loc="upper right"
)


# ------------------------------------------------------------
# PERMANOVA result
# ------------------------------------------------------------

ax.text(
    0.02,
    0.97,
    "PERMANOVA: R² = 0.174, exact P = 0.80",
    transform=ax.transAxes,
    fontsize=9.5,
    va="top"
)


ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)

fig.tight_layout()

fig.savefig(
    OUT / "Figure_BrayCurtis_PCoA_PUBLICATION.pdf",
    bbox_inches="tight"
)

fig.savefig(
    OUT / "Figure_BrayCurtis_PCoA_PUBLICATION.png",
    dpi=600,
    bbox_inches="tight"
)

plt.close(fig)

print(
    "Publication-quality alpha and beta diversity "
    "figures generated successfully."
)
