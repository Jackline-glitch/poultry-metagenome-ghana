#!/usr/bin/env python3

import csv
import itertools
import statistics
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.lines import Line2D
from matplotlib.patches import Polygon


# ============================================================
# PATHS
# ============================================================

PROJECT = Path("/data/poultry_metagenome")

HUMANN_PATHWAYS = (
    PROJECT /
    "results/functional/humann/analysis_ready/pathways/"
    "pathabundance_metacyc_characterized_cpm.tsv"
)

NUTRITION_MATRIX = (
    PROJECT /
    "results/final_thesis/source_data/nutritional_ecology/"
    "nutritional_ecology_six_farm_matrix.tsv"
)

GROUP_COMPARISON = (
    PROJECT /
    "results/final_thesis/source_data/nutritional_ecology/"
    "nutritional_ecology_group_comparison.tsv"
)

OUTDIR = (
    PROJECT /
    "results/final_thesis/figures"
)

SOURCEDIR = (
    PROJECT /
    "results/final_thesis/source_data/nutritional_ecology"
)

OUTDIR.mkdir(
    parents=True,
    exist_ok=True
)

SOURCEDIR.mkdir(
    parents=True,
    exist_ok=True
)

PNG_FILE = (
    OUTDIR /
    "Figure2_functional_nutritional_ecology_FINAL.png"
)

PDF_FILE = (
    OUTDIR /
    "Figure2_functional_nutritional_ecology_FINAL.pdf"
)

PCOA_SOURCE_FILE = (
    SOURCEDIR /
    "Figure2_HUMAnN_pathway_PCoA.tsv"
)


# ============================================================
# STUDY DESIGN
# ============================================================

samples = [
    "GHJTC01A",
    "GHJTC02A",
    "GHJTC03A",
    "GHJTF01A",
    "GHJTF02A",
    "GHJTF03A",
]

commercial = samples[:3]
free_range = samples[3:]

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
# ============================================================

COMMERCIAL_COLOR = "#F28E2B"
FREE_RANGE_COLOR = "#2C7BB6"


# ============================================================
# STYLE
# ============================================================

mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.size": 10,
    "axes.titlesize": 11.5,
    "axes.labelsize": 10.5,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "legend.fontsize": 8.5,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.facecolor": "white",
})


# ============================================================
# HELPERS
# ============================================================

def zscore(values):

    mean = statistics.mean(values)
    sd = statistics.stdev(values)

    if sd == 0:
        return [0.0 for _ in values]

    return [
        (x - mean) / sd
        for x in values
    ]


def convex_hull(points):

    pts = sorted(set(points))

    if len(pts) <= 2:
        return pts

    def cross(o, a, b):
        return (
            (a[0] - o[0]) * (b[1] - o[1])
            -
            (a[1] - o[1]) * (b[0] - o[0])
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

    return lower[:-1] + upper[:-1]


# ============================================================
# LOAD INTEGRATED MATRIX
# ============================================================

data = {}

with open(
    NUTRITION_MATRIX,
    newline=""
) as f:

    reader = csv.DictReader(
        f,
        delimiter="\t"
    )

    for row in reader:

        sample = row["Sample"]

        data[sample] = {}

        for key, value in row.items():

            if key in {"Sample", "Group"}:
                data[sample][key] = value

            else:
                data[sample][key] = float(value)


# ============================================================
# LOAD EFFECT-SIZE TABLE
# ============================================================

comparison = {}

with open(
    GROUP_COMPARISON,
    newline=""
) as f:

    reader = csv.DictReader(
        f,
        delimiter="\t"
    )

    for row in reader:

        comparison[
            row["Feature"]
        ] = {
            "C":
                float(
                    row["Commercial_mean"]
                ),

            "FR":
                float(
                    row["Free_range_mean"]
                ),

            "Delta":
                float(
                    row["Cliffs_delta_C_vs_FR"]
                ),

            "P":
                float(
                    row["Exact_two_sided_P"]
                ),

            "Ordering":
                row["Complete_ordering"],
        }


# ============================================================
# LOAD HUMANN PATHWAYS
# ============================================================

pathways = []

with open(
    HUMANN_PATHWAYS,
    newline=""
) as f:

    reader = csv.DictReader(
        f,
        delimiter="\t"
    )

    sample_columns = {
        s:
            f"{s}_Abundance-CPM"
        for s in samples
    }

    for row in reader:

        vals = [
            float(
                row[
                    sample_columns[s]
                ]
            )
            for s in samples
        ]

        if sum(vals) <= 0:
            continue

        pathways.append(vals)


X = np.array(
    pathways,
    dtype=float
).T


# ============================================================
# BRAY-CURTIS DISTANCE
# ============================================================

n = len(samples)

D = np.zeros(
    (n, n),
    dtype=float
)

for i in range(n):

    for j in range(
        i + 1,
        n
    ):

        numerator = np.sum(
            np.abs(
                X[i] - X[j]
            )
        )

        denominator = np.sum(
            X[i] + X[j]
        )

        distance = (
            numerator / denominator
            if denominator > 0
            else 0.0
        )

        D[i, j] = distance
        D[j, i] = distance


# ============================================================
# PCoA
# ============================================================

J = (
    np.eye(n)
    -
    np.ones(
        (n, n)
    ) / n
)

B = (
    -0.5
    *
    J.dot(
        D ** 2
    ).dot(
        J
    )
)

eigenvalues, eigenvectors = (
    np.linalg.eigh(B)
)

order = np.argsort(
    eigenvalues
)[::-1]

eigenvalues = (
    eigenvalues[
        order
    ]
)

eigenvectors = (
    eigenvectors[
        :,
        order
    ]
)

positive = (
    eigenvalues > 1e-12
)

positive_values = (
    eigenvalues[
        positive
    ]
)

positive_vectors = (
    eigenvectors[
        :,
        positive
    ]
)

coordinates = (
    positive_vectors
    *
    np.sqrt(
        positive_values
    )
)

variance = (
    positive_values
    /
    positive_values.sum()
    *
    100
)

PC1 = coordinates[:, 0]
PC2 = coordinates[:, 1]

PC1_VAR = variance[0]
PC2_VAR = variance[1]


# ============================================================
# EXACT PERMANOVA
# ============================================================

def permanova_for_group(
    group_a_indices
):

    group_a = set(
        group_a_indices
    )

    group_b = [
        i
        for i in range(n)
        if i not in group_a
    ]

    group_a = sorted(
        group_a
    )

    sum_total = 0.0

    for i in range(n):

        for j in range(
            i + 1,
            n
        ):

            sum_total += (
                D[i, j] ** 2
            )

    ss_total = (
        sum_total / n
    )

    ss_within = 0.0

    for group in [
        group_a,
        group_b
    ]:

        group_sum = 0.0

        for ii in range(
            len(group)
        ):

            for jj in range(
                ii + 1,
                len(group)
            ):

                i = group[ii]
                j = group[jj]

                group_sum += (
                    D[i, j] ** 2
                )

        ss_within += (
            group_sum
            /
            len(group)
        )

    ss_between = (
        ss_total - ss_within
    )

    pseudo_f = (
        ss_between
        /
        (
            ss_within
            /
            (n - 2)
        )
    )

    r2 = (
        ss_between
        /
        ss_total
        if ss_total > 0
        else 0.0
    )

    return (
        pseudo_f,
        r2
    )


OBS_F, OBS_R2 = (
    permanova_for_group(
        [0, 1, 2]
    )
)

permuted_f = []

for combination in itertools.combinations(
    range(n),
    3
):

    f_value, _ = (
        permanova_for_group(
            combination
        )
    )

    permuted_f.append(
        f_value
    )


PERMANOVA_P = (
    sum(
        f >= OBS_F - 1e-12
        for f in permuted_f
    )
    /
    len(permuted_f)
)


# ============================================================
# FREEZE PCoA DATA
# ============================================================

with open(
    PCOA_SOURCE_FILE,
    "w",
    newline=""
) as f:

    writer = csv.writer(
        f,
        delimiter="\t"
    )

    writer.writerow([
        "Sample",
        "Group",
        "PCoA1",
        "PCoA2",
        "PCoA1_variance_percent",
        "PCoA2_variance_percent",
    ])

    for i, s in enumerate(samples):

        writer.writerow([
            s,
            (
                "Commercial"
                if s in commercial
                else "Free-range"
            ),
            PC1[i],
            PC2[i],
            PC1_VAR,
            PC2_VAR,
        ])


# ============================================================
# FIGURE
# ============================================================

fig = plt.figure(
    figsize=(17.5, 12.5)
)

gs = fig.add_gridspec(
    2,
    2,
    height_ratios=[
        1.0,
        1.08
    ],
    width_ratios=[
        1.0,
        1.08
    ],
    hspace=0.46,
    wspace=0.52
)

axA = fig.add_subplot(
    gs[0, 0]
)

axB = fig.add_subplot(
    gs[0, 1]
)

axC = fig.add_subplot(
    gs[1, 0]
)

axD = fig.add_subplot(
    gs[1, 1]
)


fig.suptitle(
    "Functional and nutritional ecology of commercial and free-range poultry microbiomes",
    fontsize=18,
    fontweight="bold",
    y=0.975
)


# ============================================================
# GROUP LEGEND
# ============================================================

group_legend = [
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


# ============================================================
# PANEL A — HUMANN PCoA
# ============================================================

axA.axhline(
    0,
    color="grey",
    linewidth=0.7,
    alpha=0.7
)

axA.axvline(
    0,
    color="grey",
    linewidth=0.7,
    alpha=0.7
)


def add_pcoa_hull(
    indices,
    color
):

    points = [
        (
            PC1[i],
            PC2[i]
        )
        for i in indices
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

        axA.add_patch(
            polygon
        )

        closed = (
            hull
            +
            [hull[0]]
        )

        axA.plot(
            [
                p[0]
                for p in closed
            ],
            [
                p[1]
                for p in closed
            ],
            linestyle="--",
            linewidth=1.2,
            color=color,
            zorder=2
        )


add_pcoa_hull(
    [0, 1, 2],
    COMMERCIAL_COLOR
)

add_pcoa_hull(
    [3, 4, 5],
    FREE_RANGE_COLOR
)


# custom text offsets to stop labels colliding
label_offsets = {
    "GHJTC01A": (7, 5),
    "GHJTC02A": (7, 6),
    "GHJTC03A": (8, -3),

    "GHJTF01A": (7, 7),
    "GHJTF02A": (7, -10),
    "GHJTF03A": (-20, 7),
}


for i, s in enumerate(
    samples
):

    if s in commercial:

        marker = "s"
        color = COMMERCIAL_COLOR

    else:

        marker = "o"
        color = FREE_RANGE_COLOR


    axA.scatter(
        PC1[i],
        PC2[i],
        marker=marker,
        s=72,
        color=color,
        edgecolor="black",
        linewidth=0.5,
        zorder=4
    )

    offset = (
        label_offsets[s]
    )

    axA.annotate(
        short_label[s],
        (
            PC1[i],
            PC2[i]
        ),
        xytext=offset,
        textcoords="offset points",
        fontsize=10
    )


axA.margins(
    x=0.12,
    y=0.14
)

axA.set_xlabel(
    f"PCoA1 ({PC1_VAR:.1f}% variation)"
)

axA.set_ylabel(
    f"PCoA2 ({PC2_VAR:.1f}% variation)"
)

axA.set_title(
    "A   HUMAnN MetaCyc pathway structure",
    loc="left",
    fontweight="bold",
    pad=8
)


axA.text(
    0.03,
    0.97,
    (
        "PERMANOVA\n"
        f"Pseudo-F = {OBS_F:.3f}\n"
        f"R² = {OBS_R2:.3f}\n"
        f"Exact P = {PERMANOVA_P:.3f}"
    ),
    transform=axA.transAxes,
    ha="left",
    va="top",
    fontsize=10
)


axA.legend(
    handles=group_legend,
    frameon=False,
    loc="upper right",
    title="Management system",
    title_fontsize=9
)


# ============================================================
# PANEL B — CAZYME POTENTIAL
# ============================================================

cazyme_features = [
    (
        "Plant_3tool_per1000",
        "Plant-cell-wall\ncomposite"
    ),
    (
        "Beta_mannan_per1000",
        "β-mannan"
    ),
    (
        "Cellulose_per1000",
        "Cellulose"
    ),
    (
        "Xyloglucan_per1000",
        "Xyloglucan"
    ),
]


base_positions = [
    1,
    2,
    3,
    4
]

offset = 0.16


for base, (
    feature,
    label
) in zip(
    base_positions,
    cazyme_features
):

    c_vals = [
        data[s][feature]
        for s in commercial
    ]

    f_vals = [
        data[s][feature]
        for s in free_range
    ]


    c_box = axB.boxplot(
        [c_vals],
        positions=[
            base - offset
        ],
        widths=0.24,
        patch_artist=True,
        showfliers=False,
        medianprops={
            "color": "black",
            "linewidth": 1.2
        },
        whiskerprops={
            "color": "black",
            "linewidth": 0.8
        },
        capprops={
            "color": "black",
            "linewidth": 0.8
        }
    )

    c_box["boxes"][0].set_facecolor(
        COMMERCIAL_COLOR
    )

    c_box["boxes"][0].set_alpha(
        0.25
    )

    c_box["boxes"][0].set_edgecolor(
        COMMERCIAL_COLOR
    )


    f_box = axB.boxplot(
        [f_vals],
        positions=[
            base + offset
        ],
        widths=0.24,
        patch_artist=True,
        showfliers=False,
        medianprops={
            "color": "black",
            "linewidth": 1.2
        },
        whiskerprops={
            "color": "black",
            "linewidth": 0.8
        },
        capprops={
            "color": "black",
            "linewidth": 0.8
        }
    )

    f_box["boxes"][0].set_facecolor(
        FREE_RANGE_COLOR
    )

    f_box["boxes"][0].set_alpha(
        0.25
    )

    f_box["boxes"][0].set_edgecolor(
        FREE_RANGE_COLOR
    )


    jitter = [
        -0.035,
        0,
        0.035
    ]


    for j, (
        s,
        value
    ) in enumerate(
        zip(
            commercial,
            c_vals
        )
    ):

        axB.scatter(
            base
            - offset
            + jitter[j],
            value,
            marker="s",
            s=42,
            color=COMMERCIAL_COLOR,
            edgecolor="black",
            linewidth=0.4,
            zorder=4
        )


    for j, (
        s,
        value
    ) in enumerate(
        zip(
            free_range,
            f_vals
        )
    ):

        axB.scatter(
            base
            + offset
            + jitter[j],
            value,
            marker="o",
            s=42,
            color=FREE_RANGE_COLOR,
            edgecolor="black",
            linewidth=0.4,
            zorder=4
        )


axB.set_yscale(
    "log"
)

axB.set_xticks(
    base_positions
)

axB.set_xticklabels([
    label
    for feature, label
    in cazyme_features
])

axB.set_ylabel(
    "CAZymes per 1,000 predicted proteins\n(log scale)"
)

axB.set_title(
    "B   Structural plant-polysaccharide CAZyme potential",
    loc="left",
    fontweight="bold",
    pad=8
)


axB.legend(
    handles=group_legend,
    frameon=False,
    loc="upper right",
    title="Management system",
    title_fontsize=9
)


# ============================================================
# PANEL C — SCFA HEATMAP
# ============================================================

scfa_features = [
    (
        "PWY5676_AcetylCoA_to_butyrate_CPM",
        "PWY-5676: acetyl-CoA → butyrate"
    ),
    (
        "PWY5677_Succinate_to_butyrate_CPM",
        "PWY-5677: succinate → butyrate"
    ),
    (
        "CENTFERM_Pyruvate_to_butyrate_CPM",
        "CENTFERM: pyruvate → butyrate"
    ),
    (
        "GLUDEG_Glutamate_to_butyrate_CPM",
        "GLUDEG-II: glutamate → butyrate"
    ),
    (
        "P163_Lysine_to_acetate_butyrate_CPM",
        "P163: lysine → acetate/butyrate"
    ),
    (
        "K00248_ButyrylCoA_dehydrogenase_CPM",
        "K00248: butyryl-CoA DH"
    ),
    (
        "K00019_3Hydroxybutyrate_DH_CPM",
        "K00019: 3-hydroxybutyrate DH"
    ),
    (
        "K01899_SuccinylCoA_synthetase_CPM",
        "K01899: succinyl-CoA synthetase"
    ),
    (
        "Mixed_acid_fermentation_CPM",
        "Mixed-acid fermentation"
    ),
]


scfa_matrix = []

for feature, label in scfa_features:

    values = [
        data[s][feature]
        for s in samples
    ]

    scfa_matrix.append(
        zscore(values)
    )


im = axC.imshow(
    scfa_matrix,
    aspect="auto",
    cmap="RdBu_r",
    vmin=-2,
    vmax=2
)


axC.set_xticks(
    range(
        len(samples)
    )
)

axC.set_xticklabels([
    short_label[s]
    for s in samples
])

axC.set_yticks(
    range(
        len(scfa_features)
    )
)

axC.set_yticklabels([
    label
    for feature, label
    in scfa_features
])

axC.tick_params(
    axis="y",
    labelsize=8.2
)

axC.axvline(
    2.5,
    color="black",
    linewidth=1.0
)


axC.set_title(
    "C   SCFA-associated fermentation potential",
    loc="left",
    fontweight="bold",
    pad=8
)


# group labels BELOW heatmap
axC.text(
    0.25,
    -0.16,
    "Commercial",
    transform=axC.transAxes,
    ha="center",
    va="top",
    fontweight="bold",
    fontsize=9.5
)

axC.text(
    0.75,
    -0.16,
    "Free-range",
    transform=axC.transAxes,
    ha="center",
    va="top",
    fontweight="bold",
    fontsize=9.5
)


# compact colorbar with increased separation
cbar = fig.colorbar(
    im,
    ax=axC,
    fraction=0.028,
    pad=0.035,
    shrink=0.90
)

cbar.set_label(
    "Within-feature z-score",
    fontsize=9
)

cbar.ax.tick_params(
    labelsize=8
)


# ============================================================
# PANEL D — INTEGRATED NUTRITIONAL-ECOLOGY EFFECT SIZES
# ============================================================

effect_features = [
    (
        "Plant_3tool_per1000",
        "Plant-cell-wall composite"
    ),
    (
        "Beta_mannan_per1000",
        "β-mannan CAZymes"
    ),
    (
        "Cellulose_per1000",
        "Cellulose CAZymes"
    ),
    (
        "Xyloglucan_per1000",
        "Xyloglucan CAZymes"
    ),
    (
        "Host_glycan_per1000",
        "Host-glycan CAZymes"
    ),
    (
        "Alpha_glucan_per1000",
        "α-glucan CAZymes"
    ),
    (
        "PWY5676_AcetylCoA_to_butyrate_CPM",
        "PWY-5676"
    ),
    (
        "K00248_ButyrylCoA_dehydrogenase_CPM",
        "K00248 butyryl-CoA DH"
    ),
    (
        "K00019_3Hydroxybutyrate_DH_CPM",
        "K00019 3-HB DH"
    ),
    (
        "K01899_SuccinylCoA_synthetase_CPM",
        "K01899 succinyl-CoA synthetase"
    ),
    (
        "Mixed_acid_fermentation_CPM",
        "Mixed-acid fermentation"
    ),
    (
        "Comamonas_percent",
        "Comamonas"
    ),
]

# Reverse so plant-cell-wall appears at the top
effect_features = list(
    reversed(effect_features)
)


# ------------------------------------------------------------
# Main effect-size plotting region
# ------------------------------------------------------------

for y, (
    feature,
    label
) in enumerate(
    effect_features
):

    delta = comparison[
        feature
    ]["Delta"]

    p_value = comparison[
        feature
    ]["P"]

    ordering = comparison[
        feature
    ]["Ordering"]


    # Direction colour
    if delta < 0:

        color = FREE_RANGE_COLOR

    elif delta > 0:

        color = COMMERCIAL_COLOR

    else:

        color = "grey"


    # Diamond = complete 3-vs-3 ordering
    if ordering != "Overlap":

        marker = "D"
        size = 62

    else:

        marker = "o"
        size = 50


    # Horizontal effect line
    axD.hlines(
        y,
        0,
        delta,
        color="#A0A0A0",
        linewidth=1.2,
        zorder=1
    )


    # Effect-size point
    axD.scatter(
        delta,
        y,
        s=size,
        marker=marker,
        color=color,
        edgecolor="black",
        linewidth=0.45,
        zorder=3
    )


    # --------------------------------------------------------
    # Dedicated P-value column at far right
    # --------------------------------------------------------

    axD.text(
        1.48,
        y,
        f"{p_value:.2f}",
        ha="center",
        va="center",
        fontsize=7.7
    )


# ------------------------------------------------------------
# Zero reference line
# ------------------------------------------------------------

axD.axvline(
    0,
    color="black",
    linewidth=0.9,
    zorder=0
)


# ------------------------------------------------------------
# Light separator before P-value column
# ------------------------------------------------------------

axD.axvline(
    1.28,
    color="#C0C0C0",
    linewidth=0.8,
    linestyle=":",
    zorder=0
)


# ------------------------------------------------------------
# Axes
# ------------------------------------------------------------

axD.set_xlim(
    -1.45,
    1.62
)

axD.set_xticks([
    -1.0,
    -0.5,
    0,
    0.5,
    1.0
])

axD.set_yticks(
    range(
        len(effect_features)
    )
)

axD.set_yticklabels([
    label
    for feature, label
    in effect_features
])

axD.tick_params(
    axis="y",
    labelsize=8.2
)

axD.set_ylim(
    -0.85,
    len(effect_features) + 1.15
)

axD.set_xlabel(
    "Cliff's δ (Commercial vs Free-range)",
    labelpad=7
)

axD.set_title(
    "D   Integrated nutritional-ecology effect sizes",
    loc="left",
    fontweight="bold",
    pad=8
)


# ------------------------------------------------------------
# Direction labels at top
# ------------------------------------------------------------

top_y = (
    len(effect_features)
    + 0.55
)

axD.text(
    -0.92,
    top_y,
    "← Free-range higher",
    ha="center",
    va="center",
    color=FREE_RANGE_COLOR,
    fontweight="bold",
    fontsize=8.7
)

axD.text(
    0.78,
    top_y,
    "Commercial higher →",
    ha="center",
    va="center",
    color=COMMERCIAL_COLOR,
    fontweight="bold",
    fontsize=8.7
)


# ------------------------------------------------------------
# P-value column heading
# ------------------------------------------------------------

axD.text(
    1.48,
    top_y,
    "Exact P",
    ha="center",
    va="center",
    fontweight="bold",
    fontsize=8.2
)


# ------------------------------------------------------------
# Marker legend — move away from mixed-acid point
# ------------------------------------------------------------

effect_legend = [
    Line2D(
        [0],
        [0],
        marker="D",
        linestyle="None",
        markerfacecolor="grey",
        markeredgecolor="black",
        markersize=6,
        label="Complete 3-vs-3 ordering"
    ),
    Line2D(
        [0],
        [0],
        marker="o",
        linestyle="None",
        markerfacecolor="grey",
        markeredgecolor="black",
        markersize=6,
        label="Farm-level overlap"
    ),
]

axD.legend(
    handles=effect_legend,
    frameon=False,
    loc="upper right",
    bbox_to_anchor=(0.98, 0.23),
    fontsize=7.3
)


# ------------------------------------------------------------
# Minimum exact P-value note
# ------------------------------------------------------------

axD.text(
    0.5,
    -0.13,
    "Minimum attainable two-sided exact P = 0.10 (3 farms/system)",
    transform=axD.transAxes,
    ha="center",
    va="top",
    fontsize=7.3,
    fontstyle="italic"
)


# ============================================================
# SHORT FOOTER
# ============================================================

fig.text(
    0.5,
    0.022,
    (
        "C1–C3: commercial farms; F1–F3: free-range farms. "
        "Negative Cliff's δ indicates higher values in free-range farms; "
        "positive δ indicates higher values in commercial farms."
    ),
    ha="center",
    fontsize=8.5
)


# ============================================================
# MANUAL LAYOUT
# ============================================================

fig.subplots_adjust(
    left=0.13,
    right=0.96,
    top=0.91,
    bottom=0.10
)


# ============================================================
# SAVE
# ============================================================

fig.savefig(
    PNG_FILE,
    dpi=600,
    bbox_inches="tight"
)

fig.savefig(
    PDF_FILE,
    bbox_inches="tight"
)

plt.close(fig)


# ============================================================
# CONSOLE SUMMARY
# ============================================================

print(
    "===== FIGURE 2 REVISED COMPLETE ====="
)

print()

print(
    "HUMAnN pathway PERMANOVA:"
)

print(
    f"Pseudo-F = {OBS_F:.6f}"
)

print(
    f"R2       = {OBS_R2:.6f}"
)

print(
    f"Exact P  = {PERMANOVA_P:.3f}"
)

print()

print(
    "Files:"
)

print(
    PNG_FILE
)

print(
    PDF_FILE
)

print(
    PCOA_SOURCE_FILE
)
