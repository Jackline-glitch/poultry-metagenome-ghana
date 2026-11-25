#!/usr/bin/env python3

import csv
import statistics
from pathlib import Path

import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.lines import Line2D


# ============================================================
# PATHS
# ============================================================

PROJECT = Path("/data/poultry_metagenome")

MATRIX_FILE = (
    PROJECT /
    "results/final_thesis/source_data/nutritional_ecology/"
    "nutritional_ecology_six_farm_matrix.tsv"
)

COMPARISON_FILE = (
    PROJECT /
    "results/final_thesis/source_data/nutritional_ecology/"
    "nutritional_ecology_group_comparison.tsv"
)

OUTDIR = (
    PROJECT /
    "results/final_thesis/figures"
)

OUTDIR.mkdir(
    parents=True,
    exist_ok=True
)

PNG_FILE = (
    OUTDIR /
    "Figure2_integrated_nutritional_ecology_FINAL.png"
)

PDF_FILE = (
    OUTDIR /
    "Figure2_integrated_nutritional_ecology_FINAL.pdf"
)


# ============================================================
# SAMPLE DESIGN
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
# COLORS — SAME AS FIGURE 1
# ============================================================

COMMERCIAL_COLOR = "#F28E2B"
FREE_RANGE_COLOR = "#2C7BB6"


# ============================================================
# GENERAL STYLE
# ============================================================

mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.size": 10,
    "axes.titlesize": 12,
    "axes.labelsize": 11,
    "xtick.labelsize": 10,
    "ytick.labelsize": 10,
    "legend.fontsize": 9,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.facecolor": "white",
})


# ============================================================
# LOAD SIX-FARM MATRIX
# ============================================================

data = {}

with open(
    MATRIX_FILE,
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

            if key in {
                "Sample",
                "Group"
            }:
                data[sample][key] = value

            else:
                try:
                    data[sample][key] = float(
                        value
                    )
                except:
                    data[sample][key] = 0.0


# ============================================================
# LOAD GROUP COMPARISONS
# ============================================================

comparison = {}

with open(
    COMPARISON_FILE,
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
            "Commercial_mean":
                float(
                    row["Commercial_mean"]
                ),

            "Free_range_mean":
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
# HELPER FUNCTIONS
# ============================================================

def feature_values(feature):

    return [
        data[s][feature]
        for s in samples
    ]


def zscore(values):

    mean = statistics.mean(
        values
    )

    sd = statistics.stdev(
        values
    )

    if sd == 0:
        return [
            0.0
            for _ in values
        ]

    return [
        (x - mean) / sd
        for x in values
    ]


# ============================================================
# FIGURE
# ============================================================

fig = plt.figure(
    figsize=(16, 11)
)

gs = fig.add_gridspec(
    2,
    2,
    height_ratios=[
        1.25,
        1.0
    ],
    width_ratios=[
        1.1,
        0.9
    ],
    hspace=0.42,
    wspace=0.35
)

axA = fig.add_subplot(
    gs[0, :]
)

axB = fig.add_subplot(
    gs[1, 0]
)

axC = fig.add_subplot(
    gs[1, 1]
)


fig.suptitle(
    "Integrated nutritional ecology of commercial and free-range poultry microbiomes",
    fontsize=17,
    fontweight="bold",
    y=0.975
)


# ============================================================
# PANEL A
# INTEGRATED SIX-FARM HEATMAP
# ============================================================

heat_features = [
    (
        "Plant_3tool_per1000",
        "Plant-cell-wall CAZyme composite"
    ),
    (
        "Beta_mannan_per1000",
        "β-mannan-associated CAZymes"
    ),
    (
        "Cellulose_per1000",
        "Cellulose-associated CAZymes"
    ),
    (
        "Xyloglucan_per1000",
        "Xyloglucan-associated CAZymes"
    ),
    (
        "Pectin_per1000",
        "Pectin-associated CAZymes"
    ),
    (
        "PWY5676_AcetylCoA_to_butyrate_CPM",
        "PWY-5676 acetyl-CoA→butyrate"
    ),
    (
        "K00248_ButyrylCoA_dehydrogenase_CPM",
        "K00248 butyryl-CoA dehydrogenase"
    ),
    (
        "K00019_3Hydroxybutyrate_DH_CPM",
        "K00019 3-hydroxybutyrate DH"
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
        "Comamonas relative abundance"
    ),
]


matrix = []

for feature, label in heat_features:

    matrix.append(
        zscore(
            feature_values(
                feature
            )
        )
    )


im = axA.imshow(
    matrix,
    aspect="auto",
    cmap="RdBu_r",
    vmin=-2,
    vmax=2
)


axA.set_xticks(
    range(len(samples))
)

axA.set_xticklabels([
    short_label[s]
    for s in samples
])


axA.set_yticks(
    range(len(heat_features))
)

axA.set_yticklabels([
    label
    for feature, label
    in heat_features
])


axA.set_title(
    "A   Integrated farm-level nutritional functional profile",
    loc="left",
    fontweight="bold",
    pad=18
)


# group divider
axA.axvline(
    2.5,
    color="black",
    linewidth=1.2
)


# system labels above heatmap
axA.text(
    1.0,
    -1.05,
    "Commercial",
    ha="center",
    va="center",
    fontweight="bold",
    fontsize=11
)

axA.text(
    4.0,
    -1.05,
    "Free-range",
    ha="center",
    va="center",
    fontweight="bold",
    fontsize=11
)


cbar = fig.colorbar(
    im,
    ax=axA,
    fraction=0.022,
    pad=0.015
)

cbar.set_label(
    "Within-feature standardized value (z-score)"
)


# ============================================================
# PANEL B
# PLANT-CELL-WALL CAZYME POTENTIAL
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

    c_values = [
        data[s][feature]
        for s in commercial
    ]

    f_values = [
        data[s][feature]
        for s in free_range
    ]


    # Commercial box
    bp_c = axB.boxplot(
        [c_values],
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

    bp_c["boxes"][0].set_facecolor(
        COMMERCIAL_COLOR
    )

    bp_c["boxes"][0].set_alpha(
        0.25
    )

    bp_c["boxes"][0].set_edgecolor(
        COMMERCIAL_COLOR
    )


    # Free-range box
    bp_f = axB.boxplot(
        [f_values],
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

    bp_f["boxes"][0].set_facecolor(
        FREE_RANGE_COLOR
    )

    bp_f["boxes"][0].set_alpha(
        0.25
    )

    bp_f["boxes"][0].set_edgecolor(
        FREE_RANGE_COLOR
    )


    jitter = [
        -0.035,
        0.0,
        0.035
    ]


    # Commercial farm points
    for j, (
        s,
        y
    ) in enumerate(
        zip(
            commercial,
            c_values
        )
    ):

        axB.scatter(
            base - offset
            + jitter[j],
            y,
            s=45,
            marker="s",
            color=COMMERCIAL_COLOR,
            edgecolor="black",
            linewidth=0.4,
            zorder=4
        )


    # Free-range farm points
    for j, (
        s,
        y
    ) in enumerate(
        zip(
            free_range,
            f_values
        )
    ):

        axB.scatter(
            base + offset
            + jitter[j],
            y,
            s=48,
            marker="o",
            color=FREE_RANGE_COLOR,
            edgecolor="black",
            linewidth=0.4,
            zorder=4
        )


axB.set_xticks(
    base_positions
)

axB.set_xticklabels(
    [
        label
        for feature, label
        in cazyme_features
    ]
)

axB.set_ylabel(
    "CAZymes per 1,000 predicted proteins"
)

axB.set_title(
    "B   Structural plant-polysaccharide CAZyme potential",
    loc="left",
    fontweight="bold"
)


legend_handles = [
    Line2D(
        [0],
        [0],
        marker="s",
        linestyle="None",
        markerfacecolor=COMMERCIAL_COLOR,
        markeredgecolor="black",
        markersize=7,
        label="Commercial"
    ),
    Line2D(
        [0],
        [0],
        marker="o",
        linestyle="None",
        markerfacecolor=FREE_RANGE_COLOR,
        markeredgecolor="black",
        markersize=7,
        label="Free-range"
    )
]

axB.legend(
    handles=legend_handles,
    frameon=False,
    loc="upper left"
)


# ============================================================
# PANEL C
# CLIFF'S DELTA EFFECT-SIZE SUMMARY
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


effect_features = list(
    reversed(
        effect_features
    )
)


for y_position, (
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


    # line from zero to effect
    axC.hlines(
        y_position,
        0,
        delta,
        linewidth=1.5,
        color="grey"
    )


    # Complete 3-vs-3 ordering gets filled diamond
    if ordering != "Overlap":

        marker = "D"
        size = 65

    else:

        marker = "o"
        size = 55


    if delta < 0:

        point_color = (
            FREE_RANGE_COLOR
        )

    elif delta > 0:

        point_color = (
            COMMERCIAL_COLOR
        )

    else:

        point_color = "grey"


    axC.scatter(
        delta,
        y_position,
        s=size,
        marker=marker,
        color=point_color,
        edgecolor="black",
        linewidth=0.4,
        zorder=3
    )


    # exact P value
    if delta < 0:

        text_x = (
            delta - 0.05
        )

        ha = "right"

    else:

        text_x = (
            delta + 0.05
        )

        ha = "left"


    axC.text(
        text_x,
        y_position,
        f"P={p_value:.2f}",
        ha=ha,
        va="center",
        fontsize=8
    )


axC.axvline(
    0,
    color="black",
    linewidth=0.9
)

axC.set_xlim(
    -1.35,
    1.35
)

axC.set_xticks([
    -1.0,
    -0.5,
    0,
    0.5,
    1.0
])

axC.set_yticks(
    range(
        len(effect_features)
    )
)

axC.set_yticklabels([
    label
    for feature, label
    in effect_features
])

axC.set_xlabel(
    "Cliff's delta (Commercial vs Free-range)"
)

axC.set_title(
    "C   Direction and magnitude of nutritional-ecology effects",
    loc="left",
    fontweight="bold"
)


axC.text(
    -0.95,
    len(effect_features) - 0.1,
    "← Free-range higher",
    ha="center",
    va="bottom",
    color=FREE_RANGE_COLOR,
    fontweight="bold",
    fontsize=9
)

axC.text(
    0.95,
    len(effect_features) - 0.1,
    "Commercial higher →",
    ha="center",
    va="bottom",
    color=COMMERCIAL_COLOR,
    fontweight="bold",
    fontsize=9
)


# ============================================================
# FOOTER
# ============================================================

fig.text(
    0.5,
    0.022,
    (
        "C1–C3: commercial farms; F1–F3: free-range farms. "
        "Heatmap values are standardized within each feature; "
        "CAZyme values represent encoded functional potential."
    ),
    ha="center",
    fontsize=9
)


# ============================================================
# LAYOUT
# ============================================================

fig.subplots_adjust(
    left=0.15,
    right=0.94,
    top=0.90,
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
    "===== FINAL FIGURE 2 COMPLETE ====="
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

print()

print(
    "Key effect sizes:"
)

for feature, label in [
    (
        "Plant_3tool_per1000",
        "Plant-cell-wall composite"
    ),
    (
        "Beta_mannan_per1000",
        "Beta-mannan"
    ),
    (
        "Cellulose_per1000",
        "Cellulose"
    ),
    (
        "Xyloglucan_per1000",
        "Xyloglucan"
    ),
    (
        "K00248_ButyrylCoA_dehydrogenase_CPM",
        "K00248"
    ),
    (
        "Mixed_acid_fermentation_CPM",
        "Mixed-acid fermentation"
    ),
    (
        "Comamonas_percent",
        "Comamonas"
    ),
]:

    r = comparison[
        feature
    ]

    print(
        f"{label:<30s} "
        f"delta={r['Delta']:+.3f} "
        f"P={r['P']:.3f} "
        f"{r['Ordering']}"
    )
