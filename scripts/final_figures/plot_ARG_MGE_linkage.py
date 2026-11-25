#!/usr/bin/env python3
import os

import csv
import math
import re
from collections import defaultdict
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle


# ============================================================
# PATHS
# ============================================================

PROJECT = Path(os.environ.get("POULTRY_PROJECT", "/data/poultry_metagenome"))

ARG_EFFECT_FILE = (
    PROJECT /
    "results/resistome/analysis/"
    "KMA_ResFinder_ARG_abundance_effects.tsv"
)

ARG_DEPTH_FILE = (
    PROJECT /
    "results/resistome/analysis/"
    "KMA_ResFinder_depth_per_million_pairs.tsv"
)

PLASMID_FILE = (
    PROJECT /
    "results/mobilome/analysis/"
    "ResFinder_geNomad_plasmid_context.tsv"
)

IS_FILE = (
    PROJECT /
    "results/mobilome/analysis/"
    "ResFinder_ISEScan_same_contig.tsv"
)

INTEGRON_FILE = (
    PROJECT /
    "results/mobilome/analysis/"
    "ResFinder_IntegronFinder_context.tsv"
)

REPLICON_FILE = (
    PROJECT /
    "results/mobilome/analysis/"
    "PlasmidFinder_ResFinder_same_contig.tsv"
)

OUTDIR = (
    PROJECT /
    "results/final_thesis/figures"
)

SOURCE_DIR = (
    PROJECT /
    "results/final_thesis/source_data/resistance_ecology"
)

OUTDIR.mkdir(
    parents=True,
    exist_ok=True
)

SOURCE_DIR.mkdir(
    parents=True,
    exist_ok=True
)

PNG = (
    OUTDIR /
    "FigureS2_ARG_MGE_linkage_landscape_v3.png"
)

PDF = (
    OUTDIR /
    "FigureS2_ARG_MGE_linkage_landscape_v3.pdf"
)

SOURCE_OUT = (
    SOURCE_DIR /
    "FigureS2_ARG_MGE_linkage_landscape_source_v3.tsv"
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

short = {
    "GHJTC01A": "C1",
    "GHJTC02A": "C2",
    "GHJTC03A": "C3",
    "GHJTF01A": "F1",
    "GHJTF02A": "F2",
    "GHJTF03A": "F3",
}

COMMERCIAL_COLOR = "#F28E2B"
FREE_RANGE_COLOR = "#2C7BB6"
NEUTRAL = "#777777"

N_GENES = 15


# ============================================================
# STYLE
# ============================================================

mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.size": 9,
    "axes.titlesize": 11,
    "axes.labelsize": 10,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 8,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.facecolor": "white",
})


# ============================================================
# HELPERS
# ============================================================

def normalize_gene(gene):
    """
    Convert assembly ResFinder labels such as:
        mph(A)_2       -> mph(A)
        blaTEM-1B_1    -> blaTEM-1B
        aph(3'')-Ib_5  -> aph(3'')-Ib

    KMA gene labels are already generally in normalized form.
    """

    if gene is None:
        return ""

    gene = gene.strip()

    if not gene:
        return ""

    gene = re.sub(
        r"_\d+$",
        "",
        gene
    )

    return gene


def load_context_samples(
    path,
    mode
):
    """
    Returns:
        gene -> set(samples)

    mode:
        plasmid
        IS
        integron
        replicon
    """

    out = defaultdict(set)

    with open(
        path,
        newline=""
    ) as handle:

        reader = csv.DictReader(
            handle,
            delimiter="\t"
        )

        for row in reader:

            sample = row.get(
                "Sample",
                ""
            ).strip()

            gene = normalize_gene(
                row.get(
                    "ARG",
                    ""
                )
            )

            if (
                not sample
                or
                not gene
            ):
                continue


            # -----------------------------------------------
            # IS: retain only <=10 kb ARG-IS relationships
            # -----------------------------------------------

            if mode == "IS":

                raw_distance = (
                    row.get(
                        "ARG_IS_distance_bp",
                        ""
                    )
                    .strip()
                )

                if not raw_distance:
                    continue

                try:
                    distance = float(
                        raw_distance
                    )
                except ValueError:
                    continue

                if distance > 10000:
                    continue


            # -----------------------------------------------
            # Integron: require actual overlap / containment
            # -----------------------------------------------

            if mode == "integron":

                fully_inside = (
                    row.get(
                        "Fully_inside",
                        ""
                    )
                    .strip()
                    .upper()
                )

                overlap = (
                    row.get(
                        "Overlap",
                        ""
                    )
                    .strip()
                    .upper()
                )

                distance_raw = (
                    row.get(
                        "Distance_bp",
                        ""
                    )
                    .strip()
                )

                distance_zero = False

                if distance_raw:

                    try:
                        distance_zero = (
                            float(
                                distance_raw
                            )
                            == 0
                        )
                    except ValueError:
                        pass


                if not (
                    fully_inside == "YES"
                    or
                    overlap == "YES"
                    or
                    distance_zero
                ):
                    continue


            out[
                gene
            ].add(
                sample
            )

    return out


# ============================================================
# LOAD KMA DEPTH MATRIX
# ============================================================

depth = {}

with open(
    ARG_DEPTH_FILE,
    newline=""
) as handle:

    reader = csv.DictReader(
        handle,
        delimiter="\t"
    )

    for row in reader:

        gene = normalize_gene(
            row[
                "Gene"
            ]
        )

        depth[
            gene
        ] = {
            s:
                float(
                    row[s]
                )
            for s in samples
        }


# ============================================================
# LOAD GENE EFFECT TABLE
# ============================================================

effects = {}

with open(
    ARG_EFFECT_FILE,
    newline=""
) as handle:

    reader = csv.DictReader(
        handle,
        delimiter="\t"
    )

    for row in reader:

        gene = normalize_gene(
            row[
                "Gene"
            ]
        )

        if gene not in depth:
            continue


        vals = [
            depth[
                gene
            ][s]
            for s in samples
        ]


        effects[
            gene
        ] = {

            "Commercial_mean":
                float(
                    row[
                        "Commercial_mean"
                    ]
                ),

            "Free_range_mean":
                float(
                    row[
                        "Free_range_mean"
                    ]
                ),

            "Cliffs_delta":
                float(
                    row[
                        "Cliffs_delta"
                    ]
                ),

            "Exact_P":
                float(
                    row[
                        "Exact_permutation_P"
                    ]
                ),

            "Overall_mean":
                float(
                    np.mean(
                        vals
                    )
                ),

            "Ordering":
                row.get(
                    "Ordering",
                    ""
                ),
        }


# ============================================================
# LOAD MGE CONTEXT
# ============================================================

plasmid_context = load_context_samples(
    PLASMID_FILE,
    "plasmid"
)

is_context = load_context_samples(
    IS_FILE,
    "IS"
)

integron_context = load_context_samples(
    INTEGRON_FILE,
    "integron"
)

replicon_context = load_context_samples(
    REPLICON_FILE,
    "replicon"
)


contexts = {

    "Plasmid":
        plasmid_context,

    "IS <=10 kb":
        is_context,

    "Integron":
        integron_context,

    "Replicon":
        replicon_context,
}


# ============================================================
# SELECT GENES
# ============================================================

# Step 1:
# retain every gene showing complete 3-vs-3 ordering.

complete_genes = [
    gene
    for gene, info
    in effects.items()
    if abs(
        info[
            "Cliffs_delta"
        ]
    ) >= 0.999999
]


# Among complete-ordering genes,
# show higher-abundance genes first.

complete_genes.sort(
    key=lambda g:
        effects[g][
            "Overall_mean"
        ],
    reverse=True
)


selected = list(
    complete_genes
)


# If there were unexpectedly more than N_GENES complete-order genes,
# retain the N_GENES with greatest mean abundance.

if len(
    selected
) > N_GENES:

    selected = selected[
        :N_GENES
    ]


# Step 2:
# fill remaining positions using overall mean KMA abundance.

remaining = [
    gene
    for gene in effects
    if gene not in selected
]


remaining.sort(
    key=lambda g:
        effects[g][
            "Overall_mean"
        ],
    reverse=True
)


for gene in remaining:

    if len(
        selected
    ) >= N_GENES:
        break

    selected.append(
        gene
    )


# ============================================================
# FINAL ROW ORDER
# ============================================================

# Sort displayed genes by overall abundance,
# but retain information on why they were selected.

selected.sort(
    key=lambda g:
        effects[g][
            "Overall_mean"
        ],
    reverse=True
)


selection_reason = {}

for gene in selected:

    if abs(
        effects[
            gene
        ][
            "Cliffs_delta"
        ]
    ) >= 0.999999:

        selection_reason[
            gene
        ] = (
            "Complete_3v3_ordering"
        )

    else:

        selection_reason[
            gene
        ] = (
            "High_overall_abundance"
        )


# reverse for matplotlib:
# most abundant appears at top

plot_genes = list(
    reversed(
        selected
    )
)


# ============================================================
# CONTEXT COUNTS
# ============================================================

def group_context_count(
    gene,
    context_dict,
    target_samples
):

    positive_samples = (
        context_dict.get(
            gene,
            set()
        )
    )

    return sum(
        1
        for s in target_samples
        if s in positive_samples
    )


# ============================================================
# WRITE SOURCE TABLE
# ============================================================

source_fields = [

    "Gene",
    "Selection_reason",

    "Overall_mean_depth_per_million_pairs",

    "Commercial_mean",
    "Free_range_mean",

    "Cliffs_delta_C_vs_FR",
    "Exact_two_sided_P",

    *samples,

    "Plasmid_C",
    "Plasmid_FR",

    "IS_le10kb_C",
    "IS_le10kb_FR",

    "Integron_C",
    "Integron_FR",

    "Replicon_C",
    "Replicon_FR",
]


with open(
    SOURCE_OUT,
    "w",
    newline=""
) as handle:

    writer = csv.DictWriter(
        handle,
        fieldnames=source_fields,
        delimiter="\t"
    )

    writer.writeheader()


    for gene in selected:

        row = {

            "Gene":
                gene,

            "Selection_reason":
                selection_reason[
                    gene
                ],

            "Overall_mean_depth_per_million_pairs":
                effects[
                    gene
                ][
                    "Overall_mean"
                ],

            "Commercial_mean":
                effects[
                    gene
                ][
                    "Commercial_mean"
                ],

            "Free_range_mean":
                effects[
                    gene
                ][
                    "Free_range_mean"
                ],

            "Cliffs_delta_C_vs_FR":
                effects[
                    gene
                ][
                    "Cliffs_delta"
                ],

            "Exact_two_sided_P":
                effects[
                    gene
                ][
                    "Exact_P"
                ],
        }


        for s in samples:

            row[s] = (
                depth[
                    gene
                ][s]
            )


        row[
            "Plasmid_C"
        ] = group_context_count(
            gene,
            plasmid_context,
            commercial
        )

        row[
            "Plasmid_FR"
        ] = group_context_count(
            gene,
            plasmid_context,
            free_range
        )

        row[
            "IS_le10kb_C"
        ] = group_context_count(
            gene,
            is_context,
            commercial
        )

        row[
            "IS_le10kb_FR"
        ] = group_context_count(
            gene,
            is_context,
            free_range
        )

        row[
            "Integron_C"
        ] = group_context_count(
            gene,
            integron_context,
            commercial
        )

        row[
            "Integron_FR"
        ] = group_context_count(
            gene,
            integron_context,
            free_range
        )

        row[
            "Replicon_C"
        ] = group_context_count(
            gene,
            replicon_context,
            commercial
        )

        row[
            "Replicon_FR"
        ] = group_context_count(
            gene,
            replicon_context,
            free_range
        )


        writer.writerow(
            row
        )


# ============================================================
# FIGURE
# ============================================================

fig = plt.figure(
    figsize=(
        19.0,
        10.8
    )
)


gs = fig.add_gridspec(
    1,
    3,
    width_ratios=[
        1.48,
        0.75,
        1.52
    ],
    wspace=0.25
)


axA = fig.add_subplot(
    gs[0, 0]
)

axB = fig.add_subplot(
    gs[0, 1],
    sharey=axA
)

axC = fig.add_subplot(
    gs[0, 2],
    sharey=axA
)


fig.suptitle(
    "Gene-level acquired ARG abundance and mobile-genetic-element context",
    fontsize=17,
    fontweight="bold",
    y=0.965
)


# ============================================================
# PANEL A
# FARM-LEVEL ARG ABUNDANCE BUBBLE MATRIX
# ============================================================

max_depth = max(
    depth[
        gene
    ][s]
    for gene in selected
    for s in samples
)


for y, gene in enumerate(
    plot_genes
):

    for x, s in enumerate(
        samples
    ):

        value = (
            depth[
                gene
            ][s]
        )


        if value <= 0:
            continue


        # sqrt scaling prevents the largest
        # resistance genes dominating visually

        scaled = math.sqrt(
            value
            /
            max_depth
        )

        size = (
            26
            +
            270
            *
            scaled
        )


        colour = (
            COMMERCIAL_COLOR
            if s in commercial
            else
            FREE_RANGE_COLOR
        )


        axA.scatter(
            x,
            y,
            s=size,
            color=colour,
            edgecolor="black",
            linewidth=0.4,
            alpha=0.88
        )


# cell grid

for x in np.arange(
    -0.5,
    len(samples),
    1
):

    axA.axvline(
        x,
        color="#EEEEEE",
        linewidth=0.7,
        zorder=0
    )


for y in np.arange(
    -0.5,
    len(plot_genes),
    1
):

    axA.axhline(
        y,
        color="#EEEEEE",
        linewidth=0.7,
        zorder=0
    )


axA.axvline(
    2.5,
    color="black",
    linewidth=1.1
)


axA.set_xticks(
    range(
        len(samples)
    )
)

axA.set_xticklabels([
    short[s]
    for s in samples
])


axA.set_yticks(
    range(
        len(plot_genes)
    )
)

axA.set_yticklabels(
    plot_genes,
    fontstyle="italic"
)


axA.set_xlim(
    -0.5,
    5.5
)

axA.set_ylim(
    -0.6,
    len(
        plot_genes
    ) - 0.4
)


axA.set_title(
    "A   Farm-level normalized ARG abundance",
    loc="left",
    fontweight="bold",
    pad=28
)


axA.text(
    0.25,
    1.015,
    "Commercial",
    transform=axA.transAxes,
    ha="center",
    fontweight="bold",
    fontsize=9
)

axA.text(
    0.75,
    1.015,
    "Free-range",
    transform=axA.transAxes,
    ha="center",
    fontweight="bold",
    fontsize=9
)


axA.set_xlabel(
    "Farm-level composite metagenome",
    labelpad=8
)


# bubble legend

legend_values = [

    max_depth * 0.05,
    max_depth * 0.25,
    max_depth,
]


bubble_handles = []

for val in legend_values:

    scaled = math.sqrt(
        val
        /
        max_depth
    )

    size = (
        26
        +
        270
        *
        scaled
    )


    bubble_handles.append(

        axA.scatter(
            [],
            [],
            s=size,
            facecolor="white",
            edgecolor="black",
            linewidth=0.5,
            label=f"{val:.1f}"
        )
    )


axA.legend(
    handles=bubble_handles,
    title="Normalized depth per million read pairs",
    frameon=False,
    loc="upper center",
    bbox_to_anchor=(
        0.50,
        -0.105
    ),
    ncol=3,
    fontsize=7,
    title_fontsize=8,
    columnspacing=1.4,
    handletextpad=0.5
)


# ============================================================
# PANEL B
# GENE-LEVEL EFFECT SIZE
# ============================================================

# faint guides make gene rows easier to trace
for y in range(
    len(plot_genes)
):
    axB.axhline(
        y,
        color="#EEEEEE",
        linewidth=0.7,
        zorder=0
    )


axB.axvline(
    0,
    color="black",
    linewidth=0.9,
    zorder=1
)


for y, gene in enumerate(
    plot_genes
):

    delta = effects[
        gene
    ][
        "Cliffs_delta"
    ]

    p = effects[
        gene
    ][
        "Exact_P"
    ]


    complete = (
        abs(
            delta
        )
        >= 0.999999
    )


    marker = (
        "D"
        if complete
        else "o"
    )


    size = (
        55
        if complete
        else 43
    )


    if delta > 0:

        colour = (
            COMMERCIAL_COLOR
        )

    elif delta < 0:

        colour = (
            FREE_RANGE_COLOR
        )

    else:

        colour = NEUTRAL


    axB.scatter(
        delta,
        y,
        marker=marker,
        s=size,
        color=colour,
        edgecolor="black",
        linewidth=0.45,
        zorder=4
    )


    axB.text(
        1.28,
        y,
        f"{p:.2f}",
        ha="center",
        va="center",
        fontsize=7.6
    )


axB.set_xlim(
    -1.15,
    1.43
)

axB.set_xticks([
    -1,
    -0.5,
    0,
    0.5,
    1
])


axB.tick_params(
    axis="y",
    left=False,
    labelleft=False
)


axB.axvline(
    1.13,
    color="#C8C8C8",
    linestyle=":",
    linewidth=0.8
)


axB.text(
    1.28,
    len(plot_genes) - 0.02,
    "Exact P",
    ha="center",
    va="bottom",
    fontweight="bold",
    fontsize=8
)


axB.set_xlabel(
    "Cliff's δ\n"
    "← FR higher     Commercial higher →"
)


axB.set_title(
    "B   Gene-level abundance effect size",
    loc="left",
    fontweight="bold",
    pad=28
)


effect_legend = [

    Line2D(
        [0],
        [0],
        marker="D",
        linestyle="None",
        markerfacecolor="white",
        markeredgecolor="black",
        markersize=6,
        label="Complete 3-vs-3 ordering"
    ),

    Line2D(
        [0],
        [0],
        marker="o",
        linestyle="None",
        markerfacecolor="white",
        markeredgecolor="black",
        markersize=6,
        label="Groups overlap"
    ),
]


axB.legend(
    handles=effect_legend,
    frameon=False,
    loc="upper center",
    bbox_to_anchor=(
        0.50,
        -0.13
    ),
    ncol=1,
    fontsize=7.2,
    handletextpad=0.5
)


axB.spines[
    "top"
].set_visible(
    False
)

axB.spines[
    "right"
].set_visible(
    False
)


# ============================================================
# PANEL C
# MGE CONTEXT PREVALENCE
# ============================================================

context_specs = [

    (
        "geNomad\nplasmid",
        plasmid_context
    ),

    (
        "IS ≤10 kb",
        is_context
    ),

    (
        "Integron",
        integron_context
    ),

    (
        "PlasmidFinder\nreplicon",
        replicon_context
    ),
]


# each context has two subcolumns:
# C then FR

x_labels = []

for label, context in context_specs:

    x_labels.extend([
        "C",
        "FR"
    ])


for y, gene in enumerate(
    plot_genes
):

    xpos = 0


    for context_label, context_dict in context_specs:

        counts = [

            group_context_count(
                gene,
                context_dict,
                commercial
            ),

            group_context_count(
                gene,
                context_dict,
                free_range
            ),
        ]


        for group_index, count in enumerate(
            counts
        ):

            colour = (
                COMMERCIAL_COLOR
                if group_index == 0
                else
                FREE_RANGE_COLOR
            )


            # white for zero;
            # increasingly saturated for 1/3, 2/3, 3/3

            if count == 0:

                facecolor = (
                    "white"
                )

                alpha = 1.0

            else:

                facecolor = colour

                alpha = (
                    0.20
                    +
                    0.23
                    *
                    count
                )


            rect = Rectangle(
                (
                    xpos - 0.43,
                    y - 0.40
                ),
                0.86,
                0.80,
                facecolor=facecolor,
                edgecolor="#B8B8B8",
                linewidth=0.7,
                alpha=alpha
            )


            axC.add_patch(
                rect
            )


            axC.text(
                xpos,
                y,
                f"{count}/3",
                ha="center",
                va="center",
                fontsize=7.3,
                color=(
                    "black"
                    if count < 3
                    else "white"
                ),
                fontweight=(
                    "bold"
                    if count > 0
                    else "normal"
                )
            )


            xpos += 1


# separators between MGE contexts

for pos in [
    1.5,
    3.5,
    5.5
]:

    axC.axvline(
        pos,
        color="black",
        linewidth=0.8
    )


axC.set_xlim(
    -0.5,
    7.5
)

axC.set_ylim(
    -0.6,
    len(plot_genes) - 0.4
)

axC.set_xticks(
    range(8)
)

axC.set_xticklabels(
    x_labels
)


axC.tick_params(
    axis="y",
    left=False,
    labelleft=False
)


# Context group labels

context_centres = [
    0.5,
    2.5,
    4.5,
    6.5
]


for centre, (
    label,
    context
) in zip(
    context_centres,
    context_specs
):

    axC.text(
        centre,
        1.008,
        label,
        transform=axC.get_xaxis_transform(),
        ha="center",
        va="bottom",
        fontsize=8.2,
        fontweight="bold",
        linespacing=0.95,
        clip_on=False
    )


# colour the C/FR tick labels

for index, tick in enumerate(
    axC.get_xticklabels()
):

    if index % 2 == 0:

        tick.set_color(
            COMMERCIAL_COLOR
        )

    else:

        tick.set_color(
            FREE_RANGE_COLOR
        )


axC.set_xlabel(
    "Number of farms with assembly-derived ARG–MGE context",
    labelpad=8
)


axC.set_title(
    "C   Mobile-genetic context prevalence",
    loc="left",
    fontweight="bold",
    pad=46
)


for spine in axC.spines.values():

    spine.set_visible(
        False
    )


# ============================================================
# FOOTER
# ============================================================

fig.text(
    0.5,
    0.022,
    (
        "Genes include all acquired ARGs with complete 3-vs-3 ordering "
        "(Cliff's δ = ±1) plus the highest-abundance remaining genes until "
        "15 genes were represented. Bubble area reflects normalized KMA "
        "read depth per million read pairs.\n"
        "Assembly-derived contexts report farms in which a ResFinder ARG "
        "occurred on a geNomad plasmid-classified contig, within ≤10 kb of "
        "an insertion sequence, overlapping an IntegronFinder structure, "
        "or on the same contig as a PlasmidFinder replicon."
    ),
    ha="center",
    va="bottom",
    fontsize=8.2,
    linespacing=1.35
)


# ============================================================
# LAYOUT
# ============================================================

fig.subplots_adjust(
    left=0.12,
    right=0.975,
    top=0.875,
    bottom=0.195
)


# ============================================================
# SAVE
# ============================================================

fig.savefig(
    PNG,
    dpi=600,
    bbox_inches="tight"
)

fig.savefig(
    PDF,
    bbox_inches="tight"
)

plt.close(
    fig
)


# ============================================================
# CONSOLE SUMMARY
# ============================================================

print(
    "===== ARG-MGE LINKAGE LANDSCAPE V3 COMPLETE ====="
)

print()

print(
    f"Complete-ordering genes found: "
    f"{len(complete_genes)}"
)

print(
    f"Genes displayed: "
    f"{len(selected)}"
)

print()

print(
    "Gene\tSelection\tMean_depth\tDelta\tP\t"
    "Plasmid_C/FR\tIS_C/FR\tIntegron_C/FR\tReplicon_C/FR"
)


for gene in selected:

    print(
        f"{gene}\t"
        f"{selection_reason[gene]}\t"
        f"{effects[gene]['Overall_mean']:.2f}\t"
        f"{effects[gene]['Cliffs_delta']:+.3f}\t"
        f"{effects[gene]['Exact_P']:.3f}\t"
        f"{group_context_count(gene, plasmid_context, commercial)}/"
        f"{group_context_count(gene, plasmid_context, free_range)}\t"
        f"{group_context_count(gene, is_context, commercial)}/"
        f"{group_context_count(gene, is_context, free_range)}\t"
        f"{group_context_count(gene, integron_context, commercial)}/"
        f"{group_context_count(gene, integron_context, free_range)}\t"
        f"{group_context_count(gene, replicon_context, commercial)}/"
        f"{group_context_count(gene, replicon_context, free_range)}"
    )


print()

print(
    "Files:"
)

print(PNG)
print(PDF)
print(SOURCE_OUT)
