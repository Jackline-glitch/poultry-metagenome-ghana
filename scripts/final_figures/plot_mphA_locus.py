#!/usr/bin/env python3
import os

import csv
import re
from collections import defaultdict
from pathlib import Path

import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.patches import Polygon, Rectangle
from matplotlib.lines import Line2D


# ============================================================
# PATHS
# ============================================================

PROJECT = Path(os.environ.get("POULTRY_PROJECT", "/data/poultry_metagenome"))

FEATURE_FILE = (
    PROJECT /
    "results/mobilome/mphA_context/"
    "mphA_three_farm_feature_map.tsv"
)

BLAST_FILE = (
    PROJECT /
    "results/mobilome/mphA_context/"
    "mphA_pairwise_blast.tsv"
)

MPHR_FILE = (
    PROJECT /
    "results/mobilome/mphA_context/mphR_check/"
    "candidate_pairwise.tsv"
)

STATUS_FILE = (
    PROJECT /
    "results/final_thesis/source_data/resistance_ecology/"
    "mphA_locus_integrated_status.tsv"
)

OUTDIR = (
    PROJECT /
    "results/final_thesis/figures"
)

SOURCEDIR = (
    PROJECT /
    "results/final_thesis/source_data/resistance_ecology"
)

OUTDIR.mkdir(
    parents=True,
    exist_ok=True
)

SOURCEDIR.mkdir(
    parents=True,
    exist_ok=True
)

PNG = (
    OUTDIR /
    "Figure4_mphA_mrx_mphR_locus_architecture_v2.png"
)

PDF = (
    OUTDIR /
    "Figure4_mphA_mrx_mphR_locus_architecture_v2.pdf"
)

FEATURE_OUT = (
    SOURCEDIR /
    "Figure4_mphA_locus_normalized_features_v2.tsv"
)

CONSERVATION_OUT = (
    SOURCEDIR /
    "Figure4_mphA_locus_conservation_summary_v2.tsv"
)


# ============================================================
# STUDY DESIGN
# ============================================================

sample_order = [
    "GHJTC01A",
    "GHJTC02A",
    "GHJTC03A",
]

short = {
    "GHJTC01A": "C1",
    "GHJTC02A": "C2",
    "GHJTC03A": "C3",
}


# ============================================================
# COLORS
# ============================================================

MPHA_COLOR = "#D55E00"
MRX_COLOR = "#E69F00"
MPHR_COLOR = "#0072B2"
IS6_COLOR = "#555555"
OTHER_COLOR = "#C7C7C7"
CONTIG_COLOR = "#222222"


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

def sample_from_sequence_name(name):

    match = re.match(
        r"^(GHJTC\d{2}A)_",
        name
    )

    if match:
        return match.group(1)

    raise ValueError(
        f"Could not determine sample from {name}"
    )


def candidate_orf_id(sequence_name):

    sample = sample_from_sequence_name(
        sequence_name
    )

    prefix = sample + "_"

    return sequence_name[
        len(prefix):
    ]


def flip_strand(strand):

    if strand == "+":
        return "-"

    if strand == "-":
        return "+"

    return strand


def draw_arrow(
    ax,
    start,
    end,
    y,
    strand,
    color,
    label=None,
    height=0.34,
    edgecolor="black",
    linewidth=0.55,
    label_above=True,
    fontstyle="normal",
    zorder=5,
):

    start = float(start)
    end = float(end)

    if end < start:
        start, end = end, start

    length = end - start

    head = min(
        170,
        max(
            45,
            length * 0.20
        )
    )

    h = height / 2


    if strand == "+":

        if length <= head:

            points = [
                (start, y - h),
                (end, y),
                (start, y + h),
            ]

        else:

            points = [
                (start, y - h),
                (end - head, y - h),
                (end, y),
                (end - head, y + h),
                (start, y + h),
            ]

    else:

        if length <= head:

            points = [
                (end, y - h),
                (start, y),
                (end, y + h),
            ]

        else:

            points = [
                (end, y - h),
                (start + head, y - h),
                (start, y),
                (start + head, y + h),
                (end, y + h),
            ]


    polygon = Polygon(
        points,
        closed=True,
        facecolor=color,
        edgecolor=edgecolor,
        linewidth=linewidth,
        zorder=zorder
    )

    ax.add_patch(
        polygon
    )


    if label:

        midpoint = (
            start + end
        ) / 2

        y_text = (
            y + 0.31
            if label_above
            else
            y - 0.31
        )

        ax.text(
            midpoint,
            y_text,
            label,
            ha="center",
            va=(
                "bottom"
                if label_above
                else
                "top"
            ),
            fontsize=8,
            fontstyle=fontstyle,
            zorder=7
        )


# ============================================================
# READ BLAST DATA
# ============================================================

blast_rows = []

with open(
    BLAST_FILE
) as handle:

    for line in handle:

        if not line.strip():
            continue

        fields = (
            line.rstrip("\n")
            .split("\t")
        )

        if len(fields) < 12:
            continue

        blast_rows.append({
            "query": fields[0],
            "subject": fields[1],
            "identity": float(fields[2]),
            "length": int(fields[3]),
            "qstart": int(fields[6]),
            "qend": int(fields[7]),
            "sstart": int(fields[8]),
            "send": int(fields[9]),
            "evalue": fields[10],
            "bitscore": float(fields[11]),
        })


# ============================================================
# DETERMINE CONTIG LENGTHS
# FROM LONGEST SELF ALIGNMENTS
# ============================================================

contig_lengths = {}


for row in blast_rows:

    if row[
        "query"
    ] != row[
        "subject"
    ]:
        continue

    sample = sample_from_sequence_name(
        row[
            "query"
        ]
    )

    length = row[
        "length"
    ]

    if (
        sample not in contig_lengths
        or
        length > contig_lengths[
            sample
        ]
    ):

        contig_lengths[
            sample
        ] = length


for sample in sample_order:

    if sample not in contig_lengths:

        raise RuntimeError(
            f"Could not infer contig length for {sample}"
        )


# ============================================================
# PAIRWISE LONGEST ALIGNMENTS
# ============================================================

pairwise = {}


for row in blast_rows:

    s1 = sample_from_sequence_name(
        row[
            "query"
        ]
    )

    s2 = sample_from_sequence_name(
        row[
            "subject"
        ]
    )

    if s1 == s2:
        continue

    pair = tuple(
        sorted([
            s1,
            s2
        ])
    )

    if (
        pair not in pairwise
        or
        row["length"]
        >
        pairwise[pair]["length"]
    ):

        pairwise[
            pair
        ] = row


# ============================================================
# mphR(A) CANDIDATE ORFs
# ============================================================

mphr_orfs = set()

protein_cross_hits = []


with open(
    MPHR_FILE
) as handle:

    for line in handle:

        if not line.strip():
            continue

        fields = (
            line.rstrip("\n")
            .split("\t")
        )

        if len(fields) < 12:
            continue

        q = fields[0]
        s = fields[1]

        q_sample = sample_from_sequence_name(
            q
        )

        s_sample = sample_from_sequence_name(
            s
        )

        mphr_orfs.add(
            candidate_orf_id(
                q
            )
        )

        mphr_orfs.add(
            candidate_orf_id(
                s
            )
        )


        if q_sample != s_sample:

            protein_cross_hits.append({
                "identity":
                    float(
                        fields[2]
                    ),

                "length":
                    int(
                        fields[3]
                    ),
            })


protein_identity = min(
    x["identity"]
    for x in protein_cross_hits
)

protein_length = max(
    x["length"]
    for x in protein_cross_hits
)


# ============================================================
# READ FEATURE MAP
# ============================================================

raw_features = defaultdict(
    list
)


with open(
    FEATURE_FILE,
    newline=""
) as handle:

    reader = csv.DictReader(
        handle,
        delimiter="\t"
    )

    for row in reader:

        row["Start"] = int(
            row["Start"]
        )

        row["End"] = int(
            row["End"]
        )

        raw_features[
            row["Sample"]
        ].append(
            row
        )


# ============================================================
# DETERMINE ORIENTATION FROM mphA CDS
# ============================================================

orientation = {}
mphA_oriented_start = {}


for sample in sample_order:

    mphA_rows = [
        row
        for row in raw_features[
            sample
        ]
        if row["Feature"] == "CDS"
        and row["Name"] == "mphA"
    ]


    if len(
        mphA_rows
    ) != 1:

        raise RuntimeError(
            f"Expected one mphA CDS in {sample}"
        )


    mphA = mphA_rows[0]

    orientation[
        sample
    ] = (
        1
        if mphA["Strand"] == "+"
        else -1
    )


    L = contig_lengths[
        sample
    ]


    if orientation[
        sample
    ] == 1:

        oriented_start = mphA[
            "Start"
        ]

    else:

        oriented_start = (
            L
            -
            mphA[
                "End"
            ]
            +
            1
        )


    mphA_oriented_start[
        sample
    ] = oriented_start


# ============================================================
# NORMALIZE ALL FEATURES TO mphA START
# ============================================================

normalized = defaultdict(
    list
)


for sample in sample_order:

    L = contig_lengths[
        sample
    ]

    anchor = mphA_oriented_start[
        sample
    ]


    for row in raw_features[
        sample
    ]:

        start = row[
            "Start"
        ]

        end = row[
            "End"
        ]

        strand = row[
            "Strand"
        ]


        if orientation[
            sample
        ] == 1:

            ostart = start
            oend = end
            ostrand = strand

        else:

            ostart = (
                L - end + 1
            )

            oend = (
                L - start + 1
            )

            ostrand = flip_strand(
                strand
            )


        rstart = (
            ostart - anchor
        )

        rend = (
            oend - anchor
        )


        item = dict(
            row
        )

        item[
            "Oriented_start"
        ] = ostart

        item[
            "Oriented_end"
        ] = oend

        item[
            "Relative_start"
        ] = rstart

        item[
            "Relative_end"
        ] = rend

        item[
            "Oriented_strand"
        ] = ostrand

        normalized[
            sample
        ].append(
            item
        )


# ============================================================
# CONTIG BOUNDARIES IN NORMALIZED COORDINATES
# ============================================================

boundaries = {}


for sample in sample_order:

    L = contig_lengths[
        sample
    ]

    anchor = mphA_oriented_start[
        sample
    ]

    boundaries[
        sample
    ] = (
        1 - anchor,
        L - anchor
    )


# ============================================================
# geNomad STATUS
# ============================================================

status = {}


with open(
    STATUS_FILE,
    newline=""
) as handle:

    reader = csv.DictReader(
        handle,
        delimiter="\t"
    )

    for row in reader:

        status[
            row["Sample"]
        ] = row


for sample in sample_order:

    if int(
        status[
            sample
        ][
            "geNomad_plasmid_contig"
        ]
    ) != 1:

        raise RuntimeError(
            f"{sample} is not marked as geNomad plasmid-derived"
        )


# ============================================================
# WRITE NORMALIZED SOURCE TABLE
# ============================================================

fields = [
    "Sample",
    "Contig",
    "Feature",
    "Name",
    "ORF_ID",
    "Original_start",
    "Original_end",
    "Original_strand",
    "Display_orientation",
    "Relative_start_from_mphA",
    "Relative_end_from_mphA",
    "Display_strand",
]


with open(
    FEATURE_OUT,
    "w",
    newline=""
) as handle:

    writer = csv.DictWriter(
        handle,
        fieldnames=fields,
        delimiter="\t"
    )

    writer.writeheader()


    for sample in sample_order:

        for row in normalized[
            sample
        ]:

            writer.writerow({

                "Sample":
                    sample,

                "Contig":
                    row[
                        "Contig"
                    ],

                "Feature":
                    row[
                        "Feature"
                    ],

                "Name":
                    row[
                        "Name"
                    ],

                "ORF_ID":
                    row[
                        "ORF_ID"
                    ],

                "Original_start":
                    row[
                        "Start"
                    ],

                "Original_end":
                    row[
                        "End"
                    ],

                "Original_strand":
                    row[
                        "Strand"
                    ],

                "Display_orientation":
                    (
                        "forward"
                        if orientation[
                            sample
                        ] == 1
                        else
                        "reverse-complemented"
                    ),

                "Relative_start_from_mphA":
                    row[
                        "Relative_start"
                    ],

                "Relative_end_from_mphA":
                    row[
                        "Relative_end"
                    ],

                "Display_strand":
                    row[
                        "Oriented_strand"
                    ],
            })


# ============================================================
# WRITE CONSERVATION SUMMARY
# ============================================================

with open(
    CONSERVATION_OUT,
    "w",
    newline=""
) as handle:

    writer = csv.writer(
        handle,
        delimiter="\t"
    )

    writer.writerow([
        "Comparison",
        "Alignment_length",
        "Nucleotide_identity_percent",
    ])


    for pair in [
        (
            "GHJTC01A",
            "GHJTC02A"
        ),

        (
            "GHJTC02A",
            "GHJTC03A"
        ),

        (
            "GHJTC01A",
            "GHJTC03A"
        ),
    ]:

        key = tuple(
            sorted(
                pair
            )
        )

        row = pairwise[
            key
        ]

        writer.writerow([
            (
                f"{short[pair[0]]}-"
                f"{short[pair[1]]}"
            ),

            row[
                "length"
            ],

            row[
                "identity"
            ],
        ])


    writer.writerow([
        "mphR(A)_candidate_proteins",
        f"{protein_length}_aa",
        protein_identity,
    ])


# ============================================================
# PREPARE FIGURE
# ============================================================

fig = plt.figure(
    figsize=(
        17,
        8.8
    )
)

gs = fig.add_gridspec(
    1,
    2,
    width_ratios=[
        3.7,
        1.25
    ],
    wspace=0.20
)

axA = fig.add_subplot(
    gs[0, 0]
)

axB = fig.add_subplot(
    gs[0, 1]
)


fig.suptitle(
    "Comparative architecture and conservation of the mph(A)-mrx-mphR(A) resistance locus",
    fontsize=17,
    fontweight="bold",
    y=0.965
)


# ============================================================
# PANEL A
# LOCUS ARCHITECTURE
# ============================================================

ypos = {
    "GHJTC01A": 3.0,
    "GHJTC02A": 2.0,
    "GHJTC03A": 1.0,
}


XMIN = -1100
XMAX = 4450


# ------------------------------------------------------------
# background guide at mph(A) start
# ------------------------------------------------------------

axA.axvline(
    0,
    color="#AAAAAA",
    linestyle=":",
    linewidth=0.9,
    zorder=0
)


# ------------------------------------------------------------
# draw tracks
# ------------------------------------------------------------

for sample in sample_order:

    y = ypos[
        sample
    ]

    left, right = boundaries[
        sample
    ]


    visible_left = max(
        left,
        XMIN
    )

    visible_right = min(
        right,
        XMAX
    )


    axA.plot(
        [
            visible_left,
            visible_right
        ],
        [
            y,
            y
        ],
        color=CONTIG_COLOR,
        linewidth=2.1,
        zorder=1
    )


    # Actual contig boundary ticks
    if left >= XMIN:

        axA.plot(
            [
                left,
                left
            ],
            [
                y - 0.12,
                y + 0.12
            ],
            color=CONTIG_COLOR,
            linewidth=1.2
        )

    else:

        axA.annotate(
            "",
            xy=(
                XMIN,
                y
            ),
            xytext=(
                XMIN + 90,
                y
            ),
            arrowprops=dict(
                arrowstyle="<-",
                color=CONTIG_COLOR,
                lw=1.1
            )
        )


    if right <= XMAX:

        axA.plot(
            [
                right,
                right
            ],
            [
                y - 0.12,
                y + 0.12
            ],
            color=CONTIG_COLOR,
            linewidth=1.2
        )

    else:

        axA.annotate(
            "",
            xy=(
                XMAX,
                y
            ),
            xytext=(
                XMAX - 90,
                y
            ),
            arrowprops=dict(
                arrowstyle="->",
                color=CONTIG_COLOR,
                lw=1.1
            )
        )


    # Identify IS intervals first
    is_intervals = []

    for row in normalized[
        sample
    ]:

        if row[
            "Feature"
        ] == "Insertion_sequence":

            is_intervals.append(
                (
                    min(
                        row[
                            "Relative_start"
                        ],
                        row[
                            "Relative_end"
                        ]
                    ),

                    max(
                        row[
                            "Relative_start"
                        ],
                        row[
                            "Relative_end"
                        ]
                    )
                )
            )


    # -----------------------------------------------
    # Draw non-redundant features
    # -----------------------------------------------

    for row in normalized[
        sample
    ]:

        feature = row[
            "Feature"
        ]

        name = row[
            "Name"
        ]

        start = row[
            "Relative_start"
        ]

        end = row[
            "Relative_end"
        ]

        strand = row[
            "Oriented_strand"
        ]


        # skip separate ResFinder rectangle:
        # mphA CDS already represents the locus
        if feature == "ARG_ResFinder":
            continue


        midpoint = (
            start + end
        ) / 2


        # -------------------------------------------
        # IS6
        # -------------------------------------------

        if feature == "Insertion_sequence":

            draw_arrow(
                axA,
                start,
                end,
                y,
                strand,
                IS6_COLOR,
                label="IS6",
                height=0.37,
                fontstyle="normal"
            )

            continue


        # -------------------------------------------
        # CDS
        # -------------------------------------------

        if feature != "CDS":
            continue


        # mph(A)
        if name == "mphA":

            draw_arrow(
                axA,
                start,
                end,
                y,
                strand,
                MPHA_COLOR,
                label="mph(A)",
                height=0.40,
                fontstyle="italic"
            )

            continue


        # mrx
        if name == "Mrx":

            draw_arrow(
                axA,
                start,
                end,
                y,
                strand,
                MRX_COLOR,
                label="mrx",
                height=0.40,
                fontstyle="italic"
            )

            continue


        # mphR(A) candidate
        if row[
            "ORF_ID"
        ] in mphr_orfs:

            draw_arrow(
                axA,
                start,
                end,
                y,
                strand,
                MPHR_COLOR,
                label="mphR(A)",
                height=0.40,
                fontstyle="italic"
            )

            continue


        # avoid duplicate drawing of CDSs inside IS6
        inside_is = any(
            left_is
            <= midpoint
            <= right_is

            for left_is, right_is
            in is_intervals
        )


        if inside_is:
            continue


        # Other surrounding CDSs
        draw_arrow(
            axA,
            start,
            end,
            y,
            strand,
            OTHER_COLOR,
            label=None,
            height=0.27,
            edgecolor="#777777",
            linewidth=0.45,
            zorder=2
        )


    # -----------------------------------------------
    # Row annotation
    # -----------------------------------------------

    contig = raw_features[
        sample
    ][0][
        "Contig"
    ]


    axA.text(
        XMIN - 105,
        y + 0.07,
        short[
            sample
        ],
        ha="right",
        va="center",
        fontsize=10,
        fontweight="bold"
    )


    axA.text(
        XMIN - 105,
        y - 0.17,
        (
            f"{contig} "
            f"({contig_lengths[sample]:,} bp)\n"
            "geNomad plasmid-derived"
        ),
        ha="right",
        va="top",
        fontsize=7.3,
        color="#555555"
    )


# ============================================================
# C2 CONTIG-BOUNDARY / PARTIAL IS6-HOMOLOGOUS SEGMENT
# ============================================================

c2_right = boundaries[
    "GHJTC02A"
][1]


# Identify the downstream complete IS6 in C1 after orientation.
# The 3,469-bp C1-C2 exact alignment extends from the start
# of the C1 contig through the entire C2 contig. Therefore,
# the portion of the C1 IS6 lying inside that shared interval
# represents IS6-homologous sequence recovered at the C2
# assembly boundary, but not a complete IS6 element.

c1_is6_rows = [
    row
    for row in normalized[
        "GHJTC01A"
    ]
    if row[
        "Feature"
    ] == "Insertion_sequence"
]


if not c1_is6_rows:

    raise RuntimeError(
        "No C1 IS6 feature found."
    )


# C1 contains one complete IS6 in the displayed downstream region.
c1_downstream_is6 = max(
    c1_is6_rows,
    key=lambda row:
        max(
            row[
                "Relative_start"
            ],
            row[
                "Relative_end"
            ]
        )
)


c1_is6_start = min(
    c1_downstream_is6[
        "Relative_start"
    ],
    c1_downstream_is6[
        "Relative_end"
    ]
)


partial_is6_start = c1_is6_start
partial_is6_end = c2_right


partial_is6_length = max(
    0,
    int(
        round(
            partial_is6_end
            -
            partial_is6_start
            +
            1
        )
    )
)


if partial_is6_length > 0:

    y_c2 = ypos[
        "GHJTC02A"
    ]


    # Hatched block distinguishes partial homologous sequence
    # from a complete ISEScan-called IS6 element.

    fragment = Rectangle(
        (
            partial_is6_start,
            y_c2 - 0.18
        ),
        partial_is6_end
        -
        partial_is6_start,
        0.36,
        facecolor="white",
        edgecolor=IS6_COLOR,
        linewidth=1.0,
        hatch="////",
        zorder=6
    )

    axA.add_patch(
        fragment
    )


    fragment_mid = (
        partial_is6_start
        +
        partial_is6_end
    ) / 2


    axA.annotate(
        (
            f"IS6-homologous fragment "
            f"(~{partial_is6_length} bp)\n"
            "at C2 contig boundary"
        ),
        xy=(
            fragment_mid,
            y_c2
        ),
        xytext=(
            3450,
            2.42
        ),
        fontsize=7.5,
        ha="left",
        va="bottom",
        arrowprops=dict(
            arrowstyle="->",
            color="#555555",
            lw=0.8
        )
    )


    axA.text(
        c2_right,
        y_c2 - 0.28,
        "contig end",
        ha="right",
        va="top",
        fontsize=7,
        color="#555555"
    )


# ============================================================
# CONSERVED CORE ANNOTATION
# ============================================================

axA.annotate(
    "",
    xy=(
        -187,
        3.55
    ),
    xytext=(
        3281,
        3.55
    ),
    arrowprops=dict(
        arrowstyle="|-|",
        color="#555555",
        lw=1.1
    )
)


axA.text(
    (
        -187 + 3281
    ) / 2,
    3.61,
    "3,469-bp region at 100% identity across C1, C2 and C3",
    ha="center",
    va="bottom",
    fontsize=8.2,
    fontweight="bold"
)


# ============================================================
# PANEL A AXES
# ============================================================

axA.set_xlim(
    XMIN,
    XMAX
)

axA.set_ylim(
    0.45,
    3.85
)

axA.set_yticks([])

axA.set_xlabel(
    "Position relative to the start of mph(A) CDS (bp)"
)

axA.set_title(
    "A   Comparative locus architecture",
    loc="left",
    fontweight="bold",
    pad=10
)


for spine in [
    "left",
    "right",
    "top"
]:

    axA.spines[
        spine
    ].set_visible(
        False
    )


# ============================================================
# PANEL A LEGEND
# ============================================================

legend_handles = [

    Line2D(
        [0],
        [0],
        color=MPHA_COLOR,
        lw=8,
        label="mph(A)"
    ),

    Line2D(
        [0],
        [0],
        color=MRX_COLOR,
        lw=8,
        label="mrx"
    ),

    Line2D(
        [0],
        [0],
        color=MPHR_COLOR,
        lw=8,
        label="mphR(A)"
    ),

    Line2D(
        [0],
        [0],
        color=IS6_COLOR,
        lw=8,
        label="IS6"
    ),

    Line2D(
        [0],
        [0],
        color=OTHER_COLOR,
        lw=8,
        label="Other CDS"
    ),
]


axA.legend(
    handles=legend_handles,
    frameon=False,
    loc="lower center",
    bbox_to_anchor=(
        0.50,
        -0.20
    ),
    ncol=5
)


# ============================================================
# PANEL B
# CONSERVATION SUMMARY
# ============================================================

comparison_order = [

    (
        "C1–C2",
        (
            "GHJTC01A",
            "GHJTC02A"
        )
    ),

    (
        "C2–C3",
        (
            "GHJTC02A",
            "GHJTC03A"
        )
    ),

    (
        "C1–C3",
        (
            "GHJTC01A",
            "GHJTC03A"
        )
    ),
]


yvals = [
    3,
    2,
    1
]


for y, (
    label,
    pair
) in zip(
    yvals,
    comparison_order
):

    key = tuple(
        sorted(
            pair
        )
    )

    row = pairwise[
        key
    ]

    length = row[
        "length"
    ]

    identity = row[
        "identity"
    ]


    axB.barh(
        y,
        length,
        height=0.42,
        color="#BDBDBD",
        edgecolor="#555555",
        linewidth=0.6
    )


    axB.text(
        length - 100,
        y,
        (
            f"{length:,} bp\n"
            f"{identity:.0f}%"
        ),
        ha="right",
        va="center",
        fontsize=8,
        fontweight="bold"
    )


axB.set_yticks(
    yvals
)

axB.set_yticklabels([
    "C1–C2",
    "C2–C3",
    "C1–C3",
])

axB.set_xlim(
    0,
    4700
)

axB.set_xlabel(
    "Longest exact pairwise nucleotide alignment (bp)"
)

axB.set_title(
    "B   Sequence conservation",
    loc="left",
    fontweight="bold",
    pad=10
)


# Give the three conservation bars their own visual space
# and place the protein/ARG details in a separate summary region.

axB.set_ylim(
    0.0,
    3.55
)


axB.text(
    2350,
    0.30,
    (
        "Additional locus conservation\n"
        f"mphR(A): {protein_length} aa; "
        f"{protein_identity:.0f}% pairwise identity\n"
        "mph(A): 100% ResFinder coverage; "
        "99.67% nucleotide identity in C1, C2 and C3"
    ),
    ha="center",
    va="center",
    fontsize=8.0,
    linespacing=1.35,
    bbox=dict(
        boxstyle="round,pad=0.45",
        facecolor="white",
        edgecolor="#BBBBBB",
        linewidth=0.7
    )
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
# FOOTNOTE
# ============================================================

fig.text(
    0.5,
    0.025,
    (
        "Tracks are re-oriented to place mph(A), mrx and the mphR(A) candidate "
        "in the same transcriptional direction and aligned to the start of the "
        "mph(A) CDS. Feature lengths and positions are drawn from the assembled "
        "contigs. All three focal contigs were classified by geNomad as "
        "plasmid-derived; this does not establish that any contig represents a "
        "complete plasmid. Complete IS6 elements were recovered in C1 and C3."
    ),
    ha="center",
    va="bottom",
    fontsize=8.3
)


# ============================================================
# LAYOUT
# ============================================================

fig.subplots_adjust(
    left=0.15,
    right=0.97,
    top=0.89,
    bottom=0.20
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
    "===== FIGURE 4 LOCUS ARCHITECTURE V2 COMPLETE ====="
)

print()

print(
    "Contig lengths:"
)

for sample in sample_order:

    print(
        f"  {short[sample]}: "
        f"{contig_lengths[sample]:,} bp; "
        f"display orientation="
        f"{'forward' if orientation[sample] == 1 else 'reverse-complemented'}; "
        f"relative boundaries="
        f"{boundaries[sample][0]} to "
        f"{boundaries[sample][1]}"
    )


print()

print(
    "Longest pairwise nucleotide alignments:"
)

for label, pair in comparison_order:

    key = tuple(
        sorted(
            pair
        )
    )

    row = pairwise[
        key
    ]

    print(
        f"  {label}: "
        f"{row['length']:,} bp at "
        f"{row['identity']:.3f}% identity"
    )


print()

print(
    "mphR(A) candidate proteins:"
)

print(
    f"  {protein_length} aa; "
    f"{protein_identity:.3f}% pairwise identity"
)

print()

print(
    "Files:"
)

print(PNG)
print(PDF)
print(FEATURE_OUT)
print(CONSERVATION_OUT)
