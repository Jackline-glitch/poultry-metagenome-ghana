#!/usr/bin/env python3

import csv
import itertools
import re
import statistics
from pathlib import Path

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

root = Path("results/cazyme/dbcan")

metrics_file = Path(
    "results/cazyme/analysis/dbCAN_sample_metrics.tsv"
)

outfile = Path(
    "results/cazyme/analysis/"
    "plant_cell_wall_CAZyme_composite.tsv"
)

# ---------------------------------------------------------
# Pre-defined biological substrate groups
# ---------------------------------------------------------

plant_cell_wall = {
    "cellulose",
    "xylan",
    "xyloglucan",
    "beta-mannan",
    "pectin",
    "arabinan",
    "arabinogalactan",
    "beta-glucan",
}

comparators = {
    "host_glycan": {
        "host glycan",
    },

    "alpha_glucan": {
        "alpha-glucan",
    },
}

# ---------------------------------------------------------
# Total predicted proteins
# ---------------------------------------------------------

protein_n = {}

with open(metrics_file, newline="") as f:

    reader = csv.DictReader(
        f,
        delimiter="\t"
    )

    for r in reader:

        protein_n[r["Sample"]] = int(
            r["Total_predicted_proteins"]
        )


def split_substrates(text):

    return {
        x.strip().lower()
        for x in re.split(r'[;,|]', text)
        if x.strip() and x.strip() != "-"
    }


def exact_perm(vals):

    observed = abs(
        statistics.mean(
            vals[s] for s in commercial
        )
        -
        statistics.mean(
            vals[s] for s in free_range
        )
    )

    extreme = 0
    total = 0

    for comb in itertools.combinations(
        samples, 3
    ):

        a = set(comb)

        x = [
            vals[s]
            for s in samples
            if s in a
        ]

        y = [
            vals[s]
            for s in samples
            if s not in a
        ]

        diff = abs(
            statistics.mean(x)
            -
            statistics.mean(y)
        )

        if diff >= observed - 1e-12:
            extreme += 1

        total += 1

    return extreme / total


def cliffs_delta(vals):

    gt = 0
    lt = 0

    for c in commercial:
        for f in free_range:

            if vals[c] > vals[f]:
                gt += 1

            elif vals[c] < vals[f]:
                lt += 1

    return (gt - lt) / 9


records = []

for sample in samples:

    overview = (
        root /
        sample /
        "overview.tsv"
    )

    hc_plant = set()
    strict_plant = set()

    hc_host = set()
    hc_alpha = set()

    with open(overview, newline="") as f:

        reader = csv.DictReader(
            f,
            delimiter="\t"
        )

        for r in reader:

            gene = r["Gene ID"]
            rec = r["Recommend Results"].strip()
            substrate = r["Substrate"].strip()

            if rec in ("", "-"):
                continue

            terms = split_substrates(substrate)

            # ---------------------------------------------
            # Plant structural polysaccharides
            # ---------------------------------------------

            if terms & plant_cell_wall:

                hc_plant.add(gene)

                if int(r["#ofTools"]) == 3:
                    strict_plant.add(gene)

            # ---------------------------------------------
            # Contrasting categories
            # ---------------------------------------------

            if terms & comparators["host_glycan"]:
                hc_host.add(gene)

            if terms & comparators["alpha_glucan"]:
                hc_alpha.add(gene)


    nprot = protein_n[sample]

    records.append({
        "Sample": sample,

        "Total_proteins":
            nprot,

        "HC_plant_cell_wall":
            len(hc_plant),

        "HC_plant_per_1000":
            len(hc_plant) / nprot * 1000,

        "Three_tool_plant":
            len(strict_plant),

        "Three_tool_plant_per_1000":
            len(strict_plant) / nprot * 1000,

        "HC_host_glycan":
            len(hc_host),

        "HC_host_glycan_per_1000":
            len(hc_host) / nprot * 1000,

        "HC_alpha_glucan":
            len(hc_alpha),

        "HC_alpha_glucan_per_1000":
            len(hc_alpha) / nprot * 1000,
    })


with open(outfile, "w", newline="") as f:

    writer = csv.DictWriter(
        f,
        fieldnames=records[0].keys(),
        delimiter="\t"
    )

    writer.writeheader()
    writer.writerows(records)


print("===== PLANT CELL-WALL CAZYME COMPOSITE =====")
print()

for r in records:

    print(
        f"{r['Sample']:10s} "
        f"HC={r['HC_plant_cell_wall']:5d} "
        f"HC/1000={r['HC_plant_per_1000']:.4f}  "
        f"3tool={r['Three_tool_plant']:5d} "
        f"3tool/1000={r['Three_tool_plant_per_1000']:.4f}  "
        f"host={r['HC_host_glycan_per_1000']:.4f}  "
        f"alpha_glucan={r['HC_alpha_glucan_per_1000']:.4f}"
    )


print()
print("===== GROUP COMPARISONS =====")
print()

metrics = [
    ("HC plant-cell-wall",
     "HC_plant_per_1000"),

    ("3-tool plant-cell-wall",
     "Three_tool_plant_per_1000"),

    ("Host glycan",
     "HC_host_glycan_per_1000"),

    ("Alpha-glucan",
     "HC_alpha_glucan_per_1000"),
]


for label, key in metrics:

    vals = {
        r["Sample"]: r[key]
        for r in records
    }

    cmean = statistics.mean(
        vals[s] for s in commercial
    )

    fmean = statistics.mean(
        vals[s] for s in free_range
    )

    fold = (
        fmean / cmean
        if cmean > 0
        else float("inf")
    )

    print(
        f"{label:<25s} "
        f"C={cmean:.4f}  "
        f"FR={fmean:.4f}  "
        f"FR/C={fold:.3f}  "
        f"delta={cliffs_delta(vals):+.3f}  "
        f"P={exact_perm(vals):.3f}"
    )


print()
print("Output:")
print(outfile)
