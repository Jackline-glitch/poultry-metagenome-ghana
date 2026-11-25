#!/usr/bin/env python3

import csv
import itertools
import math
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

outdir = Path(
    "results/integrated_nutritional_ecology"
)
outdir.mkdir(parents=True, exist_ok=True)

# ------------------------------------------------------------
# Storage
# ------------------------------------------------------------

data = {
    s: {
        "Sample": s,
        "Group":
            "Commercial"
            if s.startswith("GHJTC")
            else "Free_range"
    }
    for s in samples
}


# ============================================================
# 1. CAZYME PLANT-CELL-WALL COMPOSITE
# ============================================================

src = Path(
    "results/cazyme/analysis/"
    "plant_cell_wall_CAZyme_composite.tsv"
)

with open(src, newline="") as f:

    reader = csv.DictReader(
        f,
        delimiter="\t"
    )

    for r in reader:

        s = r["Sample"]

        data[s]["Plant_HC_per1000"] = float(
            r["HC_plant_per_1000"]
        )

        data[s]["Plant_3tool_per1000"] = float(
            r["Three_tool_plant_per_1000"]
        )

        data[s]["Host_glycan_per1000"] = float(
            r["HC_host_glycan_per_1000"]
        )

        data[s]["Alpha_glucan_per1000"] = float(
            r["HC_alpha_glucan_per_1000"]
        )


# ============================================================
# 2. CAZYME SUBSTRATES
# ============================================================

target_substrates = {
    "beta-mannan":
        "Beta_mannan_per1000",

    "cellulose":
        "Cellulose_per1000",

    "xyloglucan":
        "Xyloglucan_per1000",

    "pectin":
        "Pectin_per1000",

    "xylan":
        "Xylan_per1000",
}

src = Path(
    "results/cazyme/analysis/"
    "dbCAN_substrate_per_1000_proteins.tsv"
)

with open(src, newline="") as f:

    reader = csv.DictReader(
        f,
        delimiter="\t"
    )

    for r in reader:

        substrate = r["Substrate"]

        if substrate not in target_substrates:
            continue

        feature = target_substrates[
            substrate
        ]

        for s in samples:

            data[s][feature] = float(
                r[s]
            )


# ============================================================
# 3. CHARACTERIZED METACYC PATHWAYS
# ============================================================

target_pathways = {
    "PWY-5676":
        "PWY5676_AcetylCoA_to_butyrate_CPM",

    "PWY-5677":
        "PWY5677_Succinate_to_butyrate_CPM",

    "CENTFERM-PWY":
        "CENTFERM_Pyruvate_to_butyrate_CPM",

    "GLUDEG-II-PWY":
        "GLUDEG_Glutamate_to_butyrate_CPM",

    "P163-PWY":
        "P163_Lysine_to_acetate_butyrate_CPM",

    "FERMENTATION-PWY":
        "Mixed_acid_fermentation_CPM",
}

src = Path(
    "results/functional/humann/"
    "analysis_ready/pathways/"
    "pathabundance_metacyc_characterized_cpm.tsv"
)

with open(src, newline="") as f:

    reader = csv.DictReader(
        f,
        delimiter="\t"
    )

    pathway_col = reader.fieldnames[0]

    for r in reader:

        pathway_id = (
            r[pathway_col]
            .split(":", 1)[0]
        )

        if pathway_id not in target_pathways:
            continue

        feature = target_pathways[
            pathway_id
        ]

        for s in samples:

            col = f"{s}_Abundance-CPM"

            data[s][feature] = float(
                r[col]
            )


# ============================================================
# 4. CHARACTERIZED KO CPM
# ============================================================

target_kos = {
    "K00248":
        "K00248_ButyrylCoA_dehydrogenase_CPM",

    "K00019":
        "K00019_3Hydroxybutyrate_DH_CPM",

    "K01899":
        "K01899_SuccinylCoA_synthetase_CPM",
}

src = Path(
    "results/functional/humann/"
    "regrouped/humann_ko_cpm.tsv"
)

with open(src, newline="") as f:

    reader = csv.reader(
        f,
        delimiter="\t"
    )

    header = next(reader)

    ko_samples = [
        x.replace(
            "_Abundance-CPM",
            ""
        )
        for x in header[1:]
    ]

    rows = list(reader)


# characterized denominator
totals = [0.0] * len(ko_samples)

for r in rows:

    feature = r[0]

    if feature in {
        "UNMAPPED",
        "UNGROUPED",
    }:
        continue

    vals = [
        float(x)
        for x in r[1:]
    ]

    for i, x in enumerate(vals):
        totals[i] += x


for r in rows:

    ko = r[0]

    if ko not in target_kos:
        continue

    feature = target_kos[ko]

    vals = [
        float(x)
        for x in r[1:]
    ]

    for i, s in enumerate(
        ko_samples
    ):

        if s not in data:
            continue

        characterized_cpm = (
            vals[i]
            / totals[i]
            * 1_000_000
            if totals[i] > 0
            else 0.0
        )

        data[s][feature] = (
            characterized_cpm
        )


# ============================================================
# 5. METAPHLAN GENUS ABUNDANCE
# ============================================================

target_genera = {
    "Comamonas":
        "Comamonas_percent",

    "Escherichia":
        "Escherichia_percent",
}

src = Path(
    "results/taxonomy/metaphlan/"
    "rank_tables/metaphlan_genus.tsv"
)

for feature in target_genera.values():
    for s in samples:
        data[s][feature] = 0.0


with open(src, newline="") as f:

    reader = csv.DictReader(
        f,
        delimiter="\t"
    )

    for r in reader:

        clade = r["clade_name"]

        for genus, feature in (
            target_genera.items()
        ):

            if clade.endswith(
                f"|g__{genus}"
            ):

                for s in samples:
                    data[s][feature] += float(
                        r[s]
                    )


# ============================================================
# STATISTICS
# ============================================================

def exact_group_p(vals):

    observed = abs(
        statistics.mean(
            vals[s]
            for s in commercial
        )
        -
        statistics.mean(
            vals[s]
            for s in free_range
        )
    )

    extreme = 0
    total = 0

    for comb in itertools.combinations(
        samples,
        3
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


# ------------------------------------------------------------
# Rank / Spearman helpers
# ------------------------------------------------------------

def rankdata(values):

    indexed = sorted(
        enumerate(values),
        key=lambda x: x[1]
    )

    ranks = [0.0] * len(values)

    i = 0

    while i < len(indexed):

        j = i

        while (
            j + 1 < len(indexed)
            and indexed[j + 1][1]
            == indexed[i][1]
        ):
            j += 1

        rank = (
            (i + 1) + (j + 1)
        ) / 2

        for k in range(i, j + 1):
            ranks[indexed[k][0]] = rank

        i = j + 1

    return ranks


def pearson(x, y):

    mx = statistics.mean(x)
    my = statistics.mean(y)

    num = sum(
        (a - mx) * (b - my)
        for a, b in zip(x, y)
    )

    denx = math.sqrt(
        sum(
            (a - mx) ** 2
            for a in x
        )
    )

    deny = math.sqrt(
        sum(
            (b - my) ** 2
            for b in y
        )
    )

    if denx == 0 or deny == 0:
        return 0.0

    return num / (denx * deny)


def spearman(x, y):

    return pearson(
        rankdata(x),
        rankdata(y)
    )


def exact_spearman_p(x, y):

    observed = abs(
        spearman(x, y)
    )

    extreme = 0
    total = 0

    for perm in itertools.permutations(y):

        r = abs(
            spearman(
                x,
                list(perm)
            )
        )

        if r >= observed - 1e-12:
            extreme += 1

        total += 1

    return extreme / total


# ============================================================
# WRITE SIX-FARM MATRIX
# ============================================================

feature_order = [
    "Plant_HC_per1000",
    "Plant_3tool_per1000",
    "Beta_mannan_per1000",
    "Cellulose_per1000",
    "Xyloglucan_per1000",
    "Pectin_per1000",
    "Xylan_per1000",
    "Host_glycan_per1000",
    "Alpha_glucan_per1000",

    "PWY5676_AcetylCoA_to_butyrate_CPM",
    "PWY5677_Succinate_to_butyrate_CPM",
    "CENTFERM_Pyruvate_to_butyrate_CPM",
    "GLUDEG_Glutamate_to_butyrate_CPM",
    "P163_Lysine_to_acetate_butyrate_CPM",
    "Mixed_acid_fermentation_CPM",

    "K00248_ButyrylCoA_dehydrogenase_CPM",
    "K00019_3Hydroxybutyrate_DH_CPM",
    "K01899_SuccinylCoA_synthetase_CPM",

    "Comamonas_percent",
    "Escherichia_percent",
]

matrix_file = (
    outdir /
    "nutritional_ecology_six_farm_matrix.tsv"
)

with open(
    matrix_file,
    "w",
    newline=""
) as f:

    fields = [
        "Sample",
        "Group",
        *feature_order
    ]

    writer = csv.DictWriter(
        f,
        fieldnames=fields,
        delimiter="\t"
    )

    writer.writeheader()

    for s in samples:
        writer.writerow(
            {
                k: data[s].get(k, "")
                for k in fields
            }
        )


# ============================================================
# GROUP COMPARISONS
# ============================================================

comparison = []

for feature in feature_order:

    vals = {
        s: data[s][feature]
        for s in samples
    }

    cmean = statistics.mean(
        vals[s]
        for s in commercial
    )

    fmean = statistics.mean(
        vals[s]
        for s in free_range
    )

    delta = cliffs_delta(vals)
    p = exact_group_p(vals)

    if delta < 0:
        direction = "Free_range"
    elif delta > 0:
        direction = "Commercial"
    else:
        direction = "Equal"

    complete = ""

    if (
        min(vals[s] for s in free_range)
        >
        max(vals[s] for s in commercial)
    ):
        complete = "FR_gt_Commercial"

    elif (
        min(vals[s] for s in commercial)
        >
        max(vals[s] for s in free_range)
    ):
        complete = "Commercial_gt_FR"

    else:
        complete = "Overlap"

    comparison.append({
        "Feature": feature,
        "Commercial_mean": cmean,
        "Free_range_mean": fmean,
        "Difference_C_minus_FR":
            cmean - fmean,
        "Cliffs_delta_C_vs_FR":
            delta,
        "Exact_two_sided_P":
            p,
        "Direction":
            direction,
        "Complete_ordering":
            complete,
    })


comparison_file = (
    outdir /
    "nutritional_ecology_group_comparison.tsv"
)

with open(
    comparison_file,
    "w",
    newline=""
) as f:

    fields = list(
        comparison[0].keys()
    )

    writer = csv.DictWriter(
        f,
        fieldnames=fields,
        delimiter="\t"
    )

    writer.writeheader()
    writer.writerows(comparison)


# ============================================================
# EXPLORATORY CROSS-LAYER CORRELATIONS
# ============================================================

anchor = "Plant_3tool_per1000"

targets = [
    "PWY5676_AcetylCoA_to_butyrate_CPM",
    "K00248_ButyrylCoA_dehydrogenase_CPM",
    "Mixed_acid_fermentation_CPM",
    "Comamonas_percent",
    "Escherichia_percent",
]

x = [
    data[s][anchor]
    for s in samples
]

correlations = []

for target in targets:

    y = [
        data[s][target]
        for s in samples
    ]

    rho = spearman(x, y)
    p = exact_spearman_p(x, y)

    correlations.append({
        "Feature_1": anchor,
        "Feature_2": target,
        "Spearman_rho":
            rho,
        "Exact_permutation_P":
            p,
    })


corr_file = (
    outdir /
    "nutritional_ecology_exploratory_correlations.tsv"
)

with open(
    corr_file,
    "w",
    newline=""
) as f:

    writer = csv.DictWriter(
        f,
        fieldnames=
        correlations[0].keys(),
        delimiter="\t"
    )

    writer.writeheader()
    writer.writerows(correlations)


# ============================================================
# CONSOLE
# ============================================================

print(
    "===== INTEGRATED SIX-FARM MATRIX ====="
)
print()

for s in samples:

    r = data[s]

    print(
        f"{s:10s} "
        f"{r['Group']:11s} "
        f"Plant3={r['Plant_3tool_per1000']:.3f}  "
        f"mannan={r['Beta_mannan_per1000']:.3f}  "
        f"cellulose={r['Cellulose_per1000']:.3f}  "
        f"xyloglucan={r['Xyloglucan_per1000']:.3f}  "
        f"PWY5676={r['PWY5676_AcetylCoA_to_butyrate_CPM']:.1f}  "
        f"K00248={r['K00248_ButyrylCoA_dehydrogenase_CPM']:.1f}  "
        f"mixed={r['Mixed_acid_fermentation_CPM']:.1f}  "
        f"Comamonas={r['Comamonas_percent']:.3f}  "
        f"Escherichia={r['Escherichia_percent']:.3f}"
    )


print()
print(
    "===== TARGETED GROUP COMPARISONS ====="
)
print()

for r in comparison:

    print(
        f"{r['Feature']:<42s} "
        f"C={r['Commercial_mean']:.4f}  "
        f"FR={r['Free_range_mean']:.4f}  "
        f"delta={r['Cliffs_delta_C_vs_FR']:+.3f}  "
        f"P={r['Exact_two_sided_P']:.3f}  "
        f"{r['Complete_ordering']}"
    )


print()
print(
    "===== EXPLORATORY CROSS-LAYER CORRELATIONS ====="
)
print()

for r in correlations:

    print(
        f"{r['Feature_1']}  vs  "
        f"{r['Feature_2']:<38s} "
        f"rho={r['Spearman_rho']:+.3f}  "
        f"P={r['Exact_permutation_P']:.3f}"
    )


print()
print("Files written:")
print(matrix_file)
print(comparison_file)
print(corr_file)
