#!/usr/bin/env python3

import csv
import itertools
import math
import statistics
from pathlib import Path
from collections import defaultdict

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

groups = {
    s: "Commercial" if s.startswith("GHJTC")
    else "Free_range"
    for s in samples
}

outdir = Path(
    "results/integrated_resistance_ecology"
)
outdir.mkdir(parents=True, exist_ok=True)

data = {
    s: {
        "Sample": s,
        "Group": groups[s],
    }
    for s in samples
}


# ============================================================
# 1. RESFINDER ACQUIRED ARG RICHNESS
# ============================================================

src = Path(
    "results/resistome/abricate_resfinder/"
    "resfinder_summary.tsv"
)

with open(src, newline="") as f:

    reader = csv.DictReader(
        f,
        delimiter="\t"
    )

    for r in reader:

        filename = Path(
            r["#FILE"]
        ).name

        sample = filename.split(
            ".resfinder.tsv"
        )[0]

        if sample in data:

            data[sample][
                "ResFinder_ARG_richness"
            ] = int(
                r["NUM_FOUND"]
            )


# ============================================================
# 2. KMA TOTAL QUANTITATIVE ARG BURDEN
#    Sum normalized gene depths per million read pairs
# ============================================================

src = Path(
    "results/resistome/analysis/"
    "KMA_ResFinder_depth_per_million_pairs.tsv"
)

burden = {
    s: 0.0
    for s in samples
}

with open(src, newline="") as f:

    reader = csv.reader(
        f,
        delimiter="\t"
    )

    header = next(reader)

    sample_index = {}

    for s in samples:

        matches = [
            i
            for i, x in enumerate(header)
            if x == s
            or x.startswith(s + "_")
            or s in x
        ]

        if not matches:
            raise RuntimeError(
                f"Could not locate {s} in "
                f"KMA depth matrix header:\n"
                f"{header}"
            )

        sample_index[s] = matches[0]

    for r in reader:

        for s in samples:

            idx = sample_index[s]

            if idx >= len(r):
                continue

            value = r[idx].strip()

            if value in ("", "NA", "NaN"):
                continue

            burden[s] += float(value)


for s in samples:

    data[s][
        "KMA_ARG_burden_per_million_pairs"
    ] = burden[s]


# ============================================================
# 3. KMA RESISTANCE CLASS BURDENS
# ============================================================

class_map = {
    "Aminoglycoside":
        "Aminoglycoside_burden",

    "Macrolide":
        "Macrolide_burden",

    "Tetracycline":
        "Tetracycline_burden",

    "Sulfonamide":
        "Sulfonamide_burden",

    "Beta_lactam":
        "Beta_lactam_burden",
}

src = Path(
    "results/resistome/analysis/"
    "KMA_ResFinder_resistance_class_effects.tsv"
)

with open(src, newline="") as f:

    reader = csv.DictReader(
        f,
        delimiter="\t"
    )

    for r in reader:

        rc = r["Resistance_class"]

        if rc not in class_map:
            continue

        feature = class_map[rc]

        for s in samples:

            data[s][feature] = float(
                r[s]
            )


# ============================================================
# 4. VIRULOME RICHNESS
# ============================================================

src = Path(
    "results/virulome/analysis/"
    "VFDB_sample_gene_richness.tsv"
)

with open(src, newline="") as f:

    reader = csv.DictReader(
        f,
        delimiter="\t"
    )

    for r in reader:

        s = r["Sample"]

        data[s][
            "VFDB_gene_richness"
        ] = int(
            r["VFDB_gene_richness"]
        )


# ============================================================
# 5. ISESCAN MOBILOME METRICS
# ============================================================

src = Path(
    "results/mobilome/analysis/"
    "ISEScan_sample_metrics.tsv"
)

with open(src, newline="") as f:

    reader = csv.DictReader(
        f,
        delimiter="\t"
    )

    for r in reader:

        s = r["Sample"]

        data[s]["IS_copies_per_Mb"] = float(
            r["IS_copies_per_Mb"]
        )

        data[s]["Percent_assembly_IS"] = float(
            r["Percent_assembly_IS"]
        )

        data[s]["IS_family_richness"] = int(
            r["IS_family_richness"]
        )


# ============================================================
# 6. INTEGRONFINDER METRICS
# ============================================================

src = Path(
    "results/mobilome/analysis/"
    "IntegronFinder_sample_metrics.tsv"
)

with open(src, newline="") as f:

    reader = csv.DictReader(
        f,
        delimiter="\t"
    )

    for r in reader:

        s = r["Sample"]

        data[s][
            "Complete_integrons_per_Mb"
        ] = float(
            r["Complete_integrons_per_Mb"]
        )

        data[s][
            "IntI_bearing_per_Mb"
        ] = float(
            r["IntI_bearing_per_Mb"]
        )

        data[s][
            "CALIN_per_Mb"
        ] = float(
            r["CALIN_per_Mb"]
        )

        data[s][
            "Total_attC_per_Mb"
        ] = float(
            r["Total_attC_per_Mb"]
        )


# ============================================================
# 7. PLASMIDFINDER REPLICON RICHNESS
# ============================================================

src = Path(
    "results/mobilome/analysis/"
    "PlasmidFinder_presence_absence_matrix.tsv"
)

replicon_richness = {
    s: 0
    for s in samples
}

with open(src, newline="") as f:

    reader = csv.DictReader(
        f,
        delimiter="\t"
    )

    for r in reader:

        for s in samples:

            try:
                present = float(
                    r[s]
                ) > 0

            except (ValueError, KeyError):
                present = False

            if present:
                replicon_richness[s] += 1


for s in samples:

    data[s][
        "PlasmidFinder_replicon_richness"
    ] = replicon_richness[s]


# ============================================================
# 8. geNomad PLASMID / PROVIRUS METRICS
# ============================================================

src = Path(
    "results/mobilome/analysis/"
    "geNomad_sample_metrics.tsv"
)

with open(src, newline="") as f:

    reader = csv.DictReader(
        f,
        delimiter="\t"
    )

    for r in reader:

        s = r["Sample"]

        data[s][
            "geNomad_plasmid_sequences_per_Mb"
        ] = float(
            r["Plasmid_sequences_per_Mb"]
        )

        data[s][
            "geNomad_plasmid_bp_per_Mb"
        ] = float(
            r["Plasmid_bp_per_Mb"]
        )

        data[s][
            "Proviruses_per_Mb"
        ] = float(
            r["Proviruses_per_Mb"]
        )

        data[s][
            "Provirus_bp_per_Mb"
        ] = float(
            r["Provirus_bp_per_Mb"]
        )

        data[s][
            "Internal_proviruses_per_Mb"
        ] = float(
            r["Internal_proviruses_per_Mb"]
        )


# ============================================================
# 9. ARGs ON geNomad PLASMID-CALL CONTIGS
# ============================================================

src = Path(
    "results/mobilome/analysis/"
    "geNomad_plasmid_ARG_sample_summary.tsv"
)

total_resfinder_hits = {}

with open(src, newline="") as f:

    reader = csv.DictReader(
        f,
        delimiter="\t"
    )

    for r in reader:

        s = r["Sample"]

        total_resfinder_hits[s] = int(
            r["Total_ResFinder_hits"]
        )

        data[s][
            "Plasmid_ARG_hits"
        ] = int(
            r["Plasmid_ARG_hits"]
        )

        data[s][
            "Fraction_ARG_hits_on_plasmid_contigs"
        ] = float(
            r[
                "Fraction_ARG_hits_on_plasmid_contigs"
            ]
        )

        data[s][
            "ARG_bearing_plasmid_contigs"
        ] = int(
            r["ARG_bearing_plasmid_contigs"]
        )


# ============================================================
# 10. ARG–IS CONTEXT
#     Restrict to <=10 kb
# ============================================================

src = Path(
    "results/mobilome/analysis/"
    "ResFinder_ISEScan_same_contig.tsv"
)

is_pairs = defaultdict(int)
is_arg_hits = defaultdict(set)

with open(src, newline="") as f:

    reader = csv.DictReader(
        f,
        delimiter="\t"
    )

    for r in reader:

        s = r["Sample"]

        distance = int(
            float(
                r["ARG_IS_distance_bp"]
            )
        )

        if distance > 10000:
            continue

        is_pairs[s] += 1

        key = (
            r["Contig"],
            r["ARG"],
            r["ARG_start"],
            r["ARG_end"],
        )

        is_arg_hits[s].add(key)


for s in samples:

    n_unique = len(
        is_arg_hits[s]
    )

    data[s][
        "ARG_IS_pairs_le10kb"
    ] = is_pairs[s]

    data[s][
        "Unique_ARG_hits_IS_linked_le10kb"
    ] = n_unique

    denom = total_resfinder_hits.get(
        s, 0
    )

    data[s][
        "Fraction_ARG_hits_IS_linked_le10kb"
    ] = (
        n_unique / denom
        if denom > 0
        else 0.0
    )


# ============================================================
# 11. ARG–INTEGRON CONTEXT
# ============================================================

src = Path(
    "results/mobilome/analysis/"
    "ResFinder_IntegronFinder_context.tsv"
)

integron_hits = defaultdict(set)
complete_integron_hits = defaultdict(set)

with open(src, newline="") as f:

    reader = csv.DictReader(
        f,
        delimiter="\t"
    )

    for r in reader:

        s = r["Sample"]

        if r["Overlap"].upper() != "YES":
            continue

        key = (
            r["Contig"],
            r["ARG"],
            r["ARG_start"],
            r["ARG_end"],
        )

        integron_hits[s].add(key)

        if (
            r["Integron_type"].lower()
            == "complete"
        ):

            complete_integron_hits[s].add(
                key
            )


for s in samples:

    n = len(
        integron_hits[s]
    )

    n_complete = len(
        complete_integron_hits[s]
    )

    data[s][
        "ARG_hits_integron_overlap"
    ] = n

    data[s][
        "ARG_hits_complete_integron"
    ] = n_complete

    denom = total_resfinder_hits.get(
        s, 0
    )

    data[s][
        "Fraction_ARG_hits_integron_overlap"
    ] = (
        n / denom
        if denom > 0
        else 0.0
    )


# ============================================================
# 12. ARG–PROVIRUS CONTEXT
# ============================================================

src = Path(
    "results/mobilome/analysis/"
    "ResFinder_geNomad_provirus_context.tsv"
)

provirus_arg_hits = defaultdict(set)

with open(src, newline="") as f:

    reader = csv.DictReader(
        f,
        delimiter="\t"
    )

    for r in reader:

        s = r["Sample"]

        key = (
            r["Contig"],
            r["ARG"],
            r["ARG_start"],
            r["ARG_end"],
        )

        provirus_arg_hits[s].add(
            key
        )


for s in samples:

    data[s][
        "ARG_hits_provirus_overlap"
    ] = len(
        provirus_arg_hits[s]
    )


# ============================================================
# 13. DIRECT PLASMIDFINDER–ARG SAME-CONTIG LINKAGES
# ============================================================

src = Path(
    "results/mobilome/analysis/"
    "PlasmidFinder_ResFinder_same_contig.tsv"
)

pf_arg_rows = defaultdict(int)
pf_arg_contigs = defaultdict(set)

if src.exists():

    with open(src, newline="") as f:

        reader = csv.DictReader(
            f,
            delimiter="\t"
        )

        for r in reader:

            s = r["Sample"]

            pf_arg_rows[s] += 1

            contig = (
                r.get("Contig")
                or r.get("SEQUENCE")
                or ""
            )

            if contig:
                pf_arg_contigs[s].add(
                    contig
                )


for s in samples:

    data[s][
        "PlasmidFinder_ARG_linkages"
    ] = pf_arg_rows[s]

    data[s][
        "PlasmidFinder_ARG_linked_contigs"
    ] = len(
        pf_arg_contigs[s]
    )


# ============================================================
# 14. mph(A)-Mrx / IS6 LOCUS
# ============================================================

feature_file = Path(
    "results/mobilome/mphA_context/"
    "mphA_three_farm_feature_map.tsv"
)

mphA_contigs = defaultdict(set)
mrx_contigs = defaultdict(set)
is6_contigs = defaultdict(set)

with open(
    feature_file,
    newline=""
) as f:

    reader = csv.DictReader(
        f,
        delimiter="\t"
    )

    for r in reader:

        s = r["Sample"]
        contig = r["Contig"]
        name = r["Name"]

        if (
            name == "mphA"
            or name.startswith("mph(A)")
        ):
            mphA_contigs[s].add(
                contig
            )

        if name == "Mrx":
            mrx_contigs[s].add(
                contig
            )

        if name.startswith("IS6"):
            is6_contigs[s].add(
                contig
            )


# mphA geNomad plasmid evidence
mphA_plasmid_samples = set()

src = Path(
    "results/mobilome/analysis/"
    "ResFinder_geNomad_plasmid_context.tsv"
)

with open(src, newline="") as f:

    reader = csv.DictReader(
        f,
        delimiter="\t"
    )

    for r in reader:

        if r["ARG"].startswith(
            "mph(A)"
        ):

            mphA_plasmid_samples.add(
                r["Sample"]
            )


mph_status = []

for s in samples:

    mph_present = bool(
        mphA_contigs[s]
    )

    mrx_same = bool(
        mphA_contigs[s]
        &
        mrx_contigs[s]
    )

    is6_same = bool(
        mphA_contigs[s]
        &
        is6_contigs[s]
    )

    plasmid = (
        s in mphA_plasmid_samples
    )

    focal_locus = (
        mph_present
        and mrx_same
        and plasmid
    )

    data[s][
        "mphA_present"
    ] = int(
        mph_present
    )

    data[s][
        "mphA_Mrx_same_contig"
    ] = int(
        mrx_same
    )

    data[s][
        "mphA_complete_IS6_same_contig"
    ] = int(
        is6_same
    )

    data[s][
        "mphA_geNomad_plasmid_contig"
    ] = int(
        plasmid
    )

    data[s][
        "mphA_Mrx_plasmid_locus"
    ] = int(
        focal_locus
    )

    mph_status.append({
        "Sample": s,
        "Group": groups[s],
        "mphA_present":
            int(mph_present),
        "Mrx_same_contig":
            int(mrx_same),
        "Complete_IS6_same_contig":
            int(is6_same),
        "geNomad_plasmid_contig":
            int(plasmid),
        "Focal_mphA_Mrx_plasmid_locus":
            int(focal_locus),
    })


# ============================================================
# STATISTICAL FUNCTIONS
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

    return (
        gt - lt
    ) / 9


def rankdata(values):

    indexed = sorted(
        enumerate(values),
        key=lambda x: x[1]
    )

    ranks = [
        0.0
    ] * len(values)

    i = 0

    while i < len(indexed):

        j = i

        while (
            j + 1 < len(indexed)
            and
            indexed[j + 1][1]
            == indexed[i][1]
        ):
            j += 1

        rank = (
            (i + 1) + (j + 1)
        ) / 2

        for k in range(
            i, j + 1
        ):

            ranks[
                indexed[k][0]
            ] = rank

        i = j + 1

    return ranks


def pearson(x, y):

    mx = statistics.mean(x)
    my = statistics.mean(y)

    numerator = sum(
        (a - mx) * (b - my)
        for a, b in zip(x, y)
    )

    dx = math.sqrt(
        sum(
            (a - mx) ** 2
            for a in x
        )
    )

    dy = math.sqrt(
        sum(
            (b - my) ** 2
            for b in y
        )
    )

    if dx == 0 or dy == 0:
        return 0.0

    return numerator / (
        dx * dy
    )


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

    for perm in itertools.permutations(
        y
    ):

        rho = abs(
            spearman(
                x,
                list(perm)
            )
        )

        if (
            rho
            >= observed - 1e-12
        ):
            extreme += 1

        total += 1

    return extreme / total


# ============================================================
# MATRIX
# ============================================================

feature_order = [

    # Resistance burden
    "ResFinder_ARG_richness",
    "KMA_ARG_burden_per_million_pairs",
    "Aminoglycoside_burden",
    "Macrolide_burden",
    "Tetracycline_burden",
    "Sulfonamide_burden",
    "Beta_lactam_burden",

    # Virulome
    "VFDB_gene_richness",

    # IS / integrons
    "IS_copies_per_Mb",
    "Percent_assembly_IS",
    "IS_family_richness",
    "Complete_integrons_per_Mb",
    "IntI_bearing_per_Mb",
    "CALIN_per_Mb",
    "Total_attC_per_Mb",

    # Plasmids / prophages
    "PlasmidFinder_replicon_richness",
    "geNomad_plasmid_sequences_per_Mb",
    "geNomad_plasmid_bp_per_Mb",
    "Proviruses_per_Mb",
    "Provirus_bp_per_Mb",

    # Physical ARG context
    "Plasmid_ARG_hits",
    "Fraction_ARG_hits_on_plasmid_contigs",
    "ARG_bearing_plasmid_contigs",

    "ARG_IS_pairs_le10kb",
    "Unique_ARG_hits_IS_linked_le10kb",
    "Fraction_ARG_hits_IS_linked_le10kb",

    "ARG_hits_integron_overlap",
    "ARG_hits_complete_integron",
    "Fraction_ARG_hits_integron_overlap",

    "ARG_hits_provirus_overlap",

    "PlasmidFinder_ARG_linkages",

    # focal locus
    "mphA_present",
    "mphA_Mrx_same_contig",
    "mphA_complete_IS6_same_contig",
    "mphA_geNomad_plasmid_contig",
    "mphA_Mrx_plasmid_locus",
]


matrix_file = (
    outdir /
    "resistance_ecology_six_farm_matrix.tsv"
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

        writer.writerow({
            k: data[s].get(k, "")
            for k in fields
        })


# ============================================================
# GROUP COMPARISONS
# ============================================================

comparison_features = [

    "ResFinder_ARG_richness",
    "KMA_ARG_burden_per_million_pairs",

    "Aminoglycoside_burden",
    "Macrolide_burden",
    "Tetracycline_burden",
    "Beta_lactam_burden",

    "VFDB_gene_richness",

    "IS_copies_per_Mb",
    "IS_family_richness",

    "Complete_integrons_per_Mb",
    "IntI_bearing_per_Mb",
    "Total_attC_per_Mb",

    "PlasmidFinder_replicon_richness",

    "geNomad_plasmid_sequences_per_Mb",
    "Fraction_ARG_hits_on_plasmid_contigs",

    "Provirus_bp_per_Mb",

    "Fraction_ARG_hits_IS_linked_le10kb",
    "Fraction_ARG_hits_integron_overlap",

    "ARG_hits_provirus_overlap",

    "mphA_Mrx_plasmid_locus",
]

comparisons = []

for feature in comparison_features:

    vals = {
        s: float(
            data[s].get(
                feature, 0
            )
        )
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

    delta = cliffs_delta(
        vals
    )

    p = exact_group_p(
        vals
    )

    if (
        min(
            vals[s]
            for s in commercial
        )
        >
        max(
            vals[s]
            for s in free_range
        )
    ):
        ordering = (
            "Commercial_gt_FR"
        )

    elif (
        min(
            vals[s]
            for s in free_range
        )
        >
        max(
            vals[s]
            for s in commercial
        )
    ):
        ordering = (
            "FR_gt_Commercial"
        )

    else:
        ordering = "Overlap"

    comparisons.append({
        "Feature": feature,
        "Commercial_mean":
            cmean,
        "Free_range_mean":
            fmean,
        "Difference_C_minus_FR":
            cmean - fmean,
        "Cliffs_delta_C_vs_FR":
            delta,
        "Exact_two_sided_P":
            p,
        "Complete_ordering":
            ordering,
    })


comparison_file = (
    outdir /
    "resistance_ecology_group_comparison.tsv"
)

with open(
    comparison_file,
    "w",
    newline=""
) as f:

    writer = csv.DictWriter(
        f,
        fieldnames=
        comparisons[0].keys(),
        delimiter="\t"
    )

    writer.writeheader()
    writer.writerows(
        comparisons
    )


# ============================================================
# EXPLORATORY CROSS-LAYER CORRELATIONS
# ============================================================

anchor = (
    "KMA_ARG_burden_per_million_pairs"
)

corr_targets = [
    "IS_copies_per_Mb",
    "Total_attC_per_Mb",
    "PlasmidFinder_replicon_richness",
    "geNomad_plasmid_sequences_per_Mb",
    "Fraction_ARG_hits_on_plasmid_contigs",
    "Fraction_ARG_hits_IS_linked_le10kb",
    "Fraction_ARG_hits_integron_overlap",
    "Provirus_bp_per_Mb",
    "VFDB_gene_richness",
]

x = [
    data[s][anchor]
    for s in samples
]

correlations = []

for target in corr_targets:

    y = [
        data[s][target]
        for s in samples
    ]

    rho = spearman(
        x, y
    )

    p = exact_spearman_p(
        x, y
    )

    correlations.append({
        "Feature_1":
            anchor,
        "Feature_2":
            target,
        "Spearman_rho":
            rho,
        "Exact_permutation_P":
            p,
    })


corr_file = (
    outdir /
    "resistance_ecology_exploratory_correlations.tsv"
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
    writer.writerows(
        correlations
    )


# ============================================================
# mphA LOCUS STATUS TABLE
# ============================================================

mph_file = (
    outdir /
    "mphA_locus_integrated_status.tsv"
)

with open(
    mph_file,
    "w",
    newline=""
) as f:

    writer = csv.DictWriter(
        f,
        fieldnames=
        mph_status[0].keys(),
        delimiter="\t"
    )

    writer.writeheader()
    writer.writerows(
        mph_status
    )


# ============================================================
# CONSOLE SUMMARY
# ============================================================

print(
    "===== INTEGRATED RESISTANCE ECOLOGY MATRIX ====="
)
print()

for s in samples:

    r = data[s]

    print(
        f"{s:10s} "
        f"{r['Group']:11s} "
        f"ARGrich={r['ResFinder_ARG_richness']:3d}  "
        f"KMA={r['KMA_ARG_burden_per_million_pairs']:.2f}  "
        f"Amino={r['Aminoglycoside_burden']:.2f}  "
        f"Macro={r['Macrolide_burden']:.2f}  "
        f"VFDB={r['VFDB_gene_richness']:2d}  "
        f"IS={r['IS_copies_per_Mb']:.3f}/Mb  "
        f"attC={r['Total_attC_per_Mb']:.3f}/Mb  "
        f"PFrep={r['PlasmidFinder_replicon_richness']:2d}  "
        f"gPlasmid={r['geNomad_plasmid_sequences_per_Mb']:.3f}/Mb  "
        f"ARGplasmid={r['Fraction_ARG_hits_on_plasmid_contigs']:.3f}  "
        f"ARG_IS={r['Fraction_ARG_hits_IS_linked_le10kb']:.3f}  "
        f"ARG_Int={r['Fraction_ARG_hits_integron_overlap']:.3f}  "
        f"ProvirusARG={r['ARG_hits_provirus_overlap']:d}  "
        f"mphLocus={r['mphA_Mrx_plasmid_locus']:d}"
    )


print()
print(
    "===== TARGETED GROUP COMPARISONS ====="
)
print()

for r in comparisons:

    print(
        f"{r['Feature']:<43s} "
        f"C={r['Commercial_mean']:.4f}  "
        f"FR={r['Free_range_mean']:.4f}  "
        f"delta={r['Cliffs_delta_C_vs_FR']:+.3f}  "
        f"P={r['Exact_two_sided_P']:.3f}  "
        f"{r['Complete_ordering']}"
    )


print()
print(
    "===== EXPLORATORY RESISTOME–MOBILOME CORRELATIONS ====="
)
print()

for r in correlations:

    print(
        f"{r['Feature_1']}  vs  "
        f"{r['Feature_2']:<40s} "
        f"rho={r['Spearman_rho']:+.3f}  "
        f"P={r['Exact_permutation_P']:.3f}"
    )


print()
print(
    "===== mph(A) LOCUS STATUS ====="
)
print()

for r in mph_status:

    print(
        f"{r['Sample']:10s} "
        f"mphA={r['mphA_present']}  "
        f"Mrx_same={r['Mrx_same_contig']}  "
        f"complete_IS6_same="
        f"{r['Complete_IS6_same_contig']}  "
        f"plasmid={r['geNomad_plasmid_contig']}  "
        f"focal_locus="
        f"{r['Focal_mphA_Mrx_plasmid_locus']}"
    )


print()
print("Files written:")
print(matrix_file)
print(comparison_file)
print(corr_file)
print(mph_file)
