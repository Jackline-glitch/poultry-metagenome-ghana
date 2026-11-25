#!/usr/bin/env python3

import csv
import re
import itertools
import statistics
from collections import defaultdict
from pathlib import Path

samples = [
    ("GHJTC01A", "Commercial"),
    ("GHJTC02A", "Commercial"),
    ("GHJTC03A", "Commercial"),
    ("GHJTF01A", "Free_range"),
    ("GHJTF02A", "Free_range"),
    ("GHJTF03A", "Free_range"),
]

sample_names = [x[0] for x in samples]
commercial = sample_names[:3]
free_range = sample_names[3:]

analysis_dir = Path("results/resistome/analysis")

depth_file = analysis_dir / \
    "KMA_ResFinder_depth_per_million_pairs.tsv"

fasta_file = Path(
    "databases/resfinder_2026Mar04/"
    "resfinder_2026Mar04.fasta"
)

# ------------------------------------------------------------
# Parse gene -> drug annotations from ResFinder FASTA headers
# ------------------------------------------------------------

gene_drugs = defaultdict(set)

with open(fasta_file) as f:
    for line in f:

        if not line.startswith(">"):
            continue

        header = line[1:].strip()

        parts = header.split("~~~")

        if len(parts) < 4:
            continue

        raw_gene = parts[1]
        annotation = parts[3]

        gene = re.sub(r"_\d+$", "", raw_gene)

        # Header starts with drug list followed by gene name.
        # Extract text preceding final occurrence of gene label where possible.
        if annotation.endswith(" " + gene):
            drugs = annotation[:-(len(gene) + 1)]
        else:
            drugs = annotation

        for drug in drugs.split(";"):
            drug = drug.strip()

            if drug:
                gene_drugs[gene].add(drug)

# ------------------------------------------------------------
# Drug -> broad resistance-class mapping
# ------------------------------------------------------------

def broad_class(drug):

    d = drug.lower()

    if any(x in d for x in [
        "tetracycline", "doxycycline",
        "minocycline", "tigecycline"
    ]):
        return "Tetracycline"

    if any(x in d for x in [
        "streptomycin", "gentamicin",
        "amikacin", "kanamycin",
        "tobramycin", "neomycin",
        "spectinomycin", "apramycin",
        "netilmicin", "sisomicin",
        "dibekacin", "isepamicin",
        "paromomycin", "ribostamycin",
        "butirosin", "fortimicin",
        "astromicin"
    ]):
        return "Aminoglycoside"

    if any(x in d for x in [
        "erythromycin", "azithromycin",
        "spiramycin", "telithromycin"
    ]):
        return "Macrolide"

    if any(x in d for x in [
        "sulfamethoxazole", "sulfonamide"
    ]):
        return "Sulfonamide"

    if "trimethoprim" in d:
        return "Trimethoprim"

    if any(x in d for x in [
        "amoxicillin", "ampicillin",
        "penicillin", "piperacillin",
        "ticarcillin", "cef",
        "aztreonam", "ertapenem",
        "imipenem", "meropenem"
    ]):
        return "Beta_lactam"

    if any(x in d for x in [
        "chloramphenicol", "florfenicol"
    ]):
        return "Phenicol"

    if any(x in d for x in [
        "ciprofloxacin", "fluoroquinolone",
        "nalidixic"
    ]):
        return "Quinolone"

    if any(x in d for x in [
        "clindamycin", "lincomycin"
    ]):
        return "Lincosamide"

    if any(x in d for x in [
        "linezolid"
    ]):
        return "Oxazolidinone"

    if any(x in d for x in [
        "vancomycin", "teicoplanin"
    ]):
        return "Glycopeptide"

    if any(x in d for x in [
        "tiamulin"
    ]):
        return "Pleuromutilin"

    return "Other"

# ------------------------------------------------------------
# Load normalized gene matrix
# ------------------------------------------------------------

gene_depth = {}

with open(depth_file, newline="") as f:

    reader = csv.DictReader(f, delimiter="\t")

    for r in reader:

        gene = r["Gene"]

        gene_depth[gene] = {
            s: float(r[s])
            for s in sample_names
        }

# ------------------------------------------------------------
# Aggregate to broad classes
#
# A gene can contribute to more than one drug class if its
# resistance annotation spans multiple antimicrobial classes.
# ------------------------------------------------------------

class_depth = defaultdict(
    lambda: defaultdict(float)
)

unclassified = []

for gene, values in gene_depth.items():

    drugs = gene_drugs.get(gene, set())

    classes = {
        broad_class(d)
        for d in drugs
        if broad_class(d) != "Other"
    }

    if not classes:
        unclassified.append(gene)
        continue

    for cls in classes:
        for sample in sample_names:
            class_depth[cls][sample] += values[sample]

# ------------------------------------------------------------
# Exact permutation test
# ------------------------------------------------------------

def exact_perm(values):

    observed = abs(
        statistics.mean(values[s] for s in commercial)
        -
        statistics.mean(values[s] for s in free_range)
    )

    extreme = 0
    total = 0

    for chosen in itertools.combinations(sample_names, 3):

        chosen = set(chosen)

        a = [
            values[s]
            for s in sample_names
            if s in chosen
        ]

        b = [
            values[s]
            for s in sample_names
            if s not in chosen
        ]

        diff = abs(
            statistics.mean(a) -
            statistics.mean(b)
        )

        total += 1

        if diff >= observed - 1e-12:
            extreme += 1

    return extreme / total

def cliffs_delta(a, b):

    gt = 0
    lt = 0

    for x in a:
        for y in b:

            if x > y:
                gt += 1
            elif x < y:
                lt += 1

    return (gt - lt) / (len(a) * len(b))

# ------------------------------------------------------------
# Results
# ------------------------------------------------------------

records = []

for cls in sorted(class_depth):

    values = class_depth[cls]

    cvals = [values[s] for s in commercial]
    fvals = [values[s] for s in free_range]

    cmean = statistics.mean(cvals)
    fmean = statistics.mean(fvals)

    if min(cvals) > max(fvals):
        ordering = "Commercial_complete_order"
    elif max(cvals) < min(fvals):
        ordering = "Free_range_complete_order"
    else:
        ordering = "Overlap"

    records.append({
        "Resistance_class": cls,
        "Commercial_mean": cmean,
        "Free_range_mean": fmean,
        "Difference_C_minus_FR": cmean - fmean,
        "Fold_C_over_FR":
            cmean / fmean if fmean > 0 else float("inf"),
        "Cliffs_delta":
            cliffs_delta(cvals, fvals),
        "Exact_P":
            exact_perm(values),
        "Ordering": ordering,
        **values
    })

records.sort(
    key=lambda r: abs(r["Difference_C_minus_FR"]),
    reverse=True
)

outfile = analysis_dir / \
    "KMA_ResFinder_resistance_class_effects.tsv"

fields = [
    "Resistance_class",
    "Commercial_mean",
    "Free_range_mean",
    "Difference_C_minus_FR",
    "Fold_C_over_FR",
    "Cliffs_delta",
    "Exact_P",
    "Ordering",
] + sample_names

with open(outfile, "w", newline="") as f:

    w = csv.DictWriter(
        f,
        fieldnames=fields,
        delimiter="\t"
    )

    w.writeheader()
    w.writerows(records)

print("===== RESISTANCE-CLASS ABUNDANCE =====")
print()
print(
    "Class\tC_mean\tFR_mean\tDelta\t"
    "Fold\tCliffs_delta\tP\tOrdering"
)

for r in records:

    print(
        f"{r['Resistance_class']}\t"
        f"{r['Commercial_mean']:.3f}\t"
        f"{r['Free_range_mean']:.3f}\t"
        f"{r['Difference_C_minus_FR']:.3f}\t"
        f"{r['Fold_C_over_FR']:.2f}\t"
        f"{r['Cliffs_delta']:.3f}\t"
        f"{r['Exact_P']:.3f}\t"
        f"{r['Ordering']}"
    )

print()
print(
    "Genes lacking usable broad-class annotation:",
    len(unclassified)
)

print("Output:", outfile)
