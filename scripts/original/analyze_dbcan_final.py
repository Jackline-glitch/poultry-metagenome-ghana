#!/usr/bin/env python3

import csv
import itertools
import re
import statistics
from pathlib import Path
from collections import Counter, defaultdict

samples = [
    ("GHJTC01A", "Commercial"),
    ("GHJTC02A", "Commercial"),
    ("GHJTC03A", "Commercial"),
    ("GHJTF01A", "Free_range"),
    ("GHJTF02A", "Free_range"),
    ("GHJTF03A", "Free_range"),
]

sample_names = [s for s, g in samples]
commercial = sample_names[:3]
free_range = sample_names[3:]

root = Path("results/cazyme/dbcan")
protein_root = Path("results/resistome/prodigal_rgi")
outdir = Path("results/cazyme/analysis")
outdir.mkdir(parents=True, exist_ok=True)

CLASS_RE = re.compile(r'^(GH|GT|PL|CE|AA|CBM)')
FAMILY_RE = re.compile(r'(GH|GT|PL|CE|AA|CBM)[0-9]+')

def count_fasta(path):
    n = 0
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                n += 1
    return n

def exact_perm(vals):
    obs = abs(
        statistics.mean(vals[s] for s in commercial)
        -
        statistics.mean(vals[s] for s in free_range)
    )

    extreme = 0
    total = 0

    for comb in itertools.combinations(sample_names, 3):
        a = set(comb)

        x = [vals[s] for s in sample_names if s in a]
        y = [vals[s] for s in sample_names if s not in a]

        diff = abs(statistics.mean(x) - statistics.mean(y))

        if diff >= obs - 1e-12:
            extreme += 1

        total += 1

    return extreme / total

def cliffs_delta(vals):
    greater = 0
    lower = 0

    for c in commercial:
        for f in free_range:
            if vals[c] > vals[f]:
                greater += 1
            elif vals[c] < vals[f]:
                lower += 1

    return (greater - lower) / 9

sample_metrics = []
class_counts = {}
family_counts = {}
substrate_counts = {}
all_families = set()
all_substrates = set()

for sample, group in samples:

    overview = root / sample / "overview.tsv"

    proteins = (
        protein_root /
        sample /
        "prodigal" /
        f"{sample}.proteins.faa"
    )

    total_proteins = count_fasta(proteins)

    hc_proteins = 0
    three_tool = 0
    substrate_proteins = 0

    classes = Counter()
    families = Counter()
    substrates = Counter()

    with open(overview, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")

        for r in reader:

            rec = r["Recommend Results"].strip()
            tools = int(r["#ofTools"])
            substrate = r["Substrate"].strip()

            # Primary set = recommended/high-confidence proteins
            if rec in ("", "-"):
                continue

            hc_proteins += 1

            if tools == 3:
                three_tool += 1

            # -------------------------------------------------
            # CAZyme families / classes
            # -------------------------------------------------
            fams = FAMILY_RE.findall(rec)

            # re.findall with capturing group returns class only,
            # so use finditer instead
            fam_labels = [
                m.group(0)
                for m in FAMILY_RE.finditer(rec)
            ]

            # Count each family only once per protein
            fam_labels = sorted(set(fam_labels))

            for fam in fam_labels:
                families[fam] += 1
                all_families.add(fam)

                m = CLASS_RE.match(fam)
                if m:
                    classes[m.group(1)] += 1

            # -------------------------------------------------
            # Substrate annotations
            # -------------------------------------------------
            if substrate not in ("", "-"):

                substrate_proteins += 1

                # dbCAN can separate multiple substrate terms
                # using semicolon / comma / pipe
                terms = re.split(r'[;,|]', substrate)

                terms = {
                    x.strip()
                    for x in terms
                    if x.strip() and x.strip() != "-"
                }

                for term in terms:
                    substrates[term] += 1
                    all_substrates.add(term)

    sample_metrics.append({
        "Sample": sample,
        "Group": group,
        "Total_predicted_proteins": total_proteins,
        "High_conf_CAZyme_proteins": hc_proteins,
        "Three_tool_CAZyme_proteins": three_tool,
        "HC_with_substrate": substrate_proteins,
        "HC_CAZyme_fraction":
            hc_proteins / total_proteins,
        "HC_CAZymes_per_1000_proteins":
            hc_proteins / total_proteins * 1000,
    })

    class_counts[sample] = classes
    family_counts[sample] = families
    substrate_counts[sample] = substrates


# ------------------------------------------------------------
# Sample metrics
# ------------------------------------------------------------

sample_file = outdir / "dbCAN_sample_metrics.tsv"

with open(sample_file, "w", newline="") as f:

    writer = csv.DictWriter(
        f,
        fieldnames=sample_metrics[0].keys(),
        delimiter="\t"
    )

    writer.writeheader()
    writer.writerows(sample_metrics)


# ------------------------------------------------------------
# Class matrix
# ------------------------------------------------------------

classes = ["AA", "CBM", "CE", "GH", "GT", "PL"]

class_file = outdir / "dbCAN_class_counts.tsv"
class_norm_file = outdir / "dbCAN_class_per_1000_proteins.tsv"

protein_n = {
    r["Sample"]: r["Total_predicted_proteins"]
    for r in sample_metrics
}

with open(class_file, "w", newline="") as f:

    w = csv.writer(f, delimiter="\t")
    w.writerow(["Class"] + sample_names)

    for cls in classes:
        w.writerow([
            cls,
            *[
                class_counts[s].get(cls, 0)
                for s in sample_names
            ]
        ])

with open(class_norm_file, "w", newline="") as f:

    w = csv.writer(f, delimiter="\t")
    w.writerow(["Class"] + sample_names)

    for cls in classes:
        w.writerow([
            cls,
            *[
                class_counts[s].get(cls, 0)
                / protein_n[s] * 1000
                for s in sample_names
            ]
        ])


# ------------------------------------------------------------
# Family matrix
# ------------------------------------------------------------

family_file = outdir / "dbCAN_family_counts.tsv"
family_norm_file = outdir / "dbCAN_family_per_1000_proteins.tsv"

with open(family_file, "w", newline="") as f:

    w = csv.writer(f, delimiter="\t")
    w.writerow(["Family"] + sample_names)

    for fam in sorted(all_families):
        w.writerow([
            fam,
            *[
                family_counts[s].get(fam, 0)
                for s in sample_names
            ]
        ])

with open(family_norm_file, "w", newline="") as f:

    w = csv.writer(f, delimiter="\t")
    w.writerow(["Family"] + sample_names)

    for fam in sorted(all_families):
        w.writerow([
            fam,
            *[
                family_counts[s].get(fam, 0)
                / protein_n[s] * 1000
                for s in sample_names
            ]
        ])


# ------------------------------------------------------------
# Substrate matrix
# ------------------------------------------------------------

substrate_file = outdir / "dbCAN_substrate_counts.tsv"
substrate_norm_file = outdir / "dbCAN_substrate_per_1000_proteins.tsv"

with open(substrate_file, "w", newline="") as f:

    w = csv.writer(f, delimiter="\t")
    w.writerow(["Substrate"] + sample_names)

    for sub in sorted(all_substrates):
        w.writerow([
            sub,
            *[
                substrate_counts[s].get(sub, 0)
                for s in sample_names
            ]
        ])

with open(substrate_norm_file, "w", newline="") as f:

    w = csv.writer(f, delimiter="\t")
    w.writerow(["Substrate"] + sample_names)

    for sub in sorted(all_substrates):
        w.writerow([
            sub,
            *[
                substrate_counts[s].get(sub, 0)
                / protein_n[s] * 1000
                for s in sample_names
            ]
        ])


# ------------------------------------------------------------
# Overall high-confidence comparison
# ------------------------------------------------------------

hc_vals = {
    r["Sample"]:
        r["HC_CAZymes_per_1000_proteins"]
    for r in sample_metrics
}

print("===== dbCAN SAMPLE METRICS =====")
print()

for r in sample_metrics:

    print(
        f"{r['Sample']:10s} "
        f"proteins={r['Total_predicted_proteins']:7d}  "
        f"HC={r['High_conf_CAZyme_proteins']:5d}  "
        f"HC/1000={r['HC_CAZymes_per_1000_proteins']:.3f}  "
        f"3-tool={r['Three_tool_CAZyme_proteins']:5d}  "
        f"substrate={r['HC_with_substrate']:5d}"
    )

print()
print("===== OVERALL CAZYME COMPARISON =====")

print(
    "Commercial mean HC/1000 proteins = "
    f"{statistics.mean(hc_vals[s] for s in commercial):.3f}"
)

print(
    "Free-range mean HC/1000 proteins = "
    f"{statistics.mean(hc_vals[s] for s in free_range):.3f}"
)

print(
    "Cliff's delta = "
    f"{cliffs_delta(hc_vals):.3f}"
)

print(
    "Exact two-sided P = "
    f"{exact_perm(hc_vals):.3f}"
)


# ------------------------------------------------------------
# Class-level exact comparisons
# ------------------------------------------------------------

print()
print("===== CAZYME CLASS COMPARISONS =====")

class_comparison = []

for cls in classes:

    vals = {
        s:
            class_counts[s].get(cls, 0)
            / protein_n[s] * 1000
        for s in sample_names
    }

    cmean = statistics.mean(
        vals[s] for s in commercial
    )

    fmean = statistics.mean(
        vals[s] for s in free_range
    )

    p = exact_perm(vals)
    delta = cliffs_delta(vals)

    class_comparison.append({
        "Class": cls,
        "Commercial_mean_per_1000":
            cmean,
        "Free_range_mean_per_1000":
            fmean,
        "Cliffs_delta":
            delta,
        "Exact_two_sided_P":
            p,
    })

    print(
        f"{cls:4s} "
        f"C={cmean:.4f}  "
        f"FR={fmean:.4f}  "
        f"delta={delta:.3f}  "
        f"P={p:.3f}"
    )


class_comp_file = (
    outdir /
    "dbCAN_class_group_comparison.tsv"
)

with open(class_comp_file, "w", newline="") as f:

    w = csv.DictWriter(
        f,
        fieldnames=class_comparison[0].keys(),
        delimiter="\t"
    )

    w.writeheader()
    w.writerows(class_comparison)


print()
print("===== MATRIX DIMENSIONS =====")
print("Distinct families =", len(all_families))
print("Distinct substrate terms =", len(all_substrates))

print()
print("Files written:")
for x in [
    sample_file,
    class_file,
    class_norm_file,
    family_file,
    family_norm_file,
    substrate_file,
    substrate_norm_file,
    class_comp_file,
]:
    print(x)
