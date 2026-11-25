#!/usr/bin/env python3

import csv
from pathlib import Path

ROOT = Path("results/final_thesis")
TABLE_DIR = ROOT / "tables"
TABLE_DIR.mkdir(parents=True, exist_ok=True)

NUT_FILE = (
    ROOT / "source_data/nutritional_ecology/"
    "nutritional_ecology_group_comparison.tsv"
)

RES_FILE = (
    ROOT / "source_data/resistance_ecology/"
    "resistance_ecology_group_comparison.tsv"
)


def read_table(path):
    with open(path, newline="") as f:
        return {
            r["Feature"]: r
            for r in csv.DictReader(f, delimiter="\t")
        }


def fmt(x, digits=3):
    x = float(x)

    if x == 0:
        return "0"

    if abs(x) >= 100:
        return f"{x:.1f}"

    if abs(x) >= 10:
        return f"{x:.2f}"

    if abs(x) >= 1:
        return f"{x:.3f}"

    return f"{x:.4f}"


def ordering_text(ordering):
    return {
        "FR_gt_Commercial":
            "All free-range farms > all commercial farms",

        "Commercial_gt_FR":
            "All commercial farms > all free-range farms",

        "Overlap":
            "Farm-level distributions overlap",
    }.get(ordering, ordering)


# ============================================================
# TABLE 1: INTEGRATED NUTRITIONAL ECOLOGY
# ============================================================

nut = read_table(NUT_FILE)

nut_specs = [
    (
        "Plant_3tool_per1000",
        "Plant-cell-wall CAZyme composite",
        "CAZymes per 1,000 predicted proteins"
    ),
    (
        "Beta_mannan_per1000",
        "β-mannan-associated CAZymes",
        "CAZymes per 1,000 predicted proteins"
    ),
    (
        "Cellulose_per1000",
        "Cellulose-associated CAZymes",
        "CAZymes per 1,000 predicted proteins"
    ),
    (
        "Xyloglucan_per1000",
        "Xyloglucan-associated CAZymes",
        "CAZymes per 1,000 predicted proteins"
    ),
    (
        "Pectin_per1000",
        "Pectin-associated CAZymes",
        "CAZymes per 1,000 predicted proteins"
    ),
    (
        "Xylan_per1000",
        "Xylan-associated CAZymes",
        "CAZymes per 1,000 predicted proteins"
    ),
    (
        "Host_glycan_per1000",
        "Host-glycan-associated CAZymes",
        "CAZymes per 1,000 predicted proteins"
    ),
    (
        "Alpha_glucan_per1000",
        "α-glucan-associated CAZymes",
        "CAZymes per 1,000 predicted proteins"
    ),
    (
        "PWY5676_AcetylCoA_to_butyrate_CPM",
        "Acetyl-CoA fermentation to butyrate II (PWY-5676)",
        "Characterized MetaCyc CPM"
    ),
    (
        "K00248_ButyrylCoA_dehydrogenase_CPM",
        "Butyryl-CoA dehydrogenase (K00248)",
        "Characterized KO CPM"
    ),
    (
        "K00019_3Hydroxybutyrate_DH_CPM",
        "3-hydroxybutyrate dehydrogenase (K00019)",
        "Characterized KO CPM"
    ),
    (
        "K01899_SuccinylCoA_synthetase_CPM",
        "Succinyl-CoA synthetase α subunit (K01899)",
        "Characterized KO CPM"
    ),
    (
        "Mixed_acid_fermentation_CPM",
        "Mixed-acid fermentation pathway",
        "Characterized MetaCyc CPM"
    ),
    (
        "Comamonas_percent",
        "Comamonas",
        "Relative abundance (%)"
    ),
    (
        "Escherichia_percent",
        "Escherichia",
        "Relative abundance (%)"
    ),
]

nut_rows = []

for feature, label, unit in nut_specs:
    r = nut[feature]

    c = float(r["Commercial_mean"])
    fr = float(r["Free_range_mean"])

    if c > 0:
        fr_c_ratio = fr / c
        ratio = f"{fr_c_ratio:.2f}"
    else:
        ratio = "NA"

    nut_rows.append({
        "Metric": label,
        "Unit": unit,
        "Commercial_mean": fmt(c),
        "Free_range_mean": fmt(fr),
        "FR_to_C_ratio": ratio,
        "Cliffs_delta_C_vs_FR":
            f"{float(r['Cliffs_delta_C_vs_FR']):+.3f}",
        "Exact_two_sided_P":
            f"{float(r['Exact_two_sided_P']):.3f}",
        "Farm_level_pattern":
            ordering_text(r["Complete_ordering"]),
    })


nut_out = (
    TABLE_DIR /
    "Table_integrated_nutritional_ecology.tsv"
)

with open(nut_out, "w", newline="") as f:
    fields = list(nut_rows[0].keys())

    writer = csv.DictWriter(
        f,
        fieldnames=fields,
        delimiter="\t"
    )

    writer.writeheader()
    writer.writerows(nut_rows)


# ============================================================
# TABLE 2: INTEGRATED RESISTANCE ECOLOGY
# ============================================================

res = read_table(RES_FILE)

res_specs = [
    (
        "KMA_ARG_burden_per_million_pairs",
        "Total acquired ARG burden",
        "Normalized depth per million read pairs"
    ),
    (
        "ResFinder_ARG_richness",
        "Acquired ARG richness",
        "Distinct ResFinder ARGs"
    ),
    (
        "Aminoglycoside_burden",
        "Aminoglycoside resistance burden",
        "Normalized depth per million read pairs"
    ),
    (
        "Macrolide_burden",
        "Macrolide resistance burden",
        "Normalized depth per million read pairs"
    ),
    (
        "Tetracycline_burden",
        "Tetracycline resistance burden",
        "Normalized depth per million read pairs"
    ),
    (
        "Beta_lactam_burden",
        "β-lactam resistance burden",
        "Normalized depth per million read pairs"
    ),
    (
        "VFDB_gene_richness",
        "Virulence-gene richness",
        "Distinct VFDB genes"
    ),
    (
        "IS_copies_per_Mb",
        "Insertion-sequence density",
        "Complete IS copies/Mb"
    ),
    (
        "Complete_integrons_per_Mb",
        "Complete-integron density",
        "Complete integrons/Mb"
    ),
    (
        "Total_attC_per_Mb",
        "Integron attC-site density",
        "attC sites/Mb"
    ),
    (
        "PlasmidFinder_replicon_richness",
        "Plasmid replicon richness",
        "Distinct PlasmidFinder replicons"
    ),
    (
        "geNomad_plasmid_sequences_per_Mb",
        "Plasmid-derived sequence density",
        "geNomad plasmid sequences/Mb"
    ),
    (
        "Fraction_ARG_hits_on_plasmid_contigs",
        "ARGs on plasmid-classified contigs",
        "Fraction of ResFinder hits"
    ),
    (
        "Fraction_ARG_hits_IS_linked_le10kb",
        "ARGs linked to IS within ≤10 kb",
        "Fraction of ResFinder hits"
    ),
    (
        "Fraction_ARG_hits_integron_overlap",
        "ARGs overlapping integron structures",
        "Fraction of ResFinder hits"
    ),
    (
        "Provirus_bp_per_Mb",
        "Integrated-provirus sequence burden",
        "Provirus bp/Mb"
    ),
    (
        "ARG_hits_provirus_overlap",
        "Acquired ARGs overlapping proviruses",
        "ARG hits"
    ),
    (
        "mphA_Mrx_plasmid_locus",
        "Plasmid-derived mph(A)-mrx-mphR(A) locus",
        "Proportion of farms with locus"
    ),
]

res_rows = []

for feature, label, unit in res_specs:
    r = res[feature]

    c = float(r["Commercial_mean"])
    fr = float(r["Free_range_mean"])

    if fr > 0:
        c_fr_ratio = c / fr
        ratio = f"{c_fr_ratio:.2f}"
    elif c > 0:
        ratio = "Inf"
    else:
        ratio = "NA"

    res_rows.append({
        "Metric": label,
        "Unit": unit,
        "Commercial_mean": fmt(c),
        "Free_range_mean": fmt(fr),
        "C_to_FR_ratio": ratio,
        "Cliffs_delta_C_vs_FR":
            f"{float(r['Cliffs_delta_C_vs_FR']):+.3f}",
        "Exact_two_sided_P":
            f"{float(r['Exact_two_sided_P']):.3f}",
        "Farm_level_pattern":
            ordering_text(r["Complete_ordering"]),
    })


res_out = (
    TABLE_DIR /
    "Table_integrated_resistance_ecology.tsv"
)

with open(res_out, "w", newline="") as f:
    fields = list(res_rows[0].keys())

    writer = csv.DictWriter(
        f,
        fieldnames=fields,
        delimiter="\t"
    )

    writer.writeheader()
    writer.writerows(res_rows)


# ============================================================
# CONSOLE PREVIEW
# ============================================================

print("===== TABLE 1: INTEGRATED NUTRITIONAL ECOLOGY =====")
print()

for r in nut_rows:
    print(
        f"{r['Metric']:<48s} "
        f"C={r['Commercial_mean']:<8s} "
        f"FR={r['Free_range_mean']:<8s} "
        f"FR/C={r['FR_to_C_ratio']:<5s} "
        f"delta={r['Cliffs_delta_C_vs_FR']} "
        f"P={r['Exact_two_sided_P']}  "
        f"{r['Farm_level_pattern']}"
    )


print()
print("===== TABLE 2: INTEGRATED RESISTANCE ECOLOGY =====")
print()

for r in res_rows:
    print(
        f"{r['Metric']:<48s} "
        f"C={r['Commercial_mean']:<8s} "
        f"FR={r['Free_range_mean']:<8s} "
        f"C/FR={r['C_to_FR_ratio']:<5s} "
        f"delta={r['Cliffs_delta_C_vs_FR']} "
        f"P={r['Exact_two_sided_P']}  "
        f"{r['Farm_level_pattern']}"
    )


print()
print("Files written:")
print(nut_out)
print(res_out)

print()
print(
    "NOTE: With n=3 farms per production system, "
    "the minimum attainable two-sided exact group-comparison "
    "P-value is 0.100. P=0.100 therefore denotes complete "
    "3-vs-3 ordering, not conventional statistical significance."
)
