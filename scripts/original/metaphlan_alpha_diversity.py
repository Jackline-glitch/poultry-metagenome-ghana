#!/usr/bin/env python3

import pandas as pd
import numpy as np
from pathlib import Path

BASE = Path("/data/poultry_metagenome")
INFILE = BASE / "results/taxonomy/metaphlan/rank_tables/metaphlan_species.tsv"
OUTDIR = BASE / "results/taxonomy/metaphlan/diversity"
OUTDIR.mkdir(parents=True, exist_ok=True)

samples = [
    "GHJTF01A",
    "GHJTF02A",
    "GHJTF03A",
    "GHJTC01A",
    "GHJTC02A",
    "GHJTC03A"
]

groups = {
    "GHJTF01A": "Free-range",
    "GHJTF02A": "Free-range",
    "GHJTF03A": "Free-range",
    "GHJTC01A": "Commercial",
    "GHJTC02A": "Commercial",
    "GHJTC03A": "Commercial"
}

df = pd.read_csv(INFILE, sep="\t")

abund = df.set_index("clade_name")[samples].astype(float)

# Remove taxa absent from every sample
abund = abund.loc[(abund > 0).any(axis=1)]

# Show original species-level sums before renormalization
original_sums = abund.sum(axis=0)

print("===== ORIGINAL SPECIES-LEVEL SUMS =====")
for s in samples:
    print(f"{s}\t{original_sums[s]:.6f}")

# Renormalize detected species to 100% within each sample
norm = abund.div(original_sums, axis=1) * 100.0

norm.to_csv(
    OUTDIR / "species_relative_abundance_normalized.tsv",
    sep="\t"
)

print("\n===== NORMALIZED SUMS =====")
for s in samples:
    print(f"{s}\t{norm[s].sum():.6f}")

rows = []

for sample in samples:

    x_percent = norm[sample]

    # Proportions
    p = x_percent / 100.0
    p = p[p > 0]

    richness = len(p)

    # Richness after excluding extremely rare taxa
    richness_001 = int((x_percent >= 0.01).sum())
    richness_01 = int((x_percent >= 0.1).sum())

    shannon = -(p * np.log(p)).sum()

    simpson = 1.0 - (p ** 2).sum()

    pielou = (
        shannon / np.log(richness)
        if richness > 1 else np.nan
    )

    rows.append({
        "SampleID": sample,
        "ManagementSystem": groups[sample],
        "Observed_species": richness,
        "Species_ge_0.01pct": richness_001,
        "Species_ge_0.1pct": richness_01,
        "Shannon": shannon,
        "Simpson_1_D": simpson,
        "Pielou_evenness": pielou
    })

alpha = pd.DataFrame(rows)

alpha.to_csv(
    OUTDIR / "alpha_diversity_species.tsv",
    sep="\t",
    index=False
)

print("\n===== ALPHA DIVERSITY =====")
print(alpha.to_string(index=False))

print("\n===== GROUP DESCRIPTIVE SUMMARY =====")

summary = alpha.groupby("ManagementSystem").agg({
    "Observed_species": ["mean", "median"],
    "Species_ge_0.01pct": ["mean", "median"],
    "Shannon": ["mean", "median"],
    "Simpson_1_D": ["mean", "median"],
    "Pielou_evenness": ["mean", "median"]
})

print(summary)

print("\nCompleted successfully.")
