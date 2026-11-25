#!/usr/bin/env python3

import pandas as pd
import numpy as np
from pathlib import Path

BASE = Path("/data/poultry_metagenome")
INFILE = BASE / "results/taxonomy/metaphlan/diversity/species_relative_abundance_normalized.tsv"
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

df = pd.read_csv(INFILE, sep="\t", index_col=0)

# samples x taxa
X = df[samples].T.astype(float)

# --------------------------------------------------
# Bray-Curtis distance
# --------------------------------------------------

n = len(samples)
D = np.zeros((n, n))

for i in range(n):
    for j in range(n):
        xi = X.iloc[i].values
        xj = X.iloc[j].values

        denominator = np.sum(xi + xj)

        if denominator == 0:
            D[i, j] = 0
        else:
            D[i, j] = (
                np.sum(np.abs(xi - xj)) /
                denominator
            )

distance_df = pd.DataFrame(
    D,
    index=samples,
    columns=samples
)

distance_df.to_csv(
    OUTDIR / "bray_curtis_species.tsv",
    sep="\t"
)

# --------------------------------------------------
# Classical PCoA
# --------------------------------------------------

J = np.eye(n) - np.ones((n, n)) / n

B = -0.5 * J @ (D ** 2) @ J

eigenvalues, eigenvectors = np.linalg.eigh(B)

order = np.argsort(eigenvalues)[::-1]

eigenvalues = eigenvalues[order]
eigenvectors = eigenvectors[:, order]

positive = eigenvalues > 0

positive_eigenvalues = eigenvalues[positive]

variance_explained = (
    positive_eigenvalues /
    positive_eigenvalues.sum() * 100
)

coords = eigenvectors[:, positive] * np.sqrt(
    positive_eigenvalues
)

pcoa = pd.DataFrame({
    "SampleID": samples,
    "ManagementSystem": [groups[s] for s in samples],
    "PCoA1": coords[:, 0],
    "PCoA2": coords[:, 1],
    "PCoA1_variance_percent": variance_explained[0],
    "PCoA2_variance_percent": variance_explained[1]
})

pcoa.to_csv(
    OUTDIR / "bray_curtis_pcoa_species.tsv",
    sep="\t",
    index=False
)

# --------------------------------------------------
# Pairwise distance classification
# --------------------------------------------------

rows = []

for i in range(n):
    for j in range(i + 1, n):

        if groups[samples[i]] == groups[samples[j]]:
            comparison = (
                "Within_free"
                if groups[samples[i]] == "Free-range"
                else "Within_commercial"
            )
        else:
            comparison = "Between_groups"

        rows.append({
            "Sample1": samples[i],
            "Sample2": samples[j],
            "Comparison": comparison,
            "Bray_Curtis": D[i, j]
        })

pairs = pd.DataFrame(rows)

pairs.to_csv(
    OUTDIR / "bray_curtis_pairwise.tsv",
    sep="\t",
    index=False
)

summary = (
    pairs.groupby("Comparison")["Bray_Curtis"]
    .agg(["count", "mean", "median", "min", "max"])
)

summary.to_csv(
    OUTDIR / "bray_curtis_group_summary.tsv",
    sep="\t"
)

print("===== BRAY-CURTIS DISTANCE MATRIX =====")
print(distance_df.round(4))

print("\n===== PCoA =====")
print(pcoa.to_string(index=False))

print("\n===== DISTANCE SUMMARY =====")
print(summary.round(4))

print("\nCompleted successfully.")
