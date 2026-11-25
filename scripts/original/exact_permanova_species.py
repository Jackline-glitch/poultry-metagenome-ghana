#!/usr/bin/env python3

import pandas as pd
import numpy as np
from itertools import combinations
from pathlib import Path

BASE = Path("/data/poultry_metagenome")
INFILE = BASE / "results/taxonomy/metaphlan/diversity/bray_curtis_species.tsv"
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

observed_free = {
    "GHJTF01A",
    "GHJTF02A",
    "GHJTF03A"
}

Ddf = pd.read_csv(INFILE, sep="\t", index_col=0)
D = Ddf.loc[samples, samples].values.astype(float)

n = len(samples)


def permanova_F(groupA_indices):

    A = set(groupA_indices)
    B = set(range(n)) - A

    # Total sum of squares
    ss_total = sum(
        D[i, j] ** 2
        for i in range(n)
        for j in range(i + 1, n)
    ) / n

    # Within-group sum of squares
    ss_within = 0.0

    for group in [A, B]:

        inds = sorted(group)
        ng = len(inds)

        ss_within += sum(
            D[i, j] ** 2
            for ii, i in enumerate(inds)
            for j in inds[ii + 1:]
        ) / ng

    ss_between = ss_total - ss_within

    df_between = 1
    df_within = n - 2

    ms_between = ss_between / df_between
    ms_within = ss_within / df_within

    F = ms_between / ms_within

    R2 = ss_between / ss_total

    return F, R2, ss_between, ss_within, ss_total


observed_indices = [
    i for i, s in enumerate(samples)
    if s in observed_free
]

obs_F, obs_R2, obs_between, obs_within, obs_total = \
    permanova_F(observed_indices)


# Exhaustive enumeration of all 3-vs-3 assignments
rows = []

for comb in combinations(range(n), 3):

    F, R2, ssb, ssw, sst = permanova_F(comb)

    groupA = [samples[i] for i in comb]

    rows.append({
        "GroupA": ",".join(groupA),
        "Pseudo_F": F,
        "R2": R2
    })

perm = pd.DataFrame(rows)

# Exact permutation P value
p_exact = (perm["Pseudo_F"] >= obs_F - 1e-12).mean()

perm.to_csv(
    OUTDIR / "exact_permanova_all_assignments.tsv",
    sep="\t",
    index=False
)

summary = pd.DataFrame([{
    "Observed_Pseudo_F": obs_F,
    "R2": obs_R2,
    "Exact_P": p_exact,
    "Number_of_assignments": len(perm),
    "SS_between": obs_between,
    "SS_within": obs_within,
    "SS_total": obs_total
}])

summary.to_csv(
    OUTDIR / "exact_permanova_species.tsv",
    sep="\t",
    index=False
)

print("===== EXACT PERMANOVA =====")
print()
print(f"Pseudo-F:              {obs_F:.6f}")
print(f"R²:                    {obs_R2:.6f}")
print(f"Exact permutation P:   {p_exact:.6f}")
print(f"Assignments tested:    {len(perm)}")
print()
print("NOTE:")
print("Only 20 possible 3-vs-3 label assignments exist.")
print("Inference is therefore necessarily limited.")
