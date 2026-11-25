#!/usr/bin/env python3

import pandas as pd
import numpy as np
from pathlib import Path

BASE = Path("/data/poultry_metagenome/results/taxonomy/metaphlan")
IN = BASE / "rank_tables"
OUT = BASE / "group_summaries"

OUT.mkdir(parents=True, exist_ok=True)

free_range = [
    "GHJTF01A",
    "GHJTF02A",
    "GHJTF03A"
]

commercial = [
    "GHJTC01A",
    "GHJTC02A",
    "GHJTC03A"
]

prefix = {
    "phylum": "p__",
    "genus": "g__",
    "species": "s__"
}

for rank in ["phylum", "genus", "species"]:

    infile = IN / f"metaphlan_{rank}.tsv"

    print(f"Processing: {infile}")

    df = pd.read_csv(infile, sep="\t")

    # Extract terminal taxon name
    df["taxon"] = df["clade_name"].str.split("|").str[-1]

    df["taxon"] = df["taxon"].str.replace(
        "^" + prefix[rank],
        "",
        regex=True
    )

    # Group means
    df["Free_range_mean"] = df[free_range].mean(axis=1)
    df["Commercial_mean"] = df[commercial].mean(axis=1)

    # Group standard deviations
    df["Free_range_SD"] = df[free_range].std(axis=1)
    df["Commercial_SD"] = df[commercial].std(axis=1)

    # Overall abundance
    df["Overall_mean"] = df[free_range + commercial].mean(axis=1)

    # Prevalence
    df["Prevalence_free_n"] = (df[free_range] > 0).sum(axis=1)
    df["Prevalence_commercial_n"] = (df[commercial] > 0).sum(axis=1)

    df["Prevalence_all_n"] = (
        df[free_range + commercial] > 0
    ).sum(axis=1)

    # Descriptive fold-change only
    pseudocount = 0.001

    df["log2_FC_free_vs_commercial"] = np.log2(
        (df["Free_range_mean"] + pseudocount) /
        (df["Commercial_mean"] + pseudocount)
    )

    # Rank by mean abundance across all six farms
    df = df.sort_values(
        "Overall_mean",
        ascending=False
    )

    outfile = OUT / f"{rank}_group_summary.tsv"

    df.to_csv(
        outfile,
        sep="\t",
        index=False
    )

    print(f"Written: {outfile}")
    print(f"Taxa: {len(df)}")
    print()

print("MetaPhlAn group summaries completed successfully.")
