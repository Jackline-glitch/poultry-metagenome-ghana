#!/usr/bin/env python3

import pandas as pd
from pathlib import Path

base = Path("/data/poultry_metagenome/results/taxonomy/metaphlan/rank_tables")
out = Path("/data/poultry_metagenome/results/taxonomy/metaphlan/summaries")
out.mkdir(parents=True, exist_ok=True)

for rank in ["phylum", "genus", "species"]:

    infile = base / f"metaphlan_{rank}.tsv"
    df = pd.read_csv(infile, sep="\t")

    sample_cols = [c for c in df.columns if c != "clade_name"]

    df["mean_abundance"] = df[sample_cols].mean(axis=1)
    df["prevalence_n"] = (df[sample_cols] > 0).sum(axis=1)
    df["prevalence_percent"] = df["prevalence_n"] / len(sample_cols) * 100

    # Terminal taxonomic label for plotting
    df["taxon"] = df["clade_name"].str.split("|").str[-1]
    df["taxon"] = df["taxon"].str.replace(
        rf"^{rank[0]}__", "", regex=True
    )

    df = df.sort_values("mean_abundance", ascending=False)

    df.to_csv(
        out / f"{rank}_ranked_all.tsv",
        sep="\t",
        index=False
    )

    df.head(30).to_csv(
        out / f"{rank}_top30.tsv",
        sep="\t",
        index=False
    )

print("Taxonomic summaries completed.")
