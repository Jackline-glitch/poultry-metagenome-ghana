#!/usr/bin/env python3

import csv
import math
import itertools
import statistics
from pathlib import Path
from collections import defaultdict

import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.lines import Line2D

# ============================================================
# Paths
# ============================================================

PROJECT = Path("/data/poultry_metagenome")

GENUS_FILE = PROJECT / "results/taxonomy/metaphlan/rank_tables/metaphlan_genus.tsv"
ALPHA_FILE = PROJECT / "results/taxonomy/metaphlan/diversity/alpha_diversity_species.tsv"
PCOA_FILE = PROJECT / "results/taxonomy/metaphlan/diversity/bray_curtis_pcoa_species.tsv"
PERMANOVA_FILE = PROJECT / "results/taxonomy/metaphlan/diversity/exact_permanova_species.tsv"

OUTDIR = PROJECT / "results/final_thesis/figures"
OUTDIR.mkdir(parents=True, exist_ok=True)

SOURCEDIR = PROJECT / "results/final_thesis/source_data/taxonomy"
SOURCEDIR.mkdir(parents=True, exist_ok=True)

OUTPNG = OUTDIR / "Figure1_taxonomic_composition_diversity_top30_boxplot_polygon.png"
OUTPDF = OUTDIR / "Figure1_taxonomic_composition_diversity_top30_boxplot_polygon.pdf"
OUTTSV = SOURCEDIR / "Figure1_top30_genera_plus_other.tsv"

# ============================================================
# Samples and labels
# ============================================================

samples = [
    "GHJTC01A", "GHJTC02A", "GHJTC03A",
    "GHJTF01A", "GHJTF02A", "GHJTF03A"
]

commercial = ["GHJTC01A", "GHJTC02A", "GHJTC03A"]
free_range = ["GHJTF01A", "GHJTF02A", "GHJTF03A"]

short_label = {
    "GHJTC01A": "C1",
    "GHJTC02A": "C2",
    "GHJTC03A": "C3",
    "GHJTF01A": "F1",
    "GHJTF02A": "F2",
    "GHJTF03A": "F3",
}

group_label = {
    "GHJTC01A": "Commercial",
    "GHJTC02A": "Commercial",
    "GHJTC03A": "Commercial",
    "GHJTF01A": "Free-range",
    "GHJTF02A": "Free-range",
    "GHJTF03A": "Free-range",
}

# ============================================================
# General style
# ============================================================

mpl.rcParams.update({
    "font.size": 11,
    "axes.titlesize": 14,
    "axes.labelsize": 12,
    "axes.titleweight": "bold",
    "figure.titlesize": 18,
    "figure.titleweight": "bold",
    "legend.fontsize": 9,
    "font.family": "sans-serif",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

commercial_color = "#2C7BB6"
free_range_color = "#F28E2B"

# ============================================================
# Helper functions
# ============================================================

def read_tsv_dict(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def clean_taxon(x):
    x = x.strip()
    # Keep last field if MetaPhlAn taxonomic string
    if "|" in x:
        x = x.split("|")[-1]
    # Remove common prefixes
    for prefix in ("g__", "s__", "p__", "f__", "o__", "c__", "k__"):
        if x.startswith(prefix):
            x = x[len(prefix):]
    if x == "" or x.endswith("__"):
        return "Unclassified"
    return x

def exact_two_sided_p(value_map, group1, group2):
    obs = abs(
        statistics.mean(value_map[s] for s in group1)
        -
        statistics.mean(value_map[s] for s in group2)
    )

    all_samples = list(value_map.keys())
    extreme = 0
    total = 0

    for combo in itertools.combinations(all_samples, len(group1)):
        combo = set(combo)
        other = [s for s in all_samples if s not in combo]

        diff = abs(
            statistics.mean(value_map[s] for s in combo)
            -
            statistics.mean(value_map[s] for s in other)
        )

        if diff >= obs - 1e-12:
            extreme += 1
        total += 1

    return extreme / total

def add_bracket(ax, x1, x2, y, h, text, fs=12):
    ax.plot([x1, x1, x2, x2], [y, y+h, y+h, y], lw=1.2, c="black")
    ax.text((x1+x2)/2, y+h + 0.02*(ax.get_ylim()[1]-ax.get_ylim()[0]),
            text, ha="center", va="bottom", fontsize=fs)

def polygon_order(points):
    cx = sum(x for x, y in points) / len(points)
    cy = sum(y for x, y in points) / len(points)
    return sorted(points, key=lambda p: math.atan2(p[1]-cy, p[0]-cx))

# ============================================================
# Load genus abundance table
# ============================================================

abundance = defaultdict(lambda: {s: 0.0 for s in samples})

with open(GENUS_FILE, newline="") as f:
    reader = csv.reader(f, delimiter="\t")
    header = next(reader)

    sample_idx = {}
    for s in samples:
        if s not in header:
            raise ValueError(f"Sample {s} not found in genus file header.")
        sample_idx[s] = header.index(s)

    for row in reader:
        if not row:
            continue
        taxon = clean_taxon(row[0])

        for s in samples:
            try:
                val = float(row[sample_idx[s]])
            except:
                val = 0.0
            abundance[taxon][s] += val

# Detect if abundances are fractions rather than percentages
sample_totals = [sum(abundance[t][s] for t in abundance) for s in samples]
median_total = statistics.median(sample_totals)

if median_total <= 2:
    for taxon in abundance:
        for s in samples:
            abundance[taxon][s] *= 100.0

# Select top 30 genera by mean abundance
mean_abundance = {
    taxon: statistics.mean(abundance[taxon][s] for s in samples)
    for taxon in abundance
}

top30 = [
    x[0] for x in
    sorted(mean_abundance.items(), key=lambda kv: kv[1], reverse=True)[:30]
]

plot_taxa = top30 + ["Other"]

plot_table = {taxon: {s: 0.0 for s in samples} for taxon in plot_taxa}

for taxon in top30:
    for s in samples:
        plot_table[taxon][s] = abundance[taxon][s]

for s in samples:
    plot_table["Other"][s] = 100.0 - sum(plot_table[t][s] for t in top30)

# Write source data table
with open(OUTTSV, "w", newline="") as out:
    w = csv.writer(out, delimiter="\t")
    w.writerow(["Genus"] + samples + ["Mean_percent"])
    for taxon in plot_taxa:
        vals = [plot_table[taxon][s] for s in samples]
        w.writerow([taxon] + [f"{v:.6f}" for v in vals] + [f"{statistics.mean(vals):.6f}"])

# ============================================================
# Alpha diversity
# ============================================================

alpha_rows = read_tsv_dict(ALPHA_FILE)
alpha = {r["SampleID"]: r for r in alpha_rows}

shannon = {s: float(alpha[s]["Shannon"]) for s in samples}
alpha_p = exact_two_sided_p(shannon, commercial, free_range)

# ============================================================
# PCoA and PERMANOVA
# ============================================================

pcoa_rows = read_tsv_dict(PCOA_FILE)
pcoa = {r["SampleID"]: r for r in pcoa_rows}

xvar = float(pcoa_rows[0]["PCoA1_variance_percent"])
yvar = float(pcoa_rows[0]["PCoA2_variance_percent"])

coords = {
    s: (
        float(pcoa[s]["PCoA1"]),
        float(pcoa[s]["PCoA2"])
    )
    for s in samples
}

perm = read_tsv_dict(PERMANOVA_FILE)[0]
pseudo_f = float(perm["Observed_Pseudo_F"])
r2 = float(perm["R2"])
perm_p = float(perm["Exact_P"])

# ============================================================
# Colors for top 30 genera
# ============================================================

palette = []
for cmap_name in ["tab20", "tab20b", "tab20c"]:
    cmap = plt.get_cmap(cmap_name)
    palette.extend([cmap(i) for i in range(cmap.N)])

taxon_colors = {}
for i, taxon in enumerate(top30):
    taxon_colors[taxon] = palette[i]

taxon_colors["Other"] = "#C7C7C7"

# ============================================================
# Create figure
# ============================================================

fig = plt.figure(figsize=(16, 12))
gs = fig.add_gridspec(
    2, 2,
    height_ratios=[1.35, 0.95],
    width_ratios=[1, 1],
    hspace=0.48,
    wspace=0.30
)

axA = fig.add_subplot(gs[0, :])
axB = fig.add_subplot(gs[1, 0])
axC = fig.add_subplot(gs[1, 1])

# ------------------------------------------------------------
# Panel A: top 30 genera stacked bar
# ------------------------------------------------------------

xpos = [0, 1, 2, 4, 5, 6]
xlabels = [short_label[s] for s in samples]
bottom = [0.0] * len(samples)

for taxon in plot_taxa:
    vals = [plot_table[taxon][s] for s in samples]
    axA.bar(
        xpos, vals, width=0.72, bottom=bottom,
        color=taxon_colors[taxon],
        edgecolor="white", linewidth=0.25,
        label=taxon
    )
    bottom = [b + v for b, v in zip(bottom, vals)]

axA.set_xlim(-0.6, 6.6)
axA.set_ylim(0, 108)
axA.set_xticks(xpos)
axA.set_xticklabels(xlabels)
axA.set_ylabel("Relative abundance (%)")
axA.set_title("Genus-level microbial community composition", loc="left", pad=22)

# Divider and group labels
axA.axvline(3.0, color="black", linewidth=1.2)
axA.text(1.0, 103.0, "Commercial", ha="center", va="center", fontweight="bold", fontsize=12)
axA.text(5.0, 103.0, "Free-range", ha="center", va="center", fontweight="bold", fontsize=12)

# Panel label
axA.text(-0.02, 1.08, "A", transform=axA.transAxes, fontsize=17, fontweight="bold")

# Legend
axA.legend(
    title="Top 30 genera",
    bbox_to_anchor=(1.01, 1.0),
    loc="upper left",
    frameon=False,
    ncol=2,
    fontsize=8,
    title_fontsize=10,
    borderaxespad=0.0,
    columnspacing=0.8,
    handletextpad=0.4
)

# ------------------------------------------------------------
# Panel B: Shannon boxplot + jittered points
# ------------------------------------------------------------

comm_shannon = [shannon[s] for s in commercial]
free_shannon = [shannon[s] for s in free_range]

bp = axB.boxplot(
    [comm_shannon, free_shannon],
    positions=[1, 2],
    widths=0.55,
    patch_artist=True,
    showfliers=False,
    medianprops=dict(color="black", linewidth=1.6),
    boxprops=dict(linewidth=1.2),
    whiskerprops=dict(linewidth=1.1),
    capprops=dict(linewidth=1.1)
)

bp["boxes"][0].set(facecolor=commercial_color, alpha=0.25, edgecolor=commercial_color)
bp["boxes"][1].set(facecolor=free_range_color, alpha=0.25, edgecolor=free_range_color)

jitter = [-0.08, 0.00, 0.08]

for j, s in zip(jitter, commercial):
    axB.scatter(
        1 + j, shannon[s], s=85,
        color=commercial_color, edgecolor="black", linewidth=0.6, zorder=3
    )
    axB.text(1 + j + 0.03, shannon[s] + 0.05, short_label[s], fontsize=11)

for j, s in zip(jitter, free_range):
    axB.scatter(
        2 + j, shannon[s], s=100, marker="^",
        color=free_range_color, edgecolor="black", linewidth=0.6, zorder=3
    )
    axB.text(2 + j + 0.03, shannon[s] + 0.05, short_label[s], fontsize=11)

axB.set_xticks([1, 2])
axB.set_xticklabels(["Commercial", "Free-range"])
axB.set_ylabel("Shannon diversity index")
axB.set_title("Species-level alpha diversity", loc="left")

ymax = max(comm_shannon + free_shannon)
axB.set_ylim(0.9, ymax + 1.0)
add_bracket(axB, 1, 2, ymax + 0.35, 0.12, f"Exact P = {alpha_p:.2f}")

axB.text(-0.14, 1.03, "B", transform=axB.transAxes, fontsize=17, fontweight="bold")

# ------------------------------------------------------------
# Panel C: PCoA with group polygons
# ------------------------------------------------------------

comm_pts = [coords[s] for s in commercial]
free_pts = [coords[s] for s in free_range]

for pts, color in [(comm_pts, commercial_color), (free_pts, free_range_color)]:
    ordered = polygon_order(pts)
    xs = [p[0] for p in ordered] + [ordered[0][0]]
    ys = [p[1] for p in ordered] + [ordered[0][1]]

    axC.fill(xs, ys, color=color, alpha=0.15, zorder=1)
    axC.plot(xs, ys, linestyle="--", linewidth=1.4, color=color, alpha=0.8, zorder=2)

# Scatter + labels
for s in commercial:
    x, y = coords[s]
    axC.scatter(x, y, s=95, color=commercial_color, edgecolor="black", linewidth=0.7, zorder=3)
    axC.text(x + 0.012, y + 0.012, short_label[s], fontsize=12)

for s in free_range:
    x, y = coords[s]
    axC.scatter(x, y, s=115, marker="^", color=free_range_color, edgecolor="black", linewidth=0.7, zorder=3)
    axC.text(x + 0.012, y + 0.012, short_label[s], fontsize=12)

axC.axhline(0, color="grey", linewidth=0.8, alpha=0.7)
axC.axvline(0, color="grey", linewidth=0.8, alpha=0.7)

axC.set_xlabel(f"PCoA1 ({xvar:.1f}% variation)")
axC.set_ylabel(f"PCoA2 ({yvar:.1f}% variation)")
axC.set_title("Species-level Bray-Curtis community structure", loc="left")

perm_text = (
    f"PERMANOVA\n"
    f"Pseudo-F = {pseudo_f:.3f}\n"
    f"R² = {r2:.3f}\n"
    f"Exact P = {perm_p:.3f}"
)
axC.text(
    0.03, 0.97, perm_text,
    transform=axC.transAxes,
    ha="left", va="top", fontsize=12
)

legend_handles = [
    Line2D([0], [0], marker='o', color='none', markerfacecolor=commercial_color,
           markeredgecolor="black", markersize=9, label="Commercial"),
    Line2D([0], [0], marker='^', color='none', markerfacecolor=free_range_color,
           markeredgecolor="black", markersize=10, label="Free-range"),
]
axC.legend(handles=legend_handles, frameon=False, loc="lower right")

axC.text(-0.14, 1.03, "C", transform=axC.transAxes, fontsize=17, fontweight="bold")

# ------------------------------------------------------------
# Overall title and caption
# ------------------------------------------------------------

fig.suptitle("Taxonomic composition and diversity of poultry faecal microbiomes", y=0.98)

fig.text(
    0.5, 0.02,
    "C1–C3: commercial farms; F1–F3: free-range farms. "
    "Panel A shows the top 30 genera by mean relative abundance across the six farm-level composite metagenomes. "
    "Panel B shows Shannon diversity as boxplots with individual farm values. "
    "Panel C shows Bray-Curtis PCoA with group polygons. "
    "Each point/bar represents one farm-level composite metagenome.",
    ha="center", va="bottom", fontsize=11
)

plt.tight_layout(rect=[0, 0.05, 0.88, 0.96])
fig.savefig(OUTPNG, dpi=300, bbox_inches="tight")
fig.savefig(OUTPDF, bbox_inches="tight")
plt.close(fig)

print("===== FIGURE 1 COMPLETE =====")
print()
print("Top 30 genera:")
for i, taxon in enumerate(top30, start=1):
    print(f"{i:2d}. {taxon:<20} mean={mean_abundance[taxon]:.4f}%")

print()
print(f"Shannon exact P: {alpha_p:.2f}")
print(f"PERMANOVA: F={pseudo_f:.4f} R2={r2:.4f} P={perm_p:.3f}")
print()
print("Files:")
print(OUTPNG)
print(OUTPDF)
print(OUTTSV)
