#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(vegan)
    library(ggplot2)
})

# ============================================================
# INPUT / OUTPUT
# ============================================================

infile <- paste0(
    "/data/poultry_metagenome/results/functional/humann/",
    "analysis_ready/pathways/",
    "pathabundance_metacyc_characterized_cpm.tsv"
)

outdir <- paste0(
    "/data/poultry_metagenome/results/functional/humann/",
    "alpha_diversity"
)

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# ============================================================
# LOAD DATA
# ============================================================

tab <- read.delim(
    infile,
    sep = "\t",
    header = TRUE,
    check.names = FALSE,
    quote = "",
    comment.char = "",
    stringsAsFactors = FALSE
)

X <- as.matrix(tab[, -1, drop = FALSE])
storage.mode(X) <- "numeric"

rownames(X) <- tab[[1]]

# Samples as rows
X <- t(X)

sample_ids <- sub(
    "_Abundance-CPM$",
    "",
    rownames(X)
)

rownames(X) <- sample_ids

group <- ifelse(
    grepl("^GHJTC", sample_ids),
    "Commercial",
    "Free-range"
)

# ============================================================
# ALPHA DIVERSITY
# ============================================================

richness <- rowSums(X > 0)

shannon <- diversity(
    X,
    index = "shannon"
)

simpson <- diversity(
    X,
    index = "simpson"
)

alpha <- data.frame(
    Sample = sample_ids,
    Group = factor(
        group,
        levels = c("Commercial", "Free-range")
    ),
    Pathway_richness = richness,
    Shannon = shannon,
    Simpson = simpson,
    stringsAsFactors = FALSE
)

write.table(
    alpha,
    file = file.path(
        outdir,
        "functional_pathway_alpha_diversity.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

# ============================================================
# EXACT 3-vs-3 PERMUTATION TEST
# Two-sided difference in group means
# Enumerate all choose(6,3) = 20 allocations
# ============================================================

exact_test <- function(values) {

    observed <- mean(
        values[group == "Commercial"]
    ) -
    mean(
        values[group == "Free-range"]
    )

    combinations <- combn(
        seq_along(values),
        3,
        simplify = FALSE
    )

    perm_diffs <- sapply(
        combinations,
        function(idx) {

            other <- setdiff(
                seq_along(values),
                idx
            )

            mean(values[idx]) -
            mean(values[other])
        }
    )

    p <- mean(
        abs(perm_diffs) >=
        abs(observed) - 1e-12
    )

    c(
        Commercial_mean =
            mean(values[group == "Commercial"]),
        FreeRange_mean =
            mean(values[group == "Free-range"]),
        Mean_difference =
            observed,
        Exact_P =
            p
    )
}

richness_test <- exact_test(alpha$Pathway_richness)
shannon_test  <- exact_test(alpha$Shannon)
simpson_test  <- exact_test(alpha$Simpson)

tests <- data.frame(
    Metric = c(
        "Pathway richness",
        "Shannon diversity",
        "Simpson diversity"
    ),
    Commercial_mean = c(
        richness_test["Commercial_mean"],
        shannon_test["Commercial_mean"],
        simpson_test["Commercial_mean"]
    ),
    FreeRange_mean = c(
        richness_test["FreeRange_mean"],
        shannon_test["FreeRange_mean"],
        simpson_test["FreeRange_mean"]
    ),
    Mean_difference = c(
        richness_test["Mean_difference"],
        shannon_test["Mean_difference"],
        simpson_test["Mean_difference"]
    ),
    Exact_P = c(
        richness_test["Exact_P"],
        shannon_test["Exact_P"],
        simpson_test["Exact_P"]
    )
)

write.table(
    tests,
    file = file.path(
        outdir,
        "functional_alpha_exact_tests.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

# ============================================================
# LONG FORMAT FOR FIGURE
# ============================================================

plotdata <- rbind(
    data.frame(
        Sample = alpha$Sample,
        Group = alpha$Group,
        Metric = "Pathway richness",
        Value = alpha$Pathway_richness
    ),
    data.frame(
        Sample = alpha$Sample,
        Group = alpha$Group,
        Metric = "Shannon diversity",
        Value = alpha$Shannon
    ),
    data.frame(
        Sample = alpha$Sample,
        Group = alpha$Group,
        Metric = "Simpson diversity",
        Value = alpha$Simpson
    )
)

plotdata$Metric <- factor(
    plotdata$Metric,
    levels = c(
        "Pathway richness",
        "Shannon diversity",
        "Simpson diversity"
    )
)

p <- ggplot(
    plotdata,
    aes(
        x = Group,
        y = Value,
        shape = Group
    )
) +
    geom_boxplot(
        width = 0.45,
        outlier.shape = NA
    ) +
    geom_point(
        size = 3.5,
        position = position_jitter(
            width = 0.08,
            height = 0
        )
    ) +
    facet_wrap(
        ~ Metric,
        scales = "free_y",
        nrow = 1
    ) +
    scale_shape_manual(
        values = c(
            "Commercial" = 16,
            "Free-range" = 17
        )
    ) +
    labs(
        x = NULL,
        y = NULL,
        shape = "Management system"
    ) +
    theme_classic(base_size = 12) +
    theme(
        legend.position = "bottom",
        strip.text = element_text(face = "bold")
    )

ggsave(
    file.path(
        outdir,
        "functional_pathway_alpha_diversity.pdf"
    ),
    p,
    width = 10,
    height = 4.5
)

ggsave(
    file.path(
        outdir,
        "functional_pathway_alpha_diversity.png"
    ),
    p,
    width = 10,
    height = 4.5,
    dpi = 600
)

# ============================================================
# SUMMARY
# ============================================================

summary_file <- file.path(
    outdir,
    "functional_alpha_diversity_summary.txt"
)

sink(summary_file)

cat("FUNCTIONAL PATHWAY ALPHA-DIVERSITY ANALYSIS\n")
cat("===========================================\n\n")

cat("Samples: 6\n")
cat("Characterized MetaCyc pathways: 585\n\n")

cat("PER-SAMPLE VALUES\n")
cat("-----------------\n")
print(alpha, row.names = FALSE)

cat("\nEXACT GROUP COMPARISONS\n")
cat("-----------------------\n")
print(tests, row.names = FALSE)

cat("\nStatistical note:\n")
cat(
    paste0(
        "All choose(6,3)=20 possible 3-vs-3 group ",
        "assignments were enumerated. Tests are two-sided ",
        "and based on absolute differences in group means. ",
        "With this design, exact P-values are necessarily ",
        "coarse and the smallest attainable two-sided ",
        "P-value is 0.10.\n"
    )
)

sink()

cat("\nAnalysis completed successfully.\n\n")
cat(readLines(summary_file), sep = "\n")
cat("\n")
