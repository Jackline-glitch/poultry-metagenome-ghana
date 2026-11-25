#!/usr/bin/env Rscript

# ============================================================
# PATHWAY-LEVEL FUNCTIONAL COMPARISON
# Commercial vs Free-range poultry farms
# n = 3 independent farm composites per group
# ============================================================

infile <- paste0(
    "/data/poultry_metagenome/results/functional/humann/",
    "analysis_ready/pathways/",
    "pathabundance_metacyc_characterized_cpm_prev3.tsv"
)

outdir <- paste0(
    "/data/poultry_metagenome/results/functional/humann/",
    "pathway_comparison"
)

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# ============================================================
# LOAD DATA
# ============================================================

dat <- read.delim(
    infile,
    sep = "\t",
    header = TRUE,
    check.names = FALSE,
    quote = "",
    comment.char = "",
    stringsAsFactors = FALSE
)

feature_col <- names(dat)[1]

sample_names <- names(dat)[-1]

commercial_cols <- which(
    grepl("^GHJTC", sample_names)
) + 1

freerange_cols <- which(
    grepl("^GHJTF", sample_names)
) + 1

if (length(commercial_cols) != 3 ||
    length(freerange_cols) != 3) {
    stop("Expected exactly 3 commercial and 3 free-range samples.")
}

# ============================================================
# EXACT PERMUTATION SETUP
# ============================================================

all_combinations <- combn(
    1:6,
    3,
    simplify = FALSE
)

# ============================================================
# PATHWAY ANALYSIS FUNCTION
# ============================================================

analyse_pathway <- function(row) {

    pathway <- as.character(row[1])

    cvals <- as.numeric(
        row[commercial_cols]
    )

    fvals <- as.numeric(
        row[freerange_cols]
    )

    allvals <- c(cvals, fvals)

    c_mean <- mean(cvals)
    f_mean <- mean(fvals)

    c_median <- median(cvals)
    f_median <- median(fvals)

    c_sd <- sd(cvals)
    f_sd <- sd(fvals)

    overall_mean <- mean(allvals)

    mean_diff <- c_mean - f_mean

    # CPM pseudocount of 1 to stabilize ratios near zero
    log2fc <- log2(
        (c_mean + 1) /
        (f_mean + 1)
    )

    c_present <- sum(cvals > 0)
    f_present <- sum(fvals > 0)

    # --------------------------------------------------------
    # CLIFF'S DELTA
    #
    # +1 = every commercial value > every free-range value
    # -1 = every commercial value < every free-range value
    #  0 = no directional dominance
    # --------------------------------------------------------

    pair_diffs <- outer(
        cvals,
        fvals,
        "-"
    )

    cliffs_delta <- mean(
        sign(pair_diffs)
    )

    # Complete separation of the two groups
    separation <- if (
        min(cvals) > max(fvals)
    ) {
        "Commercial_higher_complete_separation"
    } else if (
        max(cvals) < min(fvals)
    ) {
        "FreeRange_higher_complete_separation"
    } else {
        "Overlap"
    }

    # --------------------------------------------------------
    # EXACT TWO-SIDED 3-vs-3 PERMUTATION TEST
    #
    # All choose(6,3) = 20 allocations enumerated.
    # Statistic = absolute difference in group means.
    # --------------------------------------------------------

    observed <- mean_diff

    perm_diffs <- sapply(
        all_combinations,
        function(idx) {

            other <- setdiff(
                1:6,
                idx
            )

            mean(allvals[idx]) -
            mean(allvals[other])
        }
    )

    exact_p <- mean(
        abs(perm_diffs) >=
        abs(observed) - 1e-12
    )

    direction <- if (
        mean_diff > 0
    ) {
        "Commercial"
    } else if (
        mean_diff < 0
    ) {
        "Free-range"
    } else {
        "Equal"
    }

    data.frame(
        Pathway = pathway,

        Commercial_present_n =
            c_present,

        FreeRange_present_n =
            f_present,

        Commercial_mean_CPM =
            c_mean,

        FreeRange_mean_CPM =
            f_mean,

        Commercial_median_CPM =
            c_median,

        FreeRange_median_CPM =
            f_median,

        Commercial_SD =
            c_sd,

        FreeRange_SD =
            f_sd,

        Overall_mean_CPM =
            overall_mean,

        Mean_difference_CPM =
            mean_diff,

        Log2FC_Commercial_vs_FreeRange =
            log2fc,

        Cliffs_delta =
            cliffs_delta,

        Abs_Cliffs_delta =
            abs(cliffs_delta),

        Direction =
            direction,

        Group_separation =
            separation,

        Exact_P =
            exact_p,

        stringsAsFactors = FALSE
    )
}

# ============================================================
# RUN ALL 509 PATHWAYS
# ============================================================

results <- do.call(
    rbind,
    lapply(
        seq_len(nrow(dat)),
        function(i) analyse_pathway(dat[i, ])
    )
)

# Multiple-testing adjustment
results$FDR_BH <- p.adjust(
    results$Exact_P,
    method = "BH"
)

# ============================================================
# RANKING
#
# Given the coarse exact P-values, prioritize:
# 1. smaller exact P
# 2. stronger Cliff's delta
# 3. larger absolute log2 fold difference
# 4. larger average abundance
# ============================================================

results$Abs_log2FC <- abs(
    results$Log2FC_Commercial_vs_FreeRange
)

ranked <- results[
    order(
        results$Exact_P,
        -results$Abs_Cliffs_delta,
        -results$Abs_log2FC,
        -results$Overall_mean_CPM
    ),
]

# ============================================================
# SAVE FULL RESULTS
# ============================================================

write.table(
    results,
    file = file.path(
        outdir,
        "pathway_effects_all.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

write.table(
    ranked,
    file = file.path(
        outdir,
        "pathway_effects_ranked.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

# ============================================================
# COMPLETE-SEPARATION PATHWAYS
# ============================================================

complete_sep <- ranked[
    ranked$Group_separation != "Overlap",
]

write.table(
    complete_sep,
    file = file.path(
        outdir,
        "pathways_complete_group_separation.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

# ============================================================
# TOP COMMERCIAL-ASSOCIATED PATHWAYS
# ============================================================

commercial <- results[
    results$Direction == "Commercial",
]

commercial <- commercial[
    order(
        commercial$Exact_P,
        -commercial$Abs_Cliffs_delta,
        -commercial$Log2FC_Commercial_vs_FreeRange,
        -commercial$Overall_mean_CPM
    ),
]

write.table(
    head(commercial, 30),
    file = file.path(
        outdir,
        "top30_commercial_associated_pathways.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

# ============================================================
# TOP FREE-RANGE-ASSOCIATED PATHWAYS
# ============================================================

freerange <- results[
    results$Direction == "Free-range",
]

freerange <- freerange[
    order(
        freerange$Exact_P,
        -freerange$Abs_Cliffs_delta,
        freerange$Log2FC_Commercial_vs_FreeRange,
        -freerange$Overall_mean_CPM
    ),
]

write.table(
    head(freerange, 30),
    file = file.path(
        outdir,
        "top30_freerange_associated_pathways.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

# ============================================================
# SUMMARY
# ============================================================

summary_file <- file.path(
    outdir,
    "pathway_effect_analysis_summary.txt"
)

sink(summary_file)

cat("PATHWAY-LEVEL FUNCTIONAL EFFECT ANALYSIS\n")
cat("========================================\n\n")

cat("Input pathways:", nrow(results), "\n")
cat("Commercial farms: 3\n")
cat("Free-range farms: 3\n\n")

cat("DIRECTION OF MEAN DIFFERENCE\n")
cat("----------------------------\n")
print(table(results$Direction))

cat("\nCOMPLETE GROUP SEPARATION\n")
cat("-------------------------\n")
cat(
    "Commercial higher in all pairwise comparisons:",
    sum(
        results$Group_separation ==
        "Commercial_higher_complete_separation"
    ),
    "\n"
)

cat(
    "Free-range higher in all pairwise comparisons:",
    sum(
        results$Group_separation ==
        "FreeRange_higher_complete_separation"
    ),
    "\n"
)

cat("\nEXACT PERMUTATION P-VALUES\n")
cat("--------------------------\n")

print(
    sort(
        table(results$Exact_P)
    )
)

cat(
    "\nPathways with exact P = 0.10:",
    sum(results$Exact_P <= 0.1000001),
    "\n"
)

cat(
    "Pathways with exact P <= 0.20:",
    sum(results$Exact_P <= 0.2000001),
    "\n"
)

cat(
    "Pathways with BH FDR < 0.05:",
    sum(results$FDR_BH < 0.05),
    "\n"
)

cat(
    "Pathways with |Cliff's delta| = 1:",
    sum(abs(results$Cliffs_delta) > 0.999999),
    "\n"
)

cat(
    "Pathways with |Cliff's delta| >= 0.778:",
    sum(abs(results$Cliffs_delta) >= 0.778),
    "\n"
)

cat("\nSTATISTICAL INTERPRETATION\n")
cat("--------------------------\n")

cat(
    paste0(
        "All choose(6,3)=20 possible allocations were ",
        "enumerated for every pathway. Because complementary ",
        "allocations yield equal absolute mean differences, ",
        "the minimum attainable two-sided exact P-value is ",
        "0.10. Therefore pathway interpretation should ",
        "prioritize effect magnitude, Cliff's delta, ",
        "farm-to-farm consistency, abundance, and biological ",
        "plausibility rather than conventional P<0.05.\n"
    )
)

sink()

cat("\nAnalysis completed successfully.\n\n")
cat(readLines(summary_file), sep = "\n")
cat("\n")
