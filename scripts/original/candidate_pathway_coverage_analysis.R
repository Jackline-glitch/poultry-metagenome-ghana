#!/usr/bin/env Rscript

# ============================================================
# CANDIDATE METACYC PATHWAY COVERAGE ANALYSIS
#
# Compares HUMAnN pathway coverage between:
#   3 Commercial farm composites
#   3 Free-range farm composites
#
# Coverage remains on its native HUMAnN scale (0-1).
# ============================================================

# ------------------------------------------------------------
# PATHS
# ------------------------------------------------------------

root <- "/data/poultry_metagenome"

coverage_file <- file.path(
    root,
    "results/functional/humann/analysis_ready/pathways",
    "pathcoverage_metacyc.tsv"
)

candidate_file <- file.path(
    root,
    "results/functional/humann/pathway_comparison",
    "pathways_cliffs_delta_1.tsv"
)

outdir <- file.path(
    root,
    "results/functional/humann/pathway_coverage"
)

dir.create(
    outdir,
    recursive = TRUE,
    showWarnings = FALSE
)

# ------------------------------------------------------------
# LOAD COVERAGE TABLE
# ------------------------------------------------------------

cov <- read.delim(
    coverage_file,
    sep = "\t",
    header = TRUE,
    check.names = FALSE,
    quote = "",
    comment.char = "",
    stringsAsFactors = FALSE
)

rownames(cov) <- cov[[1]]

X <- as.matrix(
    cov[, -1, drop = FALSE]
)

storage.mode(X) <- "numeric"

# Clean HUMAnN column suffixes
colnames(X) <- sub(
    "_Coverage$",
    "",
    colnames(X)
)

# ------------------------------------------------------------
# LOAD 35 CANDIDATE PATHWAYS
# ------------------------------------------------------------

cand <- read.delim(
    candidate_file,
    sep = "\t",
    header = TRUE,
    check.names = FALSE,
    quote = "",
    comment.char = "",
    stringsAsFactors = FALSE
)

candidate_pathways <- cand$Pathway

missing_paths <- setdiff(
    candidate_pathways,
    rownames(X)
)

if (length(missing_paths) > 0) {

    warning(
        paste(
            "Candidate pathways missing from coverage table:",
            paste(missing_paths, collapse = "; ")
        )
    )
}

candidate_pathways <- intersect(
    candidate_pathways,
    rownames(X)
)

X <- X[
    candidate_pathways,
    ,
    drop = FALSE
]

# ------------------------------------------------------------
# IDENTIFY GROUPS
# ------------------------------------------------------------

samples <- colnames(X)

commercial_idx <- grepl(
    "^GHJTC",
    samples
)

freerange_idx <- grepl(
    "^GHJTF",
    samples
)

if (
    sum(commercial_idx) != 3 ||
    sum(freerange_idx) != 3
) {
    stop(
        "Expected exactly 3 Commercial and 3 Free-range samples."
    )
}

# ------------------------------------------------------------
# ALL EXACT 3-vs-3 ALLOCATIONS
# ------------------------------------------------------------

all_combinations <- combn(
    1:6,
    3,
    simplify = FALSE
)

# ------------------------------------------------------------
# ANALYSE ONE PATHWAY
# ------------------------------------------------------------

analyse_pathway <- function(p) {

    vals <- as.numeric(
        X[p, ]
    )

    cvals <- vals[
        commercial_idx
    ]

    fvals <- vals[
        freerange_idx
    ]

    c_mean <- mean(cvals)
    f_mean <- mean(fvals)

    c_median <- median(cvals)
    f_median <- median(fvals)

    mean_diff <- c_mean - f_mean

    # Cliff's delta
    pair_diffs <- outer(
        cvals,
        fvals,
        "-"
    )

    cliffs_delta <- mean(
        sign(pair_diffs)
    )

    # Exact two-sided permutation test
    perm_diffs <- sapply(
        all_combinations,
        function(idx) {

            other <- setdiff(
                1:6,
                idx
            )

            mean(vals[idx]) -
                mean(vals[other])
        }
    )

    exact_p <- mean(
        abs(perm_diffs) >=
            abs(mean_diff) - 1e-12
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

    # Retrieve abundance-based direction
    abundance_row <- cand[
        cand$Pathway == p,
        ,
        drop = FALSE
    ]

    abundance_direction <-
        abundance_row$Direction[1]

    concordant <- (
        direction ==
        abundance_direction
    )

    data.frame(
        Pathway = p,

        Commercial_mean_coverage =
            c_mean,

        FreeRange_mean_coverage =
            f_mean,

        Commercial_median_coverage =
            c_median,

        FreeRange_median_coverage =
            f_median,

        Coverage_difference =
            mean_diff,

        Cliffs_delta_coverage =
            cliffs_delta,

        Exact_P_coverage =
            exact_p,

        Coverage_direction =
            direction,

        Abundance_direction =
            abundance_direction,

        Abundance_coverage_concordant =
            concordant,

        stringsAsFactors = FALSE
    )
}

# ------------------------------------------------------------
# RUN ALL CANDIDATES
# ------------------------------------------------------------

results <- do.call(
    rbind,
    lapply(
        candidate_pathways,
        analyse_pathway
    )
)

results$FDR_BH_coverage <- p.adjust(
    results$Exact_P_coverage,
    method = "BH"
)

results$Abs_coverage_difference <- abs(
    results$Coverage_difference
)

results <- results[
    order(
        results$Exact_P_coverage,
        -abs(results$Cliffs_delta_coverage),
        -results$Abs_coverage_difference
    ),
]

# ------------------------------------------------------------
# SAVE FULL RESULTS
# ------------------------------------------------------------

write.table(
    results,
    file = file.path(
        outdir,
        "candidate_pathway_coverage_results.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

# ------------------------------------------------------------
# SAVE PER-SAMPLE COVERAGE
# ------------------------------------------------------------

sample_table <- data.frame(
    Pathway = rownames(X),
    X,
    check.names = FALSE
)

write.table(
    sample_table,
    file = file.path(
        outdir,
        "candidate_pathway_coverage_per_sample.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

# ------------------------------------------------------------
# SUMMARY
# ------------------------------------------------------------

summary_file <- file.path(
    outdir,
    "candidate_pathway_coverage_summary.txt"
)

sink(summary_file)

cat(
    "CANDIDATE PATHWAY COVERAGE ANALYSIS\n"
)

cat(
    "===================================\n\n"
)

cat(
    "Candidate pathways analysed:",
    nrow(results),
    "\n\n"
)

cat(
    "COVERAGE DIRECTION\n"
)

cat(
    "------------------\n"
)

print(
    table(
        results$Coverage_direction
    )
)

cat(
    "\nABUNDANCE-COVERAGE CONCORDANCE\n"
)

cat(
    "------------------------------\n"
)

cat(
    "Same direction:",
    sum(
        results$Abundance_coverage_concordant
    ),
    "\n"
)

cat(
    "Opposite/equal direction:",
    sum(
        !results$Abundance_coverage_concordant
    ),
    "\n"
)

cat(
    "\nEXACT COVERAGE TESTS\n"
)

cat(
    "--------------------\n"
)

cat(
    "Coverage pathways with exact P = 0.10:",
    sum(
        results$Exact_P_coverage <=
            0.1000001
    ),
    "\n"
)

cat(
    "Coverage pathways with exact P <= 0.20:",
    sum(
        results$Exact_P_coverage <=
            0.2000001
    ),
    "\n"
)

cat(
    "Coverage pathways with |Cliff's delta| = 1:",
    sum(
        abs(
            results$Cliffs_delta_coverage
        ) > 0.999999
    ),
    "\n"
)

cat(
    "Coverage pathways with BH FDR < 0.05:",
    sum(
        results$FDR_BH_coverage <
            0.05
    ),
    "\n"
)

cat(
    "\nINTERPRETATION NOTE\n"
)

cat(
    "-------------------\n"
)

cat(
    paste0(
        "HUMAnN pathway coverage measures pathway completeness ",
        "rather than pathway abundance. Coverage was retained ",
        "on its native 0-1 scale. All choose(6,3)=20 possible ",
        "3-vs-3 allocations were enumerated for exact testing. ",
        "The minimum attainable two-sided exact P-value is 0.10.\n"
    )
)

sink()

cat("\nAnalysis completed successfully.\n\n")

cat(
    readLines(summary_file),
    sep = "\n"
)

cat("\n")
