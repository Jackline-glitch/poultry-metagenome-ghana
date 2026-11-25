#!/usr/bin/env Rscript

# ============================================================
# EC AND KO FEATURE-LEVEL EFFECT ANALYSIS
#
# Input matrices:
#   Level-4 EC characterized CPM, prevalence >=3/6
#   KO characterized CPM, prevalence >=3/6
#
# Biological units:
#   3 Commercial farms
#   3 Free-range farms
#
# Statistics:
#   group means/medians
#   log2 fold change
#   Cliff's delta
#   exact 3-vs-3 permutation P
#   Benjamini-Hochberg FDR
#
# Minimum attainable two-sided exact P = 0.10.
# ============================================================

root <- "/data/poultry_metagenome"

ec_file <- file.path(
    root,
    "results/functional/humann/analysis_ready/ec",
    "level4ec_characterized_cpm_prev3.tsv"
)

ko_file <- file.path(
    root,
    "results/functional/humann/analysis_ready/ko",
    "ko_characterized_cpm_prev3.tsv"
)

outdir <- file.path(
    root,
    "results/functional/humann/ec_ko_feature_comparison"
)

dir.create(
    outdir,
    recursive = TRUE,
    showWarnings = FALSE
)

# ============================================================
# READ MATRIX
# ============================================================

read_matrix <- function(file) {

    x <- read.delim(
        file,
        sep = "\t",
        header = TRUE,
        check.names = FALSE,
        quote = "",
        comment.char = "",
        stringsAsFactors = FALSE
    )

    feature_id <- x[[1]]

    mat <- as.matrix(
        x[, -1, drop = FALSE]
    )

    rownames(mat) <- feature_id

    storage.mode(mat) <- "numeric"

    mat
}

# ============================================================
# EXACT ALLOCATIONS
# ============================================================

allocations <- combn(
    1:6,
    3,
    simplify = FALSE
)

# ============================================================
# ONE-FEATURE ANALYSIS
# ============================================================

analyse_one <- function(values, feature) {

    samples <- names(values)

    commercial <- grepl(
        "^GHJTC",
        samples
    )

    freerange <- grepl(
        "^GHJTF",
        samples
    )

    cvals <- values[commercial]
    fvals <- values[freerange]

    c_mean <- mean(cvals)
    f_mean <- mean(fvals)

    c_median <- median(cvals)
    f_median <- median(fvals)

    difference <- c_mean - f_mean

    # Small abundance-scale pseudocount
    # used only for log2 fold-change calculation
    positive_values <- values[
        values > 0
    ]

    pseudocount <- if (
        length(positive_values) > 0
    ) {
        min(positive_values) / 2
    } else {
        1e-06
    }

    log2fc <- log2(
        (c_mean + pseudocount) /
        (f_mean + pseudocount)
    )

    # Cliff's delta
    pairdiff <- outer(
        cvals,
        fvals,
        "-"
    )

    cliffs <- mean(
        sign(pairdiff)
    )

    # Exact two-sided permutation test
    perm_diffs <- sapply(
        allocations,
        function(idx) {

            other <- setdiff(
                1:6,
                idx
            )

            mean(values[idx]) -
                mean(values[other])
        }
    )

    exact_p <- mean(
        abs(perm_diffs) >=
            abs(difference) - 1e-12
    )

    direction <- if (
        c_mean > f_mean
    ) {
        "Commercial"
    } else if (
        f_mean > c_mean
    ) {
        "Free-range"
    } else {
        "Equal"
    }

    prevalence_c <- sum(
        cvals > 0
    )

    prevalence_f <- sum(
        fvals > 0
    )

    data.frame(
        Feature = feature,

        Commercial_mean_CPM =
            c_mean,

        FreeRange_mean_CPM =
            f_mean,

        Commercial_median_CPM =
            c_median,

        FreeRange_median_CPM =
            f_median,

        Commercial_prevalence =
            prevalence_c,

        FreeRange_prevalence =
            prevalence_f,

        Log2FC_Commercial_vs_FreeRange =
            log2fc,

        Cliffs_delta =
            cliffs,

        Exact_P =
            exact_p,

        Direction =
            direction,

        stringsAsFactors = FALSE
    )
}

# ============================================================
# DATASET ANALYSIS
# ============================================================

analyse_dataset <- function(mat, prefix) {

    sample_names <- colnames(mat)

    if (
        sum(grepl("^GHJTC", sample_names)) != 3 ||
        sum(grepl("^GHJTF", sample_names)) != 3
    ) {
        stop(
            paste(
                prefix,
                ": expected 3 Commercial and 3 Free-range samples."
            )
        )
    }

    results <- do.call(
        rbind,
        lapply(
            rownames(mat),
            function(feature) {

                vals <- mat[
                    feature,
                    ,
                    drop = TRUE
                ]

                names(vals) <- colnames(mat)

                analyse_one(
                    vals,
                    feature
                )
            }
        )
    )

    results$FDR_BH <- p.adjust(
        results$Exact_P,
        method = "BH"
    )

    results$Abs_Cliffs_delta <- abs(
        results$Cliffs_delta
    )

    results$Abs_Log2FC <- abs(
        results$Log2FC_Commercial_vs_FreeRange
    )

    # Rank first by exact P, then effect magnitude
    results <- results[
        order(
            results$Exact_P,
            -results$Abs_Cliffs_delta,
            -results$Abs_Log2FC
        ),
    ]

    # Save full results
    write.table(
        results,
        file = file.path(
            outdir,
            paste0(
                prefix,
                "_feature_effects_ranked.tsv"
            )
        ),
        sep = "\t",
        quote = FALSE,
        row.names = FALSE
    )

    # Complete separation
    complete <- results[
        results$Abs_Cliffs_delta >
            0.999999,
        ,
        drop = FALSE
    ]

    write.table(
        complete,
        file = file.path(
            outdir,
            paste0(
                prefix,
                "_cliffs_delta_1.tsv"
            )
        ),
        sep = "\t",
        quote = FALSE,
        row.names = FALSE
    )

    # Strong/large effect candidate table
    large_effect <- results[
        results$Abs_Cliffs_delta >=
            0.7777777,
        ,
        drop = FALSE
    ]

    write.table(
        large_effect,
        file = file.path(
            outdir,
            paste0(
                prefix,
                "_large_effect_candidates.tsv"
            )
        ),
        sep = "\t",
        quote = FALSE,
        row.names = FALSE
    )

    return(results)
}

# ============================================================
# LOAD
# ============================================================

ec <- read_matrix(
    ec_file
)

ko <- read_matrix(
    ko_file
)

# ============================================================
# RUN
# ============================================================

ec_results <- analyse_dataset(
    ec,
    "EC"
)

ko_results <- analyse_dataset(
    ko,
    "KO"
)

# ============================================================
# SUMMARY
# ============================================================

summary_file <- file.path(
    outdir,
    "ec_ko_feature_effect_summary.txt"
)

sink(summary_file)

cat(
    "EC / KO FEATURE-LEVEL EFFECT ANALYSIS\n"
)

cat(
    "=====================================\n\n"
)

for (
    nm in c(
        "EC",
        "KO"
    )
) {

    x <- if (
        nm == "EC"
    ) {
        ec_results
    } else {
        ko_results
    }

    cat(
        "-------------------------------------\n"
    )

    cat(
        nm,
        "\n"
    )

    cat(
        "-------------------------------------\n"
    )

    cat(
        "Features tested:",
        nrow(x),
        "\n"
    )

    cat(
        "Higher in Commercial:",
        sum(
            x$Direction ==
                "Commercial"
        ),
        "\n"
    )

    cat(
        "Higher in Free-range:",
        sum(
            x$Direction ==
                "Free-range"
        ),
        "\n"
    )

    cat(
        "Exact P = 0.10:",
        sum(
            abs(
                x$Exact_P -
                0.10
            ) <
                1e-10
        ),
        "\n"
    )

    cat(
        "Exact P <= 0.20:",
        sum(
            x$Exact_P <=
                0.2000001
        ),
        "\n"
    )

    cat(
        "|Cliff's delta| = 1:",
        sum(
            x$Abs_Cliffs_delta >
                0.999999
        ),
        "\n"
    )

    cat(
        "|Cliff's delta| >= 0.778:",
        sum(
            x$Abs_Cliffs_delta >=
                0.7777777
        ),
        "\n"
    )

    cat(
        "BH FDR < 0.05:",
        sum(
            x$FDR_BH <
                0.05
        ),
        "\n\n"
    )
}

cat(
    "STATISTICAL INTERPRETATION\n"
)

cat(
    "--------------------------\n"
)

cat(
    paste0(
        "Because the design contains only three independent farms ",
        "per management system, all 20 possible 3-vs-3 allocations ",
        "were enumerated. The minimum attainable two-sided exact ",
        "P-value is 0.10. Consequently, individual ECs and KOs ",
        "should be interpreted primarily using effect magnitude, ",
        "complete farm-level separation, prevalence and biological ",
        "convergence across annotation systems rather than conventional ",
        "P < 0.05 thresholds.\n"
    )
)

sink()

cat("\n")
cat(readLines(summary_file), sep = "\n")
cat("\n")

