#!/usr/bin/env Rscript

# ============================================================
# GLOBAL EC / KO FUNCTIONAL DIVERSITY ANALYSIS
#
# Biological units:
#   GHJTC01A-03A = Commercial farms
#   GHJTF01A-03A = Free-range farms
#
# n = 3 independent farm-level composite metagenomes per group
#
# Analyses:
#   - Bray-Curtis dissimilarity
#   - PCoA
#   - Exact 3-vs-3 PERMANOVA
#   - Exact PERMDISP
#   - Richness
#   - Shannon diversity
#   - Simpson diversity
#
# All choose(6,3) = 20 group allocations are enumerated.
# For two-sided group comparisons the minimum attainable
# exact P-value is 0.10.
# ============================================================

suppressPackageStartupMessages({
    library(vegan)
})

# ============================================================
# 1. PATHS
# ============================================================

root <- "/data/poultry_metagenome"

ec_file <- file.path(
    root,
    "results/functional/humann/analysis_ready/ec",
    "level4ec_characterized_cpm.tsv"
)

ko_file <- file.path(
    root,
    "results/functional/humann/analysis_ready/ko",
    "ko_characterized_cpm.tsv"
)

outdir <- file.path(
    root,
    "results/functional/humann/ec_ko_global"
)

dir.create(
    outdir,
    recursive = TRUE,
    showWarnings = FALSE
)

# ============================================================
# 2. READ FUNCTION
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

    feature_names <- x[[1]]

    mat <- as.matrix(
        x[, -1, drop = FALSE]
    )

    rownames(mat) <- feature_names

    storage.mode(mat) <- "numeric"

    return(mat)
}

# ============================================================
# 3. EXACT LABEL ALLOCATIONS
# ============================================================

all_combinations <- combn(
    1:6,
    3,
    simplify = FALSE
)

# ============================================================
# 4. EXACT TWO-GROUP MEAN-DIFFERENCE TEST
# ============================================================

exact_mean_test <- function(values, observed_group) {

    obs_diff <- mean(
        values[observed_group == "Commercial"]
    ) -
        mean(
            values[observed_group == "Free-range"]
        )

    perm_diffs <- sapply(
        all_combinations,
        function(idx) {

            other <- setdiff(
                1:6,
                idx
            )

            mean(values[idx]) -
                mean(values[other])
        }
    )

    p <- mean(
        abs(perm_diffs) >=
            abs(obs_diff) - 1e-12
    )

    list(
        difference = obs_diff,
        exact_p = p
    )
}

# ============================================================
# 5. PERMANOVA PSEUDO-F FUNCTION
#
# Uses the Gower-centred distance matrix.
# ============================================================

permanova_F <- function(distance_matrix, labels) {

    D <- as.matrix(
        distance_matrix
    )

    n <- nrow(D)

    J <- diag(n) -
        matrix(
            1 / n,
            n,
            n
        )

    G <- -0.5 *
        J %*%
        (D ^ 2) %*%
        J

    group_factor <- factor(labels)

    Z <- model.matrix(
        ~ 0 + group_factor
    )

    H <- Z %*%
        solve(
            t(Z) %*% Z
        ) %*%
        t(Z)

    ss_total <- sum(
        diag(G)
    )

    ss_between <- sum(
        diag(
            H %*% G
        )
    )

    ss_within <- ss_total -
        ss_between

    g <- nlevels(
        group_factor
    )

    df_between <- g - 1
    df_within <- n - g

    F_value <- (
        ss_between /
        df_between
    ) / (
        ss_within /
        df_within
    )

    R2 <- ss_between /
        ss_total

    c(
        F = F_value,
        R2 = R2
    )
}

# ============================================================
# 6. PERMDISP F FUNCTION
# ============================================================

permdisp_F <- function(distance_matrix, labels) {

    bd <- suppressWarnings(
        betadisper(
            distance_matrix,
            factor(labels),
            type = "centroid"
        )
    )

    a <- anova(bd)

    as.numeric(
        a[1, "F value"]
    )
}

# ============================================================
# 7. ANALYSIS FUNCTION
# ============================================================

analyse_dataset <- function(mat, dataset_name) {

    # --------------------------------------------------------
    # Samples x features
    # --------------------------------------------------------

    X <- t(mat)

    samples <- rownames(X)

    groups <- ifelse(
        grepl("^GHJTC", samples),
        "Commercial",
        ifelse(
            grepl("^GHJTF", samples),
            "Free-range",
            NA
        )
    )

    if (
        any(is.na(groups)) ||
        sum(groups == "Commercial") != 3 ||
        sum(groups == "Free-range") != 3
    ) {
        stop(
            paste(
                dataset_name,
                ": expected exactly 3 Commercial and 3 Free-range samples."
            )
        )
    }

    # --------------------------------------------------------
    # BRAY-CURTIS
    # --------------------------------------------------------

    bray <- vegdist(
        X,
        method = "bray"
    )

    # --------------------------------------------------------
    # PCoA
    # --------------------------------------------------------

    pcoa <- cmdscale(
        bray,
        k = 2,
        eig = TRUE,
        add = TRUE
    )

    positive_eig <- pcoa$eig[
        pcoa$eig > 0
    ]

    axis1_pct <- 100 *
        pcoa$eig[1] /
        sum(positive_eig)

    axis2_pct <- 100 *
        pcoa$eig[2] /
        sum(positive_eig)

    coords <- data.frame(
        Sample = samples,
        Management = groups,
        PCoA1 = pcoa$points[, 1],
        PCoA2 = pcoa$points[, 2],
        stringsAsFactors = FALSE
    )

    write.table(
        coords,
        file = file.path(
            outdir,
            paste0(
                tolower(dataset_name),
                "_pcoa_coordinates.tsv"
            )
        ),
        sep = "\t",
        quote = FALSE,
        row.names = FALSE
    )

    # --------------------------------------------------------
    # OBSERVED PERMANOVA
    # --------------------------------------------------------

    observed_perm <- permanova_F(
        bray,
        groups
    )

    observed_F <- observed_perm["F"]
    observed_R2 <- observed_perm["R2"]

    # --------------------------------------------------------
    # EXACT PERMANOVA
    # --------------------------------------------------------

    perm_F <- numeric(
        length(all_combinations)
    )

    for (
        i in seq_along(all_combinations)
    ) {

        idx <- all_combinations[[i]]

        perm_groups <- rep(
            "Free-range",
            6
        )

        perm_groups[idx] <-
            "Commercial"

        perm_F[i] <- permanova_F(
            bray,
            perm_groups
        )["F"]
    }

    permanova_p <- mean(
        perm_F >=
            observed_F - 1e-12
    )

    # --------------------------------------------------------
    # OBSERVED PERMDISP
    # --------------------------------------------------------

    observed_disp_F <- permdisp_F(
        bray,
        groups
    )

    # --------------------------------------------------------
    # EXACT PERMDISP
    # --------------------------------------------------------

    perm_disp_F <- numeric(
        length(all_combinations)
    )

    for (
        i in seq_along(all_combinations)
    ) {

        idx <- all_combinations[[i]]

        perm_groups <- rep(
            "Free-range",
            6
        )

        perm_groups[idx] <-
            "Commercial"

        perm_disp_F[i] <- permdisp_F(
            bray,
            perm_groups
        )
    }

    permdisp_p <- mean(
        perm_disp_F >=
            observed_disp_F - 1e-12
    )

    # --------------------------------------------------------
    # DISTANCES TO GROUP CENTROIDS
    # --------------------------------------------------------

    bd_obs <- suppressWarnings(
        betadisper(
            bray,
            factor(groups),
            type = "centroid"
        )
    )

    centroid_distances <- data.frame(
        Sample = samples,
        Management = groups,
        Distance_to_centroid =
            bd_obs$distances,
        stringsAsFactors = FALSE
    )

    write.table(
        centroid_distances,
        file = file.path(
            outdir,
            paste0(
                tolower(dataset_name),
                "_centroid_distances.tsv"
            )
        ),
        sep = "\t",
        quote = FALSE,
        row.names = FALSE
    )

    # --------------------------------------------------------
    # WITHIN / BETWEEN BRAY-CURTIS
    # --------------------------------------------------------

    D <- as.matrix(bray)

    commercial_idx <- which(
        groups == "Commercial"
    )

    freerange_idx <- which(
        groups == "Free-range"
    )

    within_commercial <- D[
        commercial_idx,
        commercial_idx
    ][
        upper.tri(
            D[
                commercial_idx,
                commercial_idx
            ]
        )
    ]

    within_freerange <- D[
        freerange_idx,
        freerange_idx
    ][
        upper.tri(
            D[
                freerange_idx,
                freerange_idx
            ]
        )
    ]

    between_groups <- as.vector(
        D[
            commercial_idx,
            freerange_idx
        ]
    )

    distance_summary <- data.frame(
        Comparison = c(
            "Within Commercial",
            "Within Free-range",
            "Between groups"
        ),

        N = c(
            length(within_commercial),
            length(within_freerange),
            length(between_groups)
        ),

        Mean = c(
            mean(within_commercial),
            mean(within_freerange),
            mean(between_groups)
        ),

        Median = c(
            median(within_commercial),
            median(within_freerange),
            median(between_groups)
        ),

        Minimum = c(
            min(within_commercial),
            min(within_freerange),
            min(between_groups)
        ),

        Maximum = c(
            max(within_commercial),
            max(within_freerange),
            max(between_groups)
        )
    )

    write.table(
        distance_summary,
        file = file.path(
            outdir,
            paste0(
                tolower(dataset_name),
                "_bray_distance_summary.tsv"
            )
        ),
        sep = "\t",
        quote = FALSE,
        row.names = FALSE
    )

    # --------------------------------------------------------
    # ALPHA DIVERSITY
    # --------------------------------------------------------

    richness <- rowSums(
        X > 0
    )

    shannon <- diversity(
        X,
        index = "shannon"
    )

    simpson <- diversity(
        X,
        index = "simpson"
    )

    alpha <- data.frame(
        Sample = samples,
        Management = groups,
        Richness = richness,
        Shannon = shannon,
        Simpson = simpson,
        stringsAsFactors = FALSE
    )

    write.table(
        alpha,
        file = file.path(
            outdir,
            paste0(
                tolower(dataset_name),
                "_alpha_diversity.tsv"
            )
        ),
        sep = "\t",
        quote = FALSE,
        row.names = FALSE
    )

    # --------------------------------------------------------
    # EXACT ALPHA TESTS
    # --------------------------------------------------------

    richness_test <- exact_mean_test(
        richness,
        groups
    )

    shannon_test <- exact_mean_test(
        shannon,
        groups
    )

    simpson_test <- exact_mean_test(
        simpson,
        groups
    )

    alpha_tests <- data.frame(
        Metric = c(
            "Richness",
            "Shannon",
            "Simpson"
        ),

        Commercial_mean = c(
            mean(
                richness[
                    groups == "Commercial"
                ]
            ),
            mean(
                shannon[
                    groups == "Commercial"
                ]
            ),
            mean(
                simpson[
                    groups == "Commercial"
                ]
            )
        ),

        FreeRange_mean = c(
            mean(
                richness[
                    groups == "Free-range"
                ]
            ),
            mean(
                shannon[
                    groups == "Free-range"
                ]
            ),
            mean(
                simpson[
                    groups == "Free-range"
                ]
            )
        ),

        Commercial_minus_FreeRange = c(
            richness_test$difference,
            shannon_test$difference,
            simpson_test$difference
        ),

        Exact_P = c(
            richness_test$exact_p,
            shannon_test$exact_p,
            simpson_test$exact_p
        )
    )

    write.table(
        alpha_tests,
        file = file.path(
            outdir,
            paste0(
                tolower(dataset_name),
                "_alpha_exact_tests.tsv"
            )
        ),
        sep = "\t",
        quote = FALSE,
        row.names = FALSE
    )

    # --------------------------------------------------------
    # GLOBAL STATISTICS
    # --------------------------------------------------------

    global_stats <- data.frame(
        Dataset = dataset_name,

        Number_of_features =
            ncol(X),

        PCoA1_variance_pct =
            axis1_pct,

        PCoA2_variance_pct =
            axis2_pct,

        PERMANOVA_F =
            observed_F,

        PERMANOVA_R2 =
            observed_R2,

        PERMANOVA_exact_P =
            permanova_p,

        PERMDISP_F =
            observed_disp_F,

        PERMDISP_exact_P =
            permdisp_p,

        Commercial_centroid_mean =
            mean(
                bd_obs$distances[
                    groups ==
                        "Commercial"
                ]
            ),

        FreeRange_centroid_mean =
            mean(
                bd_obs$distances[
                    groups ==
                        "Free-range"
                ]
            ),

        stringsAsFactors = FALSE
    )

    write.table(
        global_stats,
        file = file.path(
            outdir,
            paste0(
                tolower(dataset_name),
                "_global_statistics.tsv"
            )
        ),
        sep = "\t",
        quote = FALSE,
        row.names = FALSE
    )

    list(
        global = global_stats,
        alpha = alpha,
        alpha_tests = alpha_tests,
        distance = distance_summary
    )
}

# ============================================================
# 8. LOAD MATRICES
# ============================================================

ec <- read_matrix(
    ec_file
)

ko <- read_matrix(
    ko_file
)

# ============================================================
# 9. RUN ANALYSES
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
# 10. COMBINED GLOBAL STATISTICS
# ============================================================

combined_global <- rbind(
    ec_results$global,
    ko_results$global
)

write.table(
    combined_global,
    file = file.path(
        outdir,
        "ec_ko_global_statistics.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

# ============================================================
# 11. SUMMARY REPORT
# ============================================================

summary_file <- file.path(
    outdir,
    "ec_ko_global_summary.txt"
)

sink(summary_file)

cat(
    "GLOBAL EC AND KO FUNCTIONAL DIVERSITY\n"
)

cat(
    "=====================================\n\n"
)

for (
    dataset in c("EC", "KO")
) {

    res <- if (
        dataset == "EC"
    ) {
        ec_results
    } else {
        ko_results
    }

    g <- res$global

    cat(
        "-------------------------------------\n"
    )

    cat(
        dataset,
        "\n"
    )

    cat(
        "-------------------------------------\n"
    )

    cat(
        "Features:",
        g$Number_of_features,
        "\n"
    )

    cat(
        sprintf(
            "PCoA1: %.2f%%\n",
            g$PCoA1_variance_pct
        )
    )

    cat(
        sprintf(
            "PCoA2: %.2f%%\n",
            g$PCoA2_variance_pct
        )
    )

    cat(
        sprintf(
            "PERMANOVA pseudo-F: %.6f\n",
            g$PERMANOVA_F
        )
    )

    cat(
        sprintf(
            "PERMANOVA R2: %.6f\n",
            g$PERMANOVA_R2
        )
    )

    cat(
        sprintf(
            "PERMANOVA exact P: %.3f\n",
            g$PERMANOVA_exact_P
        )
    )

    cat(
        sprintf(
            "PERMDISP F: %.6f\n",
            g$PERMDISP_F
        )
    )

    cat(
        sprintf(
            "PERMDISP exact P: %.3f\n",
            g$PERMDISP_exact_P
        )
    )

    cat(
        sprintf(
            "Mean centroid distance, Commercial: %.6f\n",
            g$Commercial_centroid_mean
        )
    )

    cat(
        sprintf(
            "Mean centroid distance, Free-range: %.6f\n\n",
            g$FreeRange_centroid_mean
        )
    )

    cat(
        "Bray-Curtis distances:\n"
    )

    print(
        res$distance,
        row.names = FALSE
    )

    cat(
        "\nAlpha diversity:\n"
    )

    print(
        res$alpha,
        row.names = FALSE
    )

    cat(
        "\nExact alpha-diversity tests:\n"
    )

    print(
        res$alpha_tests,
        row.names = FALSE
    )

    cat("\n")
}

cat(
    "-------------------------------------\n"
)

cat(
    "STATISTICAL NOTE\n"
)

cat(
    "-------------------------------------\n"
)

cat(
    paste0(
        "The six biological units are independent farm-level ",
        "composite metagenomes, with three Commercial and three ",
        "Free-range farms. All 20 possible 3-vs-3 allocations ",
        "were enumerated. For two-sided group comparisons and ",
        "the symmetric two-group PERMANOVA partition, the ",
        "effective minimum attainable exact P-value is 0.10. ",
        "Results should therefore be interpreted primarily using ",
        "effect sizes, ordination, within-group heterogeneity, ",
        "and consistency across annotation systems.\n"
    )
)

sink()

cat("\n")
cat(readLines(summary_file), sep = "\n")
cat("\n")

