#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(vegan)
    library(ggplot2)
})

# ============================================================
# PATHS
# ============================================================

infile <- paste0(
    "/data/poultry_metagenome/results/functional/humann/",
    "analysis_ready/pathways/",
    "pathabundance_metacyc_characterized_cpm.tsv"
)

outdir <- paste0(
    "/data/poultry_metagenome/results/functional/humann/",
    "beta_diversity"
)

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# ============================================================
# LOAD HUMANN PATHWAY TABLE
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

features <- tab[[1]]

X <- as.matrix(tab[, -1, drop = FALSE])
storage.mode(X) <- "numeric"
rownames(X) <- features

# Samples must be rows for vegan
X <- t(X)

# Clean HUMAnN suffix from sample names
sample_ids <- sub("_Abundance-CPM$", "", rownames(X))
rownames(X) <- sample_ids

# ============================================================
# METADATA
# ============================================================

group <- ifelse(
    grepl("^GHJTC", sample_ids),
    "Commercial",
    ifelse(grepl("^GHJTF", sample_ids), "Free-range", NA)
)

if (any(is.na(group))) {
    stop("Could not assign management group to every sample.")
}

metadata <- data.frame(
    Sample = sample_ids,
    Group = factor(group, levels = c("Commercial", "Free-range")),
    stringsAsFactors = FALSE
)

rownames(metadata) <- metadata$Sample

write.table(
    metadata,
    file = file.path(outdir, "functional_metadata.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

# ============================================================
# INPUT QC
# ============================================================

if (nrow(X) != 6) {
    stop(paste("Expected 6 samples, found", nrow(X)))
}

if (ncol(X) != 585) {
    warning(paste("Expected 585 pathways, found", ncol(X)))
}

if (anyNA(X)) {
    stop("NA values found in pathway matrix.")
}

if (any(X < 0)) {
    stop("Negative pathway abundances found.")
}

# ============================================================
# BRAY-CURTIS DISTANCES
# ============================================================

bray <- vegdist(X, method = "bray")

bray_matrix <- as.matrix(bray)

write.table(
    bray_matrix,
    file = file.path(outdir, "bray_curtis_distance_matrix.tsv"),
    sep = "\t",
    quote = FALSE,
    col.names = NA
)

# ============================================================
# PCoA
# Lingoes correction handles non-Euclidean Bray-Curtis
# ============================================================

pcoa <- wcmdscale(
    bray,
    k = 2,
    eig = TRUE,
    add = "lingoes"
)

coords <- as.data.frame(pcoa$points[, 1:2, drop = FALSE])

colnames(coords) <- c("PCoA1", "PCoA2")

coords$Sample <- rownames(coords)

coords <- merge(
    coords,
    metadata,
    by = "Sample",
    sort = FALSE
)

# Restore original sample order
coords <- coords[match(sample_ids, coords$Sample), ]

positive_eigs <- pcoa$eig[pcoa$eig > 0]

axis1_pct <- 100 * pcoa$eig[1] / sum(positive_eigs)
axis2_pct <- 100 * pcoa$eig[2] / sum(positive_eigs)

write.table(
    coords,
    file = file.path(outdir, "functional_pcoa_coordinates.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

# ============================================================
# PUBLICATION-READY PCoA
# No confidence ellipse because n=3/group
# ============================================================

p <- ggplot(
    coords,
    aes(
        x = PCoA1,
        y = PCoA2,
        shape = Group
    )
) +
    geom_hline(
        yintercept = 0,
        linetype = "dashed",
        linewidth = 0.35
    ) +
    geom_vline(
        xintercept = 0,
        linetype = "dashed",
        linewidth = 0.35
    ) +
    geom_point(size = 4) +
    geom_text(
        aes(label = Sample),
        nudge_y = 0.008,
        size = 3.5,
        show.legend = FALSE
    ) +
    scale_shape_manual(
        values = c(
            "Commercial" = 16,
            "Free-range" = 17
        )
    ) +
    labs(
        x = sprintf("PCoA1 (%.1f%%)", axis1_pct),
        y = sprintf("PCoA2 (%.1f%%)", axis2_pct),
        shape = "Management system"
    ) +
    theme_classic(base_size = 12) +
    theme(
        legend.position = "right",
        axis.title = element_text(face = "bold")
    )

ggsave(
    file.path(outdir, "functional_pathway_PCoA.pdf"),
    p,
    width = 7,
    height = 5.5
)

ggsave(
    file.path(outdir, "functional_pathway_PCoA.png"),
    p,
    width = 7,
    height = 5.5,
    dpi = 600
)

# ============================================================
# EXACT PERMANOVA
#
# Six independent farm composites:
# 3 Commercial vs 3 Free-range
#
# There are choose(6,3) = 20 possible label assignments.
# We enumerate ALL 20.
# ============================================================

permanova_stats <- function(D, grp) {

    Dmat <- as.matrix(D)
    n <- nrow(Dmat)

    J <- diag(n) - matrix(1 / n, n, n)

    G <- -0.5 * J %*% (Dmat^2) %*% J

    grp <- factor(grp)

    Xmod <- model.matrix(~ grp)

    H <- Xmod %*%
         solve(crossprod(Xmod)) %*%
         t(Xmod)

    ss_model <- sum(diag(H %*% G))
    ss_total <- sum(diag(G))
    ss_resid <- ss_total - ss_model

    df_model <- nlevels(grp) - 1
    df_resid <- n - nlevels(grp)

    Fstat <- (ss_model / df_model) /
             (ss_resid / df_resid)

    R2 <- ss_model / ss_total

    return(
        c(
            F = Fstat,
            R2 = R2,
            SS_model = ss_model,
            SS_residual = ss_resid
        )
    )
}

observed_perm <- permanova_stats(
    bray,
    metadata$Group
)

# All 20 assignments of 3 samples to "Commercial"
combinations <- combn(
    seq_len(nrow(metadata)),
    3,
    simplify = FALSE
)

perm_results <- do.call(
    rbind,
    lapply(
        seq_along(combinations),
        function(j) {

            idx <- combinations[[j]]

            g <- rep("Free-range", nrow(metadata))
            g[idx] <- "Commercial"

            stats <- permanova_stats(bray, g)

            data.frame(
                Permutation = j,
                Commercial_samples = paste(
                    metadata$Sample[idx],
                    collapse = ","
                ),
                F = stats["F"],
                R2 = stats["R2"],
                stringsAsFactors = FALSE
            )
        }
    )
)

exact_p <- mean(
    perm_results$F >=
    (observed_perm["F"] - 1e-12)
)

write.table(
    perm_results,
    file = file.path(
        outdir,
        "exact_permanova_all20_permutations.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

# ============================================================
# EXACT PERMDISP
#
# Recompute group centroids for every one of the 20 possible
# label assignments.
# ============================================================

dispersion_F <- function(D, grp) {

    grp <- factor(grp)

    bd <- betadisper(
        D,
        grp,
        type = "centroid",
        bias.adjust = FALSE
    )

    a <- anova(bd)

    as.numeric(a[1, "F value"])
}

observed_disp_F <- dispersion_F(
    bray,
    metadata$Group
)

disp_perm <- sapply(
    combinations,
    function(idx) {

        g <- rep("Free-range", nrow(metadata))
        g[idx] <- "Commercial"

        dispersion_F(bray, g)
    }
)

disp_exact_p <- mean(
    disp_perm >=
    (observed_disp_F - 1e-12)
)

observed_bd <- betadisper(
    bray,
    metadata$Group,
    type = "centroid"
)

dispersion_table <- data.frame(
    Sample = names(observed_bd$distances),
    Group = metadata[
        names(observed_bd$distances),
        "Group"
    ],
    Distance_to_centroid =
        as.numeric(observed_bd$distances),
    stringsAsFactors = FALSE
)

write.table(
    dispersion_table,
    file = file.path(
        outdir,
        "distance_to_group_centroid.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

# ============================================================
# WITHIN- AND BETWEEN-GROUP BRAY-CURTIS DISTANCES
# ============================================================

pairwise <- data.frame()

for (i in 1:(nrow(bray_matrix) - 1)) {

    for (j in (i + 1):nrow(bray_matrix)) {

        s1 <- rownames(bray_matrix)[i]
        s2 <- rownames(bray_matrix)[j]

        g1 <- as.character(metadata[s1, "Group"])
        g2 <- as.character(metadata[s2, "Group"])

        comparison <- if (g1 == g2) {
            paste0("Within_", g1)
        } else {
            "Between_groups"
        }

        pairwise <- rbind(
            pairwise,
            data.frame(
                Sample1 = s1,
                Sample2 = s2,
                Group1 = g1,
                Group2 = g2,
                Comparison = comparison,
                Bray_Curtis = bray_matrix[i, j],
                stringsAsFactors = FALSE
            )
        )
    }
}

write.table(
    pairwise,
    file = file.path(
        outdir,
        "pairwise_bray_curtis_distances.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

distance_summary <- aggregate(
    Bray_Curtis ~ Comparison,
    data = pairwise,
    FUN = function(x) {
        c(
            n = length(x),
            mean = mean(x),
            median = median(x),
            min = min(x),
            max = max(x)
        )
    }
)

distance_summary2 <- data.frame(
    Comparison = distance_summary$Comparison,
    n = distance_summary$Bray_Curtis[, "n"],
    Mean = distance_summary$Bray_Curtis[, "mean"],
    Median = distance_summary$Bray_Curtis[, "median"],
    Min = distance_summary$Bray_Curtis[, "min"],
    Max = distance_summary$Bray_Curtis[, "max"]
)

write.table(
    distance_summary2,
    file = file.path(
        outdir,
        "bray_curtis_distance_summary.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

# ============================================================
# SUMMARY REPORT
# ============================================================

commercial_disp <- mean(
    observed_bd$distances[
        metadata[names(observed_bd$distances), "Group"] ==
        "Commercial"
    ]
)

freerange_disp <- mean(
    observed_bd$distances[
        metadata[names(observed_bd$distances), "Group"] ==
        "Free-range"
    ]
)

summary_file <- file.path(
    outdir,
    "functional_beta_diversity_summary.txt"
)

sink(summary_file)

cat("FUNCTIONAL PATHWAY BETA-DIVERSITY ANALYSIS\n")
cat("==========================================\n\n")

cat("Input matrix:\n")
cat(infile, "\n\n")

cat("Samples:", nrow(X), "\n")
cat("MetaCyc pathways:", ncol(X), "\n\n")

cat("Groups:\n")
print(table(metadata$Group))

cat("\nPCoA\n")
cat("----\n")
cat(
    sprintf(
        "PCoA1 explained: %.2f%%\n",
        axis1_pct
    )
)
cat(
    sprintf(
        "PCoA2 explained: %.2f%%\n",
        axis2_pct
    )
)

cat("\nEXACT PERMANOVA\n")
cat("----------------\n")
cat(
    sprintf(
        "Pseudo-F: %.6f\n",
        observed_perm["F"]
    )
)
cat(
    sprintf(
        "R-squared: %.6f\n",
        observed_perm["R2"]
    )
)
cat(
    "Number of enumerated assignments:",
    length(combinations),
    "\n"
)
cat(
    sprintf(
        "Exact P-value: %.6f\n",
        exact_p
    )
)

cat("\nEXACT PERMDISP\n")
cat("--------------\n")
cat(
    sprintf(
        "Observed F: %.6f\n",
        observed_disp_F
    )
)
cat(
    sprintf(
        "Exact P-value: %.6f\n",
        disp_exact_p
    )
)
cat(
    sprintf(
        "Mean distance to centroid - Commercial: %.6f\n",
        commercial_disp
    )
)
cat(
    sprintf(
        "Mean distance to centroid - Free-range: %.6f\n",
        freerange_disp
    )
)

cat("\nBRAY-CURTIS DISTANCE SUMMARY\n")
cat("----------------------------\n")
print(distance_summary2, row.names = FALSE)

cat("\nInterpretation note:\n")
cat(
    paste0(
        "With 6 independent farm-level composite metagenomes ",
        "(3 per management system), all choose(6,3)=20 label ",
        "assignments were enumerated. Because complementary ",
        "group assignments produce the same two-group ",
        "pseudo-F statistic, the smallest attainable exact ",
        "P-value is 0.10.\n"
    )
)

sink()

cat("\nAnalysis completed successfully.\n")
cat("Results directory:\n")
cat(outdir, "\n\n")
cat("Key summary:\n\n")

cat(readLines(summary_file), sep = "\n")
cat("\n")
