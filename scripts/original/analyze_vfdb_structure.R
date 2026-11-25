#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(vegan)
})

matrix_file <- "results/virulome/analysis/VFDB_gene_presence_absence_matrix.tsv"
category_file <- "results/virulome/analysis/VFDB_category_gene_counts.tsv"
outdir <- "results/virulome/analysis"

samples <- c(
    "GHJTC01A",
    "GHJTC02A",
    "GHJTC03A",
    "GHJTF01A",
    "GHJTF02A",
    "GHJTF03A"
)

group <- factor(
    c(
        rep("Commercial", 3),
        rep("Free_range", 3)
    ),
    levels = c(
        "Commercial",
        "Free_range"
    )
)

metadata <- data.frame(
    Sample = samples,
    Group = group,
    row.names = samples
)

# ------------------------------------------------------------
# Load gene presence/absence matrix
# ------------------------------------------------------------

x <- read.delim(
    matrix_file,
    header = TRUE,
    row.names = 1,
    check.names = FALSE,
    sep = "\t"
)

comm <- t(as.matrix(x))
comm <- comm[samples, , drop = FALSE]

storage.mode(comm) <- "numeric"

# ------------------------------------------------------------
# Exact scalar 3-vs-3 permutation test
# ------------------------------------------------------------

exact_scalar_test <- function(values) {

    obs <- abs(
        mean(values[1:3]) -
        mean(values[4:6])
    )

    combs <- combn(1:6, 3)

    diffs <- apply(
        combs,
        2,
        function(idx) {

            other <- setdiff(
                1:6,
                idx
            )

            abs(
                mean(values[idx]) -
                mean(values[other])
            )
        }
    )

    mean(
        diffs >= obs - 1e-12
    )
}

# ------------------------------------------------------------
# Virulence-gene richness
# ------------------------------------------------------------

richness <- rowSums(comm > 0)

richness_table <- data.frame(
    Sample = samples,
    Group = group,
    VFDB_gene_richness = richness
)

write.table(
    richness_table,
    file = file.path(
        outdir,
        "VFDB_sample_gene_richness.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

richness_p <- exact_scalar_test(
    richness
)

# ------------------------------------------------------------
# Binary Jaccard distance
# ------------------------------------------------------------

jaccard <- vegdist(
    comm,
    method = "jaccard",
    binary = TRUE
)

jaccard_matrix <- as.matrix(
    jaccard
)

write.table(
    jaccard_matrix,
    file = file.path(
        outdir,
        "VFDB_Jaccard_distance_matrix.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    col.names = NA
)

# ------------------------------------------------------------
# Observed PERMANOVA
# ------------------------------------------------------------

obs_fit <- adonis2(
    jaccard ~ Group,
    data = metadata,
    permutations = 0
)

obs_F <- obs_fit$F[1]
obs_R2 <- obs_fit$R2[1]

# ------------------------------------------------------------
# Exact 3-vs-3 PERMANOVA
# ------------------------------------------------------------

combinations <- combn(
    samples,
    3,
    simplify = FALSE
)

perm_F <- numeric(
    length(combinations)
)

for (i in seq_along(combinations)) {

    commercial_set <- combinations[[i]]

    perm_group <- factor(
        ifelse(
            samples %in% commercial_set,
            "Commercial",
            "Free_range"
        ),
        levels = c(
            "Commercial",
            "Free_range"
        )
    )

    perm_metadata <- data.frame(
        Group = perm_group,
        row.names = samples
    )

    fit <- adonis2(
        jaccard ~ Group,
        data = perm_metadata,
        permutations = 0
    )

    perm_F[i] <- fit$F[1]
}

permanova_p <- mean(
    perm_F >= obs_F - 1e-12
)

# ------------------------------------------------------------
# Dispersion
# ------------------------------------------------------------

bd <- betadisper(
    jaccard,
    group,
    type = "centroid",
    bias.adjust = TRUE
)

dispersion_means <- tapply(
    bd$distances,
    group,
    mean
)

obs_disp_diff <- abs(
    dispersion_means["Commercial"] -
    dispersion_means["Free_range"]
)

perm_disp_diff <- numeric(
    length(combinations)
)

for (i in seq_along(combinations)) {

    commercial_set <- combinations[[i]]

    g <- factor(
        ifelse(
            samples %in% commercial_set,
            "Commercial",
            "Free_range"
        ),
        levels = c(
            "Commercial",
            "Free_range"
        )
    )

    temp <- betadisper(
        jaccard,
        g,
        type = "centroid",
        bias.adjust = TRUE
    )

    means <- tapply(
        temp$distances,
        g,
        mean
    )

    perm_disp_diff[i] <- abs(
        means["Commercial"] -
        means["Free_range"]
    )
}

dispersion_p <- mean(
    perm_disp_diff >=
    obs_disp_diff - 1e-12
)

# ------------------------------------------------------------
# Mean within-group Jaccard distances
# ------------------------------------------------------------

mean_within <- function(ids) {

    m <- jaccard_matrix[
        ids,
        ids,
        drop = FALSE
    ]

    mean(
        m[upper.tri(m)]
    )
}

commercial_within <- mean_within(
    samples[1:3]
)

free_within <- mean_within(
    samples[4:6]
)

# ------------------------------------------------------------
# PCoA
# ------------------------------------------------------------

ord <- wcmdscale(
    jaccard,
    k = 2,
    eig = TRUE,
    add = "lingoes"
)

coords <- as.data.frame(
    ord$points
)

colnames(coords)[1:2] <- c(
    "PCoA1",
    "PCoA2"
)

coords$Sample <- rownames(coords)

coords$Group <- metadata[
    coords$Sample,
    "Group"
]

eig <- ord$eig
positive_eig <- eig[eig > 0]

axis1_pct <- 100 *
    eig[1] /
    sum(positive_eig)

axis2_pct <- 100 *
    eig[2] /
    sum(positive_eig)

write.table(
    coords,
    file = file.path(
        outdir,
        "VFDB_Jaccard_PCoA_coordinates.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

pdf(
    file.path(
        outdir,
        "VFDB_Jaccard_PCoA.pdf"
    ),
    width = 7,
    height = 6
)

pch_values <- ifelse(
    coords$Group == "Commercial",
    19,
    17
)

plot(
    coords$PCoA1,
    coords$PCoA2,
    pch = pch_values,
    cex = 1.5,
    xlab = sprintf(
        "PCoA1 (%.1f%%)",
        axis1_pct
    ),
    ylab = sprintf(
        "PCoA2 (%.1f%%)",
        axis2_pct
    ),
    main = "Virulome composition"
)

text(
    coords$PCoA1,
    coords$PCoA2,
    labels = coords$Sample,
    pos = 3,
    cex = 0.8
)

legend(
    "topright",
    legend = c(
        "Commercial",
        "Free-range"
    ),
    pch = c(19, 17),
    bty = "n"
)

dev.off()

# ------------------------------------------------------------
# Category-level counts
# ------------------------------------------------------------

catmat <- read.delim(
    category_file,
    header = TRUE,
    row.names = 1,
    check.names = FALSE,
    sep = "\t"
)

catmat <- t(
    as.matrix(catmat)
)

catmat <- catmat[
    samples,
    ,
    drop = FALSE
]

storage.mode(catmat) <- "numeric"

category_results <- data.frame()

for (category in colnames(catmat)) {

    values <- catmat[, category]

    cmean <- mean(
        values[1:3]
    )

    fmean <- mean(
        values[4:6]
    )

    category_results <- rbind(
        category_results,
        data.frame(
            Category = category,
            Commercial_mean = cmean,
            Free_range_mean = fmean,
            Difference_C_minus_FR =
                cmean - fmean,
            Exact_P =
                exact_scalar_test(values)
        )
    )
}

category_results <- category_results[
    order(
        -abs(
            category_results$Difference_C_minus_FR
        )
    ),
]

write.table(
    category_results,
    file = file.path(
        outdir,
        "VFDB_category_group_comparison.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

# ------------------------------------------------------------
# Console report
# ------------------------------------------------------------

cat(
    "===== VIRULOME RICHNESS =====\n\n"
)

for (i in seq_along(samples)) {

    cat(
        sprintf(
            "%-10s %-11s richness=%d\n",
            samples[i],
            as.character(group[i]),
            richness[i]
        )
    )
}

cat("\n")

cat(
    sprintf(
        "Commercial mean richness = %.2f\n",
        mean(richness[1:3])
    )
)

cat(
    sprintf(
        "Free-range mean richness = %.2f\n",
        mean(richness[4:6])
    )
)

cat(
    sprintf(
        "Exact two-sided richness P = %.3f\n",
        richness_p
    )
)

cat(
    "\n===== VIRULOME JACCARD PERMANOVA =====\n\n"
)

cat(
    sprintf(
        "Pseudo-F = %.4f\n",
        obs_F
    )
)

cat(
    sprintf(
        "R2       = %.4f\n",
        obs_R2
    )
)

cat(
    sprintf(
        "Exact P  = %.3f\n",
        permanova_p
    )
)

cat("\n")

cat(
    sprintf(
        "Mean within-commercial Jaccard = %.4f\n",
        commercial_within
    )
)

cat(
    sprintf(
        "Mean within-free-range Jaccard = %.4f\n",
        free_within
    )
)

cat(
    "\n===== DISPERSION =====\n\n"
)

cat(
    sprintf(
        "Commercial distance to centroid = %.4f\n",
        dispersion_means["Commercial"]
    )
)

cat(
    sprintf(
        "Free-range distance to centroid = %.4f\n",
        dispersion_means["Free_range"]
    )
)

cat(
    sprintf(
        "Exact dispersion P = %.3f\n",
        dispersion_p
    )
)

cat(
    "\n===== PCoA =====\n\n"
)

cat(
    sprintf(
        "PCoA1 = %.2f%%\n",
        axis1_pct
    )
)

cat(
    sprintf(
        "PCoA2 = %.2f%%\n",
        axis2_pct
    )
)

cat(
    "\n===== VIRULENCE CATEGORIES =====\n\n"
)

print(
    category_results,
    row.names = FALSE
)

