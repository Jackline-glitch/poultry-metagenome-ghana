#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(vegan)
})

infile <- "results/resistome/analysis/KMA_ResFinder_relative_abundance_matrix.tsv"
outdir <- "results/resistome/analysis"

# ------------------------------------------------------------
# Read gene x sample matrix
# ------------------------------------------------------------

x <- read.delim(
    infile,
    header = TRUE,
    row.names = 1,
    check.names = FALSE,
    sep = "\t"
)

comm <- t(as.matrix(x))

samples <- rownames(comm)

expected_order <- c(
    "GHJTC01A",
    "GHJTC02A",
    "GHJTC03A",
    "GHJTF01A",
    "GHJTF02A",
    "GHJTF03A"
)

if (!all(samples == expected_order)) {
    comm <- comm[expected_order, , drop = FALSE]
    samples <- rownames(comm)
}

metadata <- data.frame(
    Sample = samples,
    Group = factor(
        c(
            rep("Commercial", 3),
            rep("Free_range", 3)
        ),
        levels = c("Commercial", "Free_range")
    ),
    row.names = samples
)

# ------------------------------------------------------------
# Bray-Curtis distances
# ------------------------------------------------------------

bray <- vegdist(
    comm,
    method = "bray"
)

bray_matrix <- as.matrix(bray)

write.table(
    bray_matrix,
    file = file.path(
        outdir,
        "KMA_ResFinder_Bray_Curtis_distance_matrix.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    col.names = NA
)

# ------------------------------------------------------------
# Observed PERMANOVA
# ------------------------------------------------------------

obs_fit <- adonis2(
    comm ~ Group,
    data = metadata,
    method = "bray",
    permutations = 0
)

obs_F <- obs_fit$F[1]
obs_R2 <- obs_fit$R2[1]

# ------------------------------------------------------------
# EXACT 3-vs-3 label permutations
#
# There are choose(6,3) = 20 assignments.
# Complementary assignments yield the same two-group statistic.
# ------------------------------------------------------------

combinations <- combn(
    samples,
    3,
    simplify = FALSE
)

perm_F <- numeric(length(combinations))

for (i in seq_along(combinations)) {

    commercial_set <- combinations[[i]]

    perm_group <- factor(
        ifelse(
            samples %in% commercial_set,
            "Commercial",
            "Free_range"
        ),
        levels = c("Commercial", "Free_range")
    )

    perm_metadata <- data.frame(
        Group = perm_group,
        row.names = samples
    )

    fit <- adonis2(
        comm ~ Group,
        data = perm_metadata,
        method = "bray",
        permutations = 0
    )

    perm_F[i] <- fit$F[1]
}

exact_p <- mean(
    perm_F >= obs_F - 1e-12
)

# ------------------------------------------------------------
# PCoA
# Lingoes correction handles non-Euclidean Bray-Curtis
# ------------------------------------------------------------

ord <- wcmdscale(
    bray,
    k = 2,
    eig = TRUE,
    add = "lingoes"
)

coords <- as.data.frame(ord$points)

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

axis1_pct <- 100 * eig[1] / sum(positive_eig)
axis2_pct <- 100 * eig[2] / sum(positive_eig)

write.table(
    coords,
    file = file.path(
        outdir,
        "KMA_ResFinder_PCoA_coordinates.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

# ------------------------------------------------------------
# Group dispersion
# ------------------------------------------------------------

bd <- betadisper(
    bray,
    metadata$Group,
    type = "centroid",
    bias.adjust = TRUE
)

obs_disp <- tapply(
    bd$distances,
    metadata$Group,
    mean
)

obs_disp_diff <- abs(
    obs_disp["Commercial"] -
    obs_disp["Free_range"]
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
        levels = c("Commercial", "Free_range")
    )

    temp_bd <- betadisper(
        bray,
        g,
        type = "centroid",
        bias.adjust = TRUE
    )

    temp_mean <- tapply(
        temp_bd$distances,
        g,
        mean
    )

    perm_disp_diff[i] <- abs(
        temp_mean["Commercial"] -
        temp_mean["Free_range"]
    )
}

disp_exact_p <- mean(
    perm_disp_diff >= obs_disp_diff - 1e-12
)

# ------------------------------------------------------------
# Mean within-group Bray-Curtis distance
# ------------------------------------------------------------

mean_within_distance <- function(group_samples) {

    d <- bray_matrix[
        group_samples,
        group_samples,
        drop = FALSE
    ]

    mean(
        d[upper.tri(d)]
    )
}

commercial_samples <- samples[
    metadata$Group == "Commercial"
]

free_samples <- samples[
    metadata$Group == "Free_range"
]

commercial_within <- mean_within_distance(
    commercial_samples
)

free_within <- mean_within_distance(
    free_samples
)

# ------------------------------------------------------------
# PCoA plot
# ------------------------------------------------------------

pdf(
    file.path(
        outdir,
        "KMA_ResFinder_PCoA.pdf"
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
    main = "Acquired resistome composition"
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
    pch = c(19,17),
    bty = "n"
)

dev.off()

# ------------------------------------------------------------
# Console summary
# ------------------------------------------------------------

cat(
    "===== RESISTOME BRAY-CURTIS ANALYSIS =====\n\n"
)

cat(
    sprintf(
        "PERMANOVA pseudo-F = %.4f\n",
        obs_F
    )
)

cat(
    sprintf(
        "PERMANOVA R2       = %.4f\n",
        obs_R2
    )
)

cat(
    sprintf(
        "Exact two-sided P  = %.3f\n",
        exact_p
    )
)

cat("\n")

cat(
    sprintf(
        "Mean within-commercial Bray-Curtis = %.4f\n",
        commercial_within
    )
)

cat(
    sprintf(
        "Mean within-free-range Bray-Curtis = %.4f\n",
        free_within
    )
)

cat("\n")

cat(
    "===== DISPERSION =====\n"
)

cat(
    sprintf(
        "Commercial mean distance to centroid = %.4f\n",
        obs_disp["Commercial"]
    )
)

cat(
    sprintf(
        "Free-range mean distance to centroid = %.4f\n",
        obs_disp["Free_range"]
    )
)

cat(
    sprintf(
        "Exact dispersion P = %.3f\n",
        disp_exact_p
    )
)

cat("\n")

cat(
    "===== PCoA =====\n"
)

cat(
    sprintf(
        "PCoA1 variance = %.2f%%\n",
        axis1_pct
    )
)

cat(
    sprintf(
        "PCoA2 variance = %.2f%%\n",
        axis2_pct
    )
)

cat("\nFiles written:\n")
cat(
    file.path(
        outdir,
        "KMA_ResFinder_Bray_Curtis_distance_matrix.tsv"
    ),
    "\n"
)
cat(
    file.path(
        outdir,
        "KMA_ResFinder_PCoA_coordinates.tsv"
    ),
    "\n"
)
cat(
    file.path(
        outdir,
        "KMA_ResFinder_PCoA.pdf"
    ),
    "\n"
)
