#!/usr/bin/env Rscript

candidate_file <- paste0(
    "/data/poultry_metagenome/results/functional/humann/",
    "pathway_comparison/pathways_cliffs_delta_1.tsv"
)

classified_file <- paste0(
    "/data/poultry_metagenome/results/functional/humann/",
    "taxon_contributions/",
    "candidate_pathway_taxon_contributions_classified.tsv"
)

outdir <- paste0(
    "/data/poultry_metagenome/results/functional/humann/",
    "taxon_contributions"
)

cand <- read.delim(
    candidate_file,
    sep="\t",
    header=TRUE,
    check.names=FALSE,
    quote="",
    stringsAsFactors=FALSE
)

tax <- read.delim(
    classified_file,
    sep="\t",
    header=TRUE,
    check.names=FALSE,
    quote="",
    stringsAsFactors=FALSE
)

results <- vector("list", nrow(cand))

for (i in seq_len(nrow(cand))) {

    p <- cand$Pathway[i]
    pathway_direction <- cand$Direction[i]
    pathway_diff <- cand$Mean_difference_CPM[i]

    x <- tax[tax$Pathway == p, , drop=FALSE]

    # --------------------------------------------------------
    # No classified contribution at all
    # --------------------------------------------------------

    if (nrow(x) == 0) {

        results[[i]] <- data.frame(
            Pathway = p,
            Pathway_direction = pathway_direction,
            Pathway_log2FC =
                cand$Log2FC_Commercial_vs_FreeRange[i],
            Pathway_mean_difference_CPM =
                pathway_diff,

            Commercial_classified_fraction_pct = 0,
            FreeRange_classified_fraction_pct = 0,

            Best_concordant_taxon = NA,
            Taxon_Commercial_CPM = NA,
            Taxon_FreeRange_CPM = NA,
            Taxon_difference_CPM = NA,
            Directional_difference_explained_pct = NA,
            Relevant_group_contribution_pct = NA,
            Attribution_strength = "Unresolved",
            Status = "No classified taxon",

            stringsAsFactors=FALSE
        )

        next
    }

    # Total fraction attributable to named taxa
    c_resolved <- sum(
        x$Commercial_mean_contribution_pct,
        na.rm=TRUE
    )

    f_resolved <- sum(
        x$FreeRange_mean_contribution_pct,
        na.rm=TRUE
    )

    # Difference for every classified taxon
    x$Taxon_difference_CPM <-
        x$Commercial_mean_CPM -
        x$FreeRange_mean_CPM

    # --------------------------------------------------------
    # Keep taxa moving in SAME direction as pathway
    # --------------------------------------------------------

    if (pathway_direction == "Commercial") {

        y <- x[
            x$Taxon_difference_CPM > 0,
            ,
            drop=FALSE
        ]

        if (nrow(y) > 0) {
            best <- y[
                which.max(y$Taxon_difference_CPM),
                ,
                drop=FALSE
            ]
        }

    } else {

        y <- x[
            x$Taxon_difference_CPM < 0,
            ,
            drop=FALSE
        ]

        if (nrow(y) > 0) {
            best <- y[
                which.min(y$Taxon_difference_CPM),
                ,
                drop=FALSE
            ]
        }
    }

    # --------------------------------------------------------
    # Classified taxa exist but none follow pathway direction
    # --------------------------------------------------------

    if (nrow(y) == 0) {

        results[[i]] <- data.frame(
            Pathway = p,
            Pathway_direction = pathway_direction,
            Pathway_log2FC =
                cand$Log2FC_Commercial_vs_FreeRange[i],
            Pathway_mean_difference_CPM =
                pathway_diff,

            Commercial_classified_fraction_pct =
                c_resolved,

            FreeRange_classified_fraction_pct =
                f_resolved,

            Best_concordant_taxon = NA,
            Taxon_Commercial_CPM = NA,
            Taxon_FreeRange_CPM = NA,
            Taxon_difference_CPM = NA,
            Directional_difference_explained_pct = 0,
            Relevant_group_contribution_pct = 0,
            Attribution_strength = "None",
            Status = "No classified taxon concordant with pathway",

            stringsAsFactors=FALSE
        )

        next
    }

    # --------------------------------------------------------
    # Fraction of pathway difference explained by this taxon
    # --------------------------------------------------------

    explained <- ifelse(
        abs(pathway_diff) > 0,
        100 *
        abs(best$Taxon_difference_CPM) /
        abs(pathway_diff),
        NA
    )

    # Contribution percentage in the management group
    # where the pathway itself is enriched
    relevant_pct <- if (
        pathway_direction == "Commercial"
    ) {
        best$Commercial_mean_contribution_pct
    } else {
        best$FreeRange_mean_contribution_pct
    }

    strength <- if (
        relevant_pct >= 20
    ) {
        "Strong"
    } else if (
        relevant_pct >= 10
    ) {
        "Substantial"
    } else if (
        relevant_pct >= 5
    ) {
        "Moderate"
    } else if (
        relevant_pct >= 1
    ) {
        "Weak"
    } else {
        "Trace"
    }

    results[[i]] <- data.frame(
        Pathway = p,
        Pathway_direction = pathway_direction,
        Pathway_log2FC =
            cand$Log2FC_Commercial_vs_FreeRange[i],
        Pathway_mean_difference_CPM =
            pathway_diff,

        Commercial_classified_fraction_pct =
            c_resolved,

        FreeRange_classified_fraction_pct =
            f_resolved,

        Best_concordant_taxon =
            best$Taxon,

        Taxon_Commercial_CPM =
            best$Commercial_mean_CPM,

        Taxon_FreeRange_CPM =
            best$FreeRange_mean_CPM,

        Taxon_difference_CPM =
            best$Taxon_difference_CPM,

        Directional_difference_explained_pct =
            explained,

        Relevant_group_contribution_pct =
            relevant_pct,

        Attribution_strength =
            strength,

        Status =
            "Direction-concordant classified contributor",

        stringsAsFactors=FALSE
    )
}

out <- do.call(rbind, results)

# Rank resolved pathways by contribution strength
out$Abs_pathway_log2FC <- abs(out$Pathway_log2FC)

rank_order <- order(
    is.na(out$Best_concordant_taxon),
    -out$Relevant_group_contribution_pct,
    -out$Directional_difference_explained_pct,
    -out$Abs_pathway_log2FC
)

out <- out[rank_order, ]

write.table(
    out,
    file=file.path(
        outdir,
        "candidate_pathway_direction_concordant_taxa.tsv"
    ),
    sep="\t",
    quote=FALSE,
    row.names=FALSE
)

# ------------------------------------------------------------
# SUMMARY
# ------------------------------------------------------------

summary_file <- file.path(
    outdir,
    "candidate_pathway_direction_concordant_summary.txt"
)

sink(summary_file)

cat("DIRECTION-CONCORDANT TAXON ATTRIBUTION\n")
cat("======================================\n\n")

cat("Candidate pathways:", nrow(out), "\n")

cat(
    "Pathways with no classified taxon:",
    sum(out$Status == "No classified taxon"),
    "\n"
)

cat(
    "Pathways with a direction-concordant classified taxon:",
    sum(
        out$Status ==
        "Direction-concordant classified contributor"
    ),
    "\n"
)

cat(
    "Pathways with classified taxa but none concordant:",
    sum(
        out$Status ==
        "No classified taxon concordant with pathway"
    ),
    "\n\n"
)

cat("ATTRIBUTION STRENGTH\n")
cat("--------------------\n")
print(table(out$Attribution_strength))

cat("\nCommercial-associated candidates:\n")
cat(
    sum(out$Pathway_direction == "Commercial"),
    "\n"
)

cat("Free-range-associated candidates:\n")
cat(
    sum(out$Pathway_direction == "Free-range"),
    "\n"
)

sink()

cat(readLines(summary_file), sep="\n")
cat("\n")
