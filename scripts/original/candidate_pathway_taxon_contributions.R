#!/usr/bin/env Rscript

# ============================================================
# TAXONOMIC CONTRIBUTORS TO 35 CANDIDATE METACYC PATHWAYS
# ============================================================

candidate_file <- paste0(
    "/data/poultry_metagenome/results/functional/humann/",
    "pathway_comparison/pathways_cliffs_delta_1.tsv"
)

strat_file <- paste0(
    "/data/poultry_metagenome/results/functional/humann/",
    "split/pathabundance/",
    "humann_pathabundance_all_cpm_stratified.tsv"
)

whole_unstrat_file <- paste0(
    "/data/poultry_metagenome/results/functional/humann/",
    "analysis_ready/pathways/",
    "pathabundance_metacyc_cpm.tsv"
)

char_file <- paste0(
    "/data/poultry_metagenome/results/functional/humann/",
    "analysis_ready/pathways/",
    "pathabundance_metacyc_characterized_cpm.tsv"
)

outdir <- paste0(
    "/data/poultry_metagenome/results/functional/humann/",
    "taxon_contributions"
)

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# ============================================================
# LOAD CANDIDATE PATHWAYS
# ============================================================

cand <- read.delim(
    candidate_file,
    sep = "\t",
    header = TRUE,
    check.names = FALSE,
    quote = "",
    comment.char = "",
    stringsAsFactors = FALSE
)

candidate_pathways <- unique(cand$Pathway)

cat("Candidate pathways:", length(candidate_pathways), "\n")

# ============================================================
# LOAD UNSTRATIFIED TABLES
# ============================================================

whole <- read.delim(
    whole_unstrat_file,
    sep = "\t",
    header = TRUE,
    check.names = FALSE,
    quote = "",
    comment.char = "",
    stringsAsFactors = FALSE
)

char <- read.delim(
    char_file,
    sep = "\t",
    header = TRUE,
    check.names = FALSE,
    quote = "",
    comment.char = "",
    stringsAsFactors = FALSE
)

rownames(whole) <- whole[[1]]
rownames(char)  <- char[[1]]

whole_mat <- as.matrix(whole[, -1, drop = FALSE])
char_mat  <- as.matrix(char[, -1, drop = FALSE])

storage.mode(whole_mat) <- "numeric"
storage.mode(char_mat)  <- "numeric"

# Clean sample names
clean_names <- function(x) {
    sub("_Abundance-CPM$", "", x)
}

colnames(whole_mat) <- clean_names(colnames(whole_mat))
colnames(char_mat)  <- clean_names(colnames(char_mat))

samples <- colnames(char_mat)

# ============================================================
# DERIVE SAMPLE-SPECIFIC SCALING FACTORS
#
# characterized-only CPM / original HUMAnN CPM
# ============================================================

common_paths <- intersect(
    rownames(whole_mat),
    rownames(char_mat)
)

scale_factors <- sapply(
    samples,
    function(s) {

        x <- whole_mat[common_paths, s]
        y <- char_mat[common_paths, s]

        valid <- x > 0 & y > 0

        median(y[valid] / x[valid])
    }
)

cat("\nCharacterized-pathway scaling factors:\n")
print(scale_factors)

# ============================================================
# LOAD STRATIFIED PATHWAY TABLE
# ============================================================

strat <- read.delim(
    strat_file,
    sep = "\t",
    header = TRUE,
    check.names = FALSE,
    quote = "",
    comment.char = "",
    stringsAsFactors = FALSE
)

feature_strings <- strat[[1]]

# Split at first "|" only
pathway <- sub("\\|.*$", "", feature_strings)
taxon   <- sub("^[^|]*\\|", "", feature_strings)

keep <- pathway %in% candidate_pathways

strat <- strat[keep, , drop = FALSE]
pathway <- pathway[keep]
taxon <- taxon[keep]

cat("\nStratified rows retained:", nrow(strat), "\n")

X <- as.matrix(strat[, -1, drop = FALSE])
storage.mode(X) <- "numeric"

colnames(X) <- clean_names(colnames(X))

# Match sample order
X <- X[, samples, drop = FALSE]

# ============================================================
# RESCALE STRATIFIED VALUES TO CHARACTERIZED-ONLY CPM
# ============================================================

for (s in samples) {
    X[, s] <- X[, s] * scale_factors[s]
}

commercial <- grepl("^GHJTC", samples)
freerange  <- grepl("^GHJTF", samples)

# ============================================================
# BUILD TAXON CONTRIBUTION SUMMARY
# ============================================================

results <- vector("list", nrow(X))

for (i in seq_len(nrow(X))) {

    p <- pathway[i]
    t <- taxon[i]

    vals <- X[i, ]

    cvals <- vals[commercial]
    fvals <- vals[freerange]

    pathway_vals <- char_mat[p, samples]

    c_path <- pathway_vals[commercial]
    f_path <- pathway_vals[freerange]

    # Per-sample fraction of pathway abundance
    frac <- ifelse(
        pathway_vals > 0,
        100 * vals / pathway_vals,
        0
    )

    c_frac <- frac[commercial]
    f_frac <- frac[freerange]

    results[[i]] <- data.frame(
        Pathway = p,
        Taxon = t,

        Commercial_present_n =
            sum(cvals > 0),

        FreeRange_present_n =
            sum(fvals > 0),

        Commercial_mean_CPM =
            mean(cvals),

        FreeRange_mean_CPM =
            mean(fvals),

        Commercial_mean_contribution_pct =
            mean(c_frac),

        FreeRange_mean_contribution_pct =
            mean(f_frac),

        Overall_mean_CPM =
            mean(vals),

        Overall_mean_contribution_pct =
            mean(frac),

        Log2FC_taxon_CPM =
            log2(
                (mean(cvals) + 1) /
                (mean(fvals) + 1)
            ),

        Direction =
            ifelse(
                mean(cvals) > mean(fvals),
                "Commercial",
                ifelse(
                    mean(cvals) < mean(fvals),
                    "Free-range",
                    "Equal"
                )
            ),

        stringsAsFactors = FALSE
    )
}

res <- do.call(rbind, results)

# ============================================================
# SAVE FULL SUMMARY
# ============================================================

res <- res[
    order(
        res$Pathway,
        -res$Overall_mean_CPM
    ),
]

write.table(
    res,
    file = file.path(
        outdir,
        "candidate_pathway_taxon_contributions_all.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

# ============================================================
# TOP 10 TAXA PER PATHWAY
# ============================================================

top10 <- do.call(
    rbind,
    lapply(
        split(res, res$Pathway),
        function(d) {

            d <- d[
                order(-d$Overall_mean_CPM),
            ]

            head(d, 10)
        }
    )
)

write.table(
    top10,
    file = file.path(
        outdir,
        "candidate_pathway_top10_taxa.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

# ============================================================
# DOMINANT TAXON IN EACH MANAGEMENT SYSTEM
# ============================================================

driver_summary <- do.call(
    rbind,
    lapply(
        split(res, res$Pathway),
        function(d) {

            ctop <- d[
                which.max(d$Commercial_mean_CPM),
            ]

            ftop <- d[
                which.max(d$FreeRange_mean_CPM),
            ]

            data.frame(
                Pathway = d$Pathway[1],

                Commercial_top_taxon =
                    ctop$Taxon,

                Commercial_top_taxon_CPM =
                    ctop$Commercial_mean_CPM,

                Commercial_top_taxon_pct =
                    ctop$Commercial_mean_contribution_pct,

                FreeRange_top_taxon =
                    ftop$Taxon,

                FreeRange_top_taxon_CPM =
                    ftop$FreeRange_mean_CPM,

                FreeRange_top_taxon_pct =
                    ftop$FreeRange_mean_contribution_pct,

                Same_dominant_taxon =
                    ctop$Taxon == ftop$Taxon,

                stringsAsFactors = FALSE
            )
        }
    )
)

write.table(
    driver_summary,
    file = file.path(
        outdir,
        "candidate_pathway_dominant_taxa.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

# ============================================================
# QC: DO STRATIFIED CONTRIBUTIONS SUM TO PATHWAY TOTAL?
# ============================================================

qc_rows <- list()

for (p in candidate_pathways) {

    idx <- which(pathway == p)

    if (length(idx) == 0)
        next

    summed <- colSums(
        X[idx, , drop = FALSE]
    )

    total <- char_mat[p, samples]

    pct_accounted <- ifelse(
        total > 0,
        100 * summed / total,
        NA
    )

    qc_rows[[p]] <- data.frame(
        Pathway = p,
        Sample = samples,
        Pathway_total_CPM = total,
        Sum_stratified_CPM = summed,
        Percent_accounted_for = pct_accounted,
        stringsAsFactors = FALSE
    )
}

qc <- do.call(rbind, qc_rows)

write.table(
    qc,
    file = file.path(
        outdir,
        "candidate_pathway_stratification_QC.tsv"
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
    "candidate_pathway_taxon_contribution_summary.txt"
)

sink(summary_file)

cat("CANDIDATE PATHWAY TAXON CONTRIBUTION ANALYSIS\n")
cat("=============================================\n\n")

cat("Candidate pathways:", length(candidate_pathways), "\n")
cat("Stratified pathway-taxon rows:", nrow(res), "\n")
cat("Unique contributing taxa:", length(unique(res$Taxon)), "\n\n")

cat("STRATIFICATION QC\n")
cat("-----------------\n")

cat(
    sprintf(
        "Median pathway abundance accounted for by stratified taxa: %.2f%%\n",
        median(
            qc$Percent_accounted_for,
            na.rm = TRUE
        )
    )
)

cat(
    sprintf(
        "Minimum accounted-for percentage: %.2f%%\n",
        min(
            qc$Percent_accounted_for,
            na.rm = TRUE
        )
    )
)

cat(
    sprintf(
        "Maximum accounted-for percentage: %.2f%%\n",
        max(
            qc$Percent_accounted_for,
            na.rm = TRUE
        )
    )
)

cat("\nDOMINANT TAXA\n")
cat("-------------\n")

cat(
    "Pathways with same dominant taxon in both systems:",
    sum(driver_summary$Same_dominant_taxon),
    "\n"
)

cat(
    "Pathways with different dominant taxa between systems:",
    sum(!driver_summary$Same_dominant_taxon),
    "\n"
)

sink()

cat("\nAnalysis completed successfully.\n\n")
cat(readLines(summary_file), sep = "\n")
cat("\n")
