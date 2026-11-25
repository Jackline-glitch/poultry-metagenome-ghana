#!/usr/bin/env Rscript

# ============================================================
# CURATED SCFA-ASSOCIATED PATHWAY RECONSTRUCTION
#
# Focus:
#   Acetate
#   Propionate
#   Butyrate
#   Lactate-related fermentation
#   Mixed-acid fermentation
#
# Also screens for amino-acid degradation pathways potentially
# relevant to branched-chain SCFA generation.
#
# IMPORTANT:
# This analysis estimates metagenomic metabolic potential.
# It does NOT measure fecal SCFA concentrations.
# ============================================================

root <- "/data/poultry_metagenome"

outdir <- file.path(
    root,
    "results/functional/humann/scfa"
)

dir.create(
    outdir,
    recursive = TRUE,
    showWarnings = FALSE
)

effect_file <- file.path(
    root,
    "results/functional/humann/pathway_comparison",
    "pathway_effects_ranked.tsv"
)

coverage_file <- file.path(
    root,
    "results/functional/humann/analysis_ready/pathways",
    "pathcoverage_metacyc.tsv"
)

# ============================================================
# LOAD PATHWAY EFFECT TABLE
# ============================================================

effects <- read.delim(
    effect_file,
    sep = "\t",
    header = TRUE,
    check.names = FALSE,
    quote = "",
    comment.char = "",
    stringsAsFactors = FALSE
)

# ============================================================
# LOAD PATHWAY COVERAGE TABLE
# ============================================================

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

cov_mat <- as.matrix(
    cov[, -1, drop = FALSE]
)

storage.mode(cov_mat) <- "numeric"

colnames(cov_mat) <- sub(
    "_Coverage$",
    "",
    colnames(cov_mat)
)

# ============================================================
# CURATED SCFA ROUTES
# ============================================================

curated <- data.frame(

    Pathway_ID = c(

        # ---------------- ACETATE ----------------
        "PWY-7401",
        "PWY-8086",
        "P163-PWY",
        "P41-PWY",
        "P461-PWY",
        "PWY-5100",
        "PWY-7254",

        # ---------------- PROPIONATE ----------------
        "P108-PWY",

        # PWY-8086 is already present above and produces
        # propanoate + acetate from lactate

        # ---------------- BUTYRATE ----------------
        "PWY-5676",
        "PWY-5677",
        "CENTFERM-PWY",
        "GLUDEG-II-PWY",

        # P163-PWY is already above and also produces butanoate

        # ---------------- LACTATE / SUPPORTING ----------------
        "ANAEROFRUCAT-PWY",
        "P122-PWY",
        "FERMENTATION-PWY"
    ),

    SCFA_route = c(
        "Acetate",
        "Acetate + propionate",
        "Acetate + butyrate",
        "Acetate + lactate",
        "Acetate + lactate",
        "Acetate + lactate",
        "Acetate-associated",

        "Propionate",

        "Butyrate",
        "Butyrate",
        "Butyrate",
        "Butyrate",

        "Lactate",
        "Lactate",
        "Mixed-acid fermentation"
    ),

    Route_role = c(
        "Direct fermentation product",
        "Direct fermentation products",
        "Direct amino-acid fermentation products",
        "Direct fermentation products",
        "Direct fermentation products",
        "Direct fermentation products",
        "Supporting acetate-associated metabolism",

        "Direct fermentation product",

        "Direct acetyl-CoA-to-butyrate route",
        "Direct succinate-to-butyrate route",
        "Direct pyruvate-to-butyrate route",
        "Direct amino-acid-to-butyrate route",

        "Fermentation intermediate/product",
        "Fermentation intermediate/product",
        "Supporting mixed-acid fermentation"
    ),

    stringsAsFactors = FALSE
)

# ============================================================
# EXTRACT PATHWAY ID
# ============================================================

effects$Pathway_ID <- sub(
    ":.*$",
    "",
    effects$Pathway
)

# ============================================================
# JOIN CURATED ROUTES TO EFFECT RESULTS
# ============================================================

scfa <- merge(
    curated,
    effects,
    by = "Pathway_ID",
    all.x = TRUE,
    sort = FALSE
)

# Preserve intended route ordering
scfa$Order <- match(
    scfa$Pathway_ID,
    curated$Pathway_ID
)

scfa <- scfa[
    order(scfa$Order),
]

# ============================================================
# EXACT COVERAGE TEST FUNCTIONS
# ============================================================

allocations <- combn(
    1:6,
    3,
    simplify = FALSE
)

coverage_stats <- function(pathway_name) {

    if (
        is.na(pathway_name) ||
        !pathway_name %in% rownames(cov_mat)
    ) {

        return(
            data.frame(
                Commercial_mean_coverage = NA,
                FreeRange_mean_coverage = NA,
                Coverage_difference = NA,
                Coverage_Cliffs_delta = NA,
                Coverage_exact_P = NA
            )
        )
    }

    vals <- cov_mat[
        pathway_name,
        ,
        drop = TRUE
    ]

    samples <- names(vals)

    commercial <- grepl(
        "^GHJTC",
        samples
    )

    freerange <- grepl(
        "^GHJTF",
        samples
    )

    cvals <- vals[commercial]
    fvals <- vals[freerange]

    diff_obs <- mean(cvals) -
        mean(fvals)

    pair_diff <- outer(
        cvals,
        fvals,
        "-"
    )

    cliffs <- mean(
        sign(pair_diff)
    )

    perm_diff <- sapply(
        allocations,
        function(idx) {

            other <- setdiff(
                1:6,
                idx
            )

            mean(vals[idx]) -
                mean(vals[other])
        }
    )

    p <- mean(
        abs(perm_diff) >=
            abs(diff_obs) - 1e-12
    )

    data.frame(
        Commercial_mean_coverage =
            mean(cvals),

        FreeRange_mean_coverage =
            mean(fvals),

        Coverage_difference =
            diff_obs,

        Coverage_Cliffs_delta =
            cliffs,

        Coverage_exact_P =
            p
    )
}

# ============================================================
# ADD COVERAGE RESULTS
# ============================================================

coverage_results <- do.call(
    rbind,
    lapply(
        scfa$Pathway,
        coverage_stats
    )
)

scfa <- cbind(
    scfa,
    coverage_results
)

# ============================================================
# INTERPRETIVE STRENGTH
# ============================================================

scfa$Abundance_effect_class <- ifelse(
    abs(scfa$Cliffs_delta) >= 0.999999,
    "Complete separation",

    ifelse(
        abs(scfa$Cliffs_delta) >= 0.777777,
        "Large",
        ifelse(
            abs(scfa$Cliffs_delta) >= 0.555555,
            "Moderate",
            "Weak"
        )
    )
)

scfa$Abundance_coverage_direction_concordant <-
    ifelse(
        is.na(scfa$Coverage_difference),
        NA,

        sign(
            scfa$Mean_difference_CPM
        ) ==
        sign(
            scfa$Coverage_difference
        )
    )

# ============================================================
# SAVE CURATED SCFA TABLE
# ============================================================

keep <- c(
    "Pathway_ID",
    "Pathway",
    "SCFA_route",
    "Route_role",

    "Commercial_present_n",
    "FreeRange_present_n",

    "Commercial_mean_CPM",
    "FreeRange_mean_CPM",

    "Log2FC_Commercial_vs_FreeRange",
    "Cliffs_delta",
    "Exact_P",
    "FDR_BH",

    "Abundance_effect_class",

    "Commercial_mean_coverage",
    "FreeRange_mean_coverage",
    "Coverage_difference",
    "Coverage_Cliffs_delta",
    "Coverage_exact_P",

    "Abundance_coverage_direction_concordant"
)

write.table(
    scfa[, keep],
    file = file.path(
        outdir,
        "curated_scfa_pathways.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

# ============================================================
# DIRECT PRODUCTION ROUTES ONLY
# ============================================================

direct <- scfa[
    grepl(
        "^Direct",
        scfa$Route_role
    ),
    ,
    drop = FALSE
]

write.table(
    direct[, keep],
    file = file.path(
        outdir,
        "curated_scfa_direct_production_routes.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

# ============================================================
# BCFA PRECURSOR DISCOVERY
#
# Valine -> isobutyrate
# Leucine -> isovalerate
# Isoleucine -> 2-methylbutyrate
#
# Pathway presence here indicates amino-acid degradation
# potential, not proof of BCFA production.
# ============================================================

bcfa_pattern <- paste0(
    "valine degradation|",
    "leucine degradation|",
    "isoleucine degradation"
)

bcfa <- effects[
    grepl(
        bcfa_pattern,
        effects$Pathway,
        ignore.case = TRUE
    ),
    ,
    drop = FALSE
]

if (
    nrow(bcfa) > 0
) {

    bcfa$Potential_BCFA <- ifelse(
        grepl(
            "isoleucine",
            bcfa$Pathway,
            ignore.case = TRUE
        ),
        "2-methylbutyrate precursor route",

        ifelse(
            grepl(
                "valine",
                bcfa$Pathway,
                ignore.case = TRUE
            ),
            "isobutyrate precursor route",

            ifelse(
                grepl(
                    "leucine",
                    bcfa$Pathway,
                    ignore.case = TRUE
                ),
                "isovalerate precursor route",
                "Other"
            )
        )
    )

    write.table(
        bcfa,
        file = file.path(
            outdir,
            "bcfa_amino_acid_degradation_candidates.tsv"
        ),
        sep = "\t",
        quote = FALSE,
        row.names = FALSE
    )
}

# ============================================================
# SUMMARY
# ============================================================

summary_file <- file.path(
    outdir,
    "curated_scfa_summary.txt"
)

sink(summary_file)

cat(
    "CURATED SCFA PATHWAY RECONSTRUCTION\n"
)

cat(
    "===================================\n\n"
)

cat(
    "Curated SCFA-associated pathways:",
    nrow(scfa),
    "\n"
)

cat(
    "Direct production routes:",
    nrow(direct),
    "\n\n"
)

cat(
    "ABUNDANCE EFFECTS\n"
)

cat(
    "-----------------\n"
)

print(
    table(
        scfa$Abundance_effect_class
    )
)

cat(
    "\nComplete-separation direct SCFA routes:",
    sum(
        abs(direct$Cliffs_delta) >
            0.999999,
        na.rm = TRUE
    ),
    "\n"
)

cat(
    "Direct routes with exact abundance P <= 0.20:",
    sum(
        direct$Exact_P <=
            0.2000001,
        na.rm = TRUE
    ),
    "\n\n"
)

cat(
    "MEAN DIRECTION BY DIRECT ROUTE\n"
)

cat(
    "------------------------------\n"
)

for (
    i in seq_len(
        nrow(direct)
    )
) {

    cat(
        direct$Pathway_ID[i],
        " | ",
        direct$SCFA_route[i],
        " | ",

        ifelse(
            direct$Commercial_mean_CPM[i] >
                direct$FreeRange_mean_CPM[i],
            "Commercial higher",
            "Free-range higher"
        ),

        " | log2FC=",
        round(
            direct$Log2FC_Commercial_vs_FreeRange[i],
            3
        ),

        " | delta=",
        round(
            direct$Cliffs_delta[i],
            3
        ),

        " | P=",
        direct$Exact_P[i],
        "\n",
        sep = ""
    )
}

cat(
    "\nBCFA PRECURSOR PATHWAYS FOUND:",
    nrow(bcfa),
    "\n"
)

if (
    nrow(bcfa) > 0
) {

    for (
        i in seq_len(
            nrow(bcfa)
        )
    ) {

        cat(
            bcfa$Pathway[i],
            " | ",
            bcfa$Potential_BCFA[i],
            "\n",
            sep = ""
        )
    }
}

cat(
    "\nINTERPRETATION NOTE\n"
)

cat(
    "-------------------\n"
)

cat(
    paste0(
        "The curated pathways represent metagenomic potential ",
        "for SCFA-associated fermentation. They do not measure ",
        "actual acetate, propionate, butyrate or branched-chain ",
        "fatty-acid concentrations. Absence of conventional ",
        "statistical significance is expected because only ",
        "three independent farms occur in each management group; ",
        "the minimum attainable two-sided exact P-value is 0.10.\n"
    )
)

sink()

cat("\n")
cat(
    readLines(summary_file),
    sep = "\n"
)
cat("\n")

