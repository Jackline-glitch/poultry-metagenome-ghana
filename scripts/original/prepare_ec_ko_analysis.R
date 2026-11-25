#!/usr/bin/env Rscript

# ============================================================
# PREPARE HUMANN EC AND KO MATRICES
#
# Input:
#   UniRef50 -> level-4 EC regrouped CPM table
#   UniRef50 -> KO regrouped CPM table
#
# Outputs:
#   1. Annotation-coverage QC
#   2. Characterized-only EC matrix
#   3. Characterized-only KO matrix
#   4. Reclosed characterized CPM matrices
#   5. Prevalence summaries
#   6. >=3/6 prevalence-filtered matrices
# ============================================================

root <- "/data/poultry_metagenome"

original_file <- file.path(
    root,
    "results/functional/humann/split/genefamilies",
    "humann_genefamilies_all_cpm_unstratified.tsv"
)

ec_file <- file.path(
    root,
    "results/functional/humann/regrouped",
    "humann_level4ec_cpm.tsv"
)

ko_file <- file.path(
    root,
    "results/functional/humann/regrouped",
    "humann_ko_cpm.tsv"
)

ec_outdir <- file.path(
    root,
    "results/functional/humann/analysis_ready/ec"
)

ko_outdir <- file.path(
    root,
    "results/functional/humann/analysis_ready/ko"
)

qc_outdir <- file.path(
    root,
    "results/functional/humann/regrouped"
)

dir.create(ec_outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(ko_outdir, recursive = TRUE, showWarnings = FALSE)

# ============================================================
# FUNCTIONS
# ============================================================

read_humann <- function(file) {

    x <- read.delim(
        file,
        sep = "\t",
        header = TRUE,
        check.names = FALSE,
        quote = "",
        comment.char = "",
        stringsAsFactors = FALSE
    )

    rownames(x) <- x[[1]]

    mat <- as.matrix(
        x[, -1, drop = FALSE]
    )

    storage.mode(mat) <- "numeric"

    colnames(mat) <- sub(
        "_Abundance-CPM$",
        "",
        colnames(mat)
    )

    mat
}


reclose_cpm <- function(mat) {

    sums <- colSums(mat)

    if (any(sums <= 0)) {
        stop("One or more characterized matrices have zero total abundance.")
    }

    sweep(
        mat,
        2,
        sums,
        "/"
    ) * 1e6
}


write_matrix <- function(mat, outfile, feature_name) {

    out <- data.frame(
        Feature = rownames(mat),
        mat,
        check.names = FALSE
    )

    names(out)[1] <- feature_name

    write.table(
        out,
        file = outfile,
        sep = "\t",
        quote = FALSE,
        row.names = FALSE
    )
}


prevalence_table <- function(mat) {

    prev <- rowSums(mat > 0)

    data.frame(
        Prevalence = 0:6,
        Number_of_features = sapply(
            0:6,
            function(k) sum(prev == k)
        )
    )
}


# ============================================================
# LOAD TABLES
# ============================================================

original <- read_humann(original_file)
ec <- read_humann(ec_file)
ko <- read_humann(ko_file)

# Make sure sample ordering agrees
if (!identical(colnames(original), colnames(ec))) {
    stop("Original and EC sample columns do not match.")
}

if (!identical(colnames(original), colnames(ko))) {
    stop("Original and KO sample columns do not match.")
}

samples <- colnames(original)

# ============================================================
# ORIGINAL CPM TOTALS
# ============================================================

original_totals <- colSums(original)

# ============================================================
# SPECIAL FEATURES
# ============================================================

required_special <- c(
    "UNMAPPED",
    "UNGROUPED"
)

if (!all(required_special %in% rownames(ec))) {
    stop("EC table lacks UNMAPPED and/or UNGROUPED.")
}

if (!all(required_special %in% rownames(ko))) {
    stop("KO table lacks UNMAPPED and/or UNGROUPED.")
}

# ============================================================
# ANNOTATION-COVERAGE QC
#
# Assigned input abundance =
# original CPM total - UNMAPPED - UNGROUPED
#
# This avoids inflating annotation coverage when a UniRef50
# feature maps to more than one EC/KO group.
# ============================================================

qc <- data.frame(
    Sample = samples,

    Original_total_CPM =
        as.numeric(original_totals),

    UNMAPPED_CPM =
        as.numeric(ec["UNMAPPED", ]),

    Identified_gene_family_CPM =
        as.numeric(
            original_totals -
            ec["UNMAPPED", ]
        ),

    EC_UNGROUPED_CPM =
        as.numeric(ec["UNGROUPED", ]),

    EC_assigned_input_CPM =
        as.numeric(
            original_totals -
            ec["UNMAPPED", ] -
            ec["UNGROUPED", ]
        ),

    KO_UNGROUPED_CPM =
        as.numeric(ko["UNGROUPED", ]),

    KO_assigned_input_CPM =
        as.numeric(
            original_totals -
            ko["UNMAPPED", ] -
            ko["UNGROUPED", ]
        ),

    stringsAsFactors = FALSE
)

qc$EC_pct_total <- (
    qc$EC_assigned_input_CPM /
    qc$Original_total_CPM
) * 100

qc$EC_pct_identified <- (
    qc$EC_assigned_input_CPM /
    qc$Identified_gene_family_CPM
) * 100

qc$KO_pct_total <- (
    qc$KO_assigned_input_CPM /
    qc$Original_total_CPM
) * 100

qc$KO_pct_identified <- (
    qc$KO_assigned_input_CPM /
    qc$Identified_gene_family_CPM
) * 100

write.table(
    qc,
    file = file.path(
        qc_outdir,
        "ec_ko_annotation_coverage.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

# ============================================================
# REMOVE SPECIAL FEATURES
# ============================================================

ec_char <- ec[
    !rownames(ec) %in% required_special,
    ,
    drop = FALSE
]

ko_char <- ko[
    !rownames(ko) %in% required_special,
    ,
    drop = FALSE
]

# Remove features that are zero in all six samples
ec_char <- ec_char[
    rowSums(ec_char) > 0,
    ,
    drop = FALSE
]

ko_char <- ko_char[
    rowSums(ko_char) > 0,
    ,
    drop = FALSE
]

# ============================================================
# SAVE RAW REGROUPED CHARACTERIZED CPM
# ============================================================

write_matrix(
    ec_char,
    file.path(
        ec_outdir,
        "level4ec_characterized_raw_cpm.tsv"
    ),
    "EC"
)

write_matrix(
    ko_char,
    file.path(
        ko_outdir,
        "ko_characterized_raw_cpm.tsv"
    ),
    "KO"
)

# ============================================================
# RECLOSE CHARACTERIZED FEATURES TO 1,000,000 CPM
# ============================================================

ec_reclosed <- reclose_cpm(ec_char)
ko_reclosed <- reclose_cpm(ko_char)

write_matrix(
    ec_reclosed,
    file.path(
        ec_outdir,
        "level4ec_characterized_cpm.tsv"
    ),
    "EC"
)

write_matrix(
    ko_reclosed,
    file.path(
        ko_outdir,
        "ko_characterized_cpm.tsv"
    ),
    "KO"
)

# ============================================================
# PREVALENCE
# ============================================================

ec_prev <- rowSums(ec_char > 0)
ko_prev <- rowSums(ko_char > 0)

write.table(
    prevalence_table(ec_char),
    file = file.path(
        ec_outdir,
        "level4ec_prevalence_summary.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

write.table(
    prevalence_table(ko_char),
    file = file.path(
        ko_outdir,
        "ko_prevalence_summary.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

# ============================================================
# FILTER >=3/6 FOR FEATURE-LEVEL COMPARISONS
# ============================================================

ec_prev3 <- ec_reclosed[
    ec_prev >= 3,
    ,
    drop = FALSE
]

ko_prev3 <- ko_reclosed[
    ko_prev >= 3,
    ,
    drop = FALSE
]

write_matrix(
    ec_prev3,
    file.path(
        ec_outdir,
        "level4ec_characterized_cpm_prev3.tsv"
    ),
    "EC"
)

write_matrix(
    ko_prev3,
    file.path(
        ko_outdir,
        "ko_characterized_cpm_prev3.tsv"
    ),
    "KO"
)

# ============================================================
# SUMMARY
# ============================================================

summary_file <- file.path(
    qc_outdir,
    "ec_ko_preparation_summary.txt"
)

sink(summary_file)

cat("EC / KO FUNCTIONAL REGROUPING SUMMARY\n")
cat("=====================================\n\n")

cat("Samples:", length(samples), "\n\n")

cat("LEVEL-4 EC\n")
cat("----------\n")
cat("Characterized EC features:", nrow(ec_char), "\n")
cat("EC features present >=3/6:", nrow(ec_prev3), "\n")
cat("EC features present all 6:", sum(ec_prev == 6), "\n")
cat(
    "Reclosed CPM totals:",
    paste(
        round(colSums(ec_reclosed), 2),
        collapse = ", "
    ),
    "\n\n"
)

cat("KEGG ORTHOLOGS\n")
cat("--------------\n")
cat("Characterized KO features:", nrow(ko_char), "\n")
cat("KO features present >=3/6:", nrow(ko_prev3), "\n")
cat("KO features present all 6:", sum(ko_prev == 6), "\n")
cat(
    "Reclosed CPM totals:",
    paste(
        round(colSums(ko_reclosed), 2),
        collapse = ", "
    ),
    "\n\n"
)

cat("ANNOTATION COVERAGE\n")
cat("-------------------\n")

print(
    qc[
        ,
        c(
            "Sample",
            "EC_pct_total",
            "EC_pct_identified",
            "KO_pct_total",
            "KO_pct_identified"
        )
    ],
    row.names = FALSE
)

cat("\n")
cat("Interpretation:\n")
cat(
    paste0(
        "EC_pct_total and KO_pct_total represent the proportion ",
        "of original HUMAnN CPM abundance assigned to at least one ",
        "EC or KO group. EC_pct_identified and KO_pct_identified ",
        "use only abundance already assigned to UniRef50 gene families ",
        "as the denominator. One-to-many regrouping is not counted ",
        "multiple times in these annotation-coverage percentages.\n"
    )
)

sink()

cat("\n")
cat(readLines(summary_file), sep = "\n")
cat("\n")

