#!/usr/bin/env Rscript

# ============================================================
# SCFA TAXON-FUNCTION INTEGRATION
#
# Uses HUMAnN taxonomically stratified pathway abundances.
#
# IMPORTANT:
# Taxonomy here derives from the HUMAnN-compatible MetaPhlAn
# database and is used ONLY for functional attribution.
# Primary community taxonomy remains the independent Jan25
# MetaPhlAn analysis.
# ============================================================

root <- "/data/poultry_metagenome"

strat_file <- file.path(
    root,
    "results/functional/humann/split/pathabundance",
    "humann_pathabundance_all_cpm_stratified.tsv"
)

unstrat_file <- file.path(
    root,
    "results/functional/humann/split/pathabundance",
    "humann_pathabundance_all_cpm_unstratified.tsv"
)

effect_file <- file.path(
    root,
    "results/functional/humann/pathway_comparison",
    "pathway_effects_ranked.tsv"
)

outdir <- file.path(
    root,
    "results/functional/humann/scfa/taxon_function"
)

dir.create(
    outdir,
    recursive = TRUE,
    showWarnings = FALSE
)

# ============================================================
# TARGET PATHWAYS
# ============================================================

targets <- data.frame(

    Pathway_ID = c(
        "PWY-7401",
        "PWY-8086",
        "P163-PWY",
        "P41-PWY",
        "P461-PWY",
        "PWY-5100",
        "P108-PWY",
        "PWY-5676",
        "PWY-5677",
        "CENTFERM-PWY",
        "GLUDEG-II-PWY",
        "ILEUDEG-PWY",
        "VALDEG-PWY",
        "LEU-DEG2-PWY"
    ),

    Functional_group = c(
        "Acetate",
        "Acetate + propionate",
        "Acetate + butyrate",
        "Acetate + lactate",
        "Acetate + lactate",
        "Acetate + lactate",
        "Propionate",
        "Butyrate",
        "Butyrate",
        "Butyrate",
        "Butyrate",
        "BCFA: 2-methylbutyrate precursor",
        "BCFA: isobutyrate precursor",
        "BCFA: isovalerate precursor"
    ),

    stringsAsFactors = FALSE
)

# ============================================================
# LOAD TABLES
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

unstrat <- read.delim(
    unstrat_file,
    sep = "\t",
    header = TRUE,
    check.names = FALSE,
    quote = "",
    comment.char = "",
    stringsAsFactors = FALSE
)

effects <- read.delim(
    effect_file,
    sep = "\t",
    header = TRUE,
    check.names = FALSE,
    quote = "",
    comment.char = "",
    stringsAsFactors = FALSE
)

colnames(strat)[1] <- "Feature"
colnames(unstrat)[1] <- "Pathway"

# ============================================================
# SAMPLE COLUMNS
# ============================================================

sample_cols <- grep(
    "^GHJT",
    colnames(strat),
    value = TRUE
)

commercial_cols <- grep(
    "^GHJTC",
    sample_cols,
    value = TRUE
)

freerange_cols <- grep(
    "^GHJTF",
    sample_cols,
    value = TRUE
)

# ============================================================
# PARSE STRATIFIED FEATURE
# ============================================================

strat$Pathway <- sub(
    "\\|.*$",
    "",
    strat$Feature
)

strat$Taxon <- ifelse(
    grepl("\\|", strat$Feature),
    sub("^.*\\|", "", strat$Feature),
    NA
)

strat$Pathway_ID <- sub(
    ":.*$",
    "",
    strat$Pathway
)

unstrat$Pathway_ID <- sub(
    ":.*$",
    "",
    unstrat$Pathway
)

effects$Pathway_ID <- sub(
    ":.*$",
    "",
    effects$Pathway
)

# ============================================================
# RETAIN TARGETS
# ============================================================

s <- strat[
    strat$Pathway_ID %in% targets$Pathway_ID,
    ,
    drop = FALSE
]

u <- unstrat[
    unstrat$Pathway_ID %in% targets$Pathway_ID,
    ,
    drop = FALSE
]

# ============================================================
# SAMPLE-LEVEL LONG TABLE
# ============================================================

long_list <- list()
counter <- 1

for (
    i in seq_len(
        nrow(s)
    )
) {

    for (
        sample in sample_cols
    ) {

        value <- as.numeric(
            s[i, sample]
        )

        long_list[[counter]] <- data.frame(
            Pathway_ID = s$Pathway_ID[i],
            Pathway = s$Pathway[i],
            Taxon = s$Taxon[i],
            Sample = sub(
                "_Abundance-CPM$",
                "",
                sample
            ),
            Management = ifelse(
                grepl("^GHJTC", sample),
                "Commercial",
                "Free-range"
            ),
            Stratified_CPM = value,
            stringsAsFactors = FALSE
        )

        counter <- counter + 1
    }
}

if (
    length(long_list) > 0
) {

    long <- do.call(
        rbind,
        long_list
    )

} else {

    long <- data.frame()
}

# ============================================================
# ADD UNSTRATIFIED TOTAL TO EACH SAMPLE
# ============================================================

unstrat_long <- list()
counter <- 1

for (
    i in seq_len(
        nrow(u)
    )
) {

    for (
        sample in sample_cols
    ) {

        unstrat_long[[counter]] <- data.frame(
            Pathway_ID = u$Pathway_ID[i],
            Sample = sub(
                "_Abundance-CPM$",
                "",
                sample
            ),
            Total_pathway_CPM =
                as.numeric(
                    u[i, sample]
                ),
            stringsAsFactors = FALSE
        )

        counter <- counter + 1
    }
}

ul <- do.call(
    rbind,
    unstrat_long
)

long <- merge(
    long,
    ul,
    by = c(
        "Pathway_ID",
        "Sample"
    ),
    all.x = TRUE
)

long$Percent_of_pathway <- ifelse(
    long$Total_pathway_CPM > 0,
    100 *
        long$Stratified_CPM /
        long$Total_pathway_CPM,
    NA
)

# ============================================================
# CLASSIFIED / UNCLASSIFIED
# ============================================================

long$Attribution_class <- ifelse(
    long$Taxon == "unclassified",
    "Unclassified",
    "Classified"
)

# ============================================================
# GROUP-LEVEL TAXON SUMMARY
# ============================================================

taxon_summary <- aggregate(
    cbind(
        Stratified_CPM,
        Percent_of_pathway
    ) ~ Pathway_ID +
        Pathway +
        Taxon +
        Management +
        Attribution_class,
    data = long,
    FUN = mean,
    na.rm = TRUE
)

colnames(taxon_summary)[
    colnames(taxon_summary) == "Stratified_CPM"
] <- "Mean_taxon_CPM"

colnames(taxon_summary)[
    colnames(taxon_summary) == "Percent_of_pathway"
] <- "Mean_percent_of_pathway"

# ============================================================
# WIDE COMMERCIAL / FREE-RANGE TAXON TABLE
# ============================================================

c_tab <- taxon_summary[
    taxon_summary$Management == "Commercial",
    c(
        "Pathway_ID",
        "Pathway",
        "Taxon",
        "Attribution_class",
        "Mean_taxon_CPM",
        "Mean_percent_of_pathway"
    )
]

f_tab <- taxon_summary[
    taxon_summary$Management == "Free-range",
    c(
        "Pathway_ID",
        "Pathway",
        "Taxon",
        "Attribution_class",
        "Mean_taxon_CPM",
        "Mean_percent_of_pathway"
    )
]

colnames(c_tab)[5:6] <- c(
    "Commercial_mean_taxon_CPM",
    "Commercial_mean_percent"
)

colnames(f_tab)[5:6] <- c(
    "FreeRange_mean_taxon_CPM",
    "FreeRange_mean_percent"
)

wide <- merge(
    c_tab,
    f_tab,
    by = c(
        "Pathway_ID",
        "Pathway",
        "Taxon",
        "Attribution_class"
    ),
    all = TRUE
)

for (
    z in c(
        "Commercial_mean_taxon_CPM",
        "Commercial_mean_percent",
        "FreeRange_mean_taxon_CPM",
        "FreeRange_mean_percent"
    )
) {

    wide[[z]][
        is.na(wide[[z]])
    ] <- 0
}

# ============================================================
# ADD PATHWAY DIRECTION
# ============================================================

eff <- effects[
    effects$Pathway_ID %in% targets$Pathway_ID,
    c(
        "Pathway_ID",
        "Commercial_mean_CPM",
        "FreeRange_mean_CPM",
        "Mean_difference_CPM",
        "Cliffs_delta",
        "Exact_P"
    )
]

wide <- merge(
    wide,
    eff,
    by = "Pathway_ID",
    all.x = TRUE
)

wide$Taxon_difference_CPM <-
    wide$Commercial_mean_taxon_CPM -
    wide$FreeRange_mean_taxon_CPM

wide$Direction_concordant <- ifelse(
    wide$Taxon_difference_CPM == 0 |
        wide$Mean_difference_CPM == 0,
    FALSE,
    sign(
        wide$Taxon_difference_CPM
    ) ==
    sign(
        wide$Mean_difference_CPM
    )
)

wide$Relevant_group_percent <- ifelse(
    wide$Mean_difference_CPM > 0,
    wide$Commercial_mean_percent,
    wide$FreeRange_mean_percent
)

wide$Relevant_group_taxon_CPM <- ifelse(
    wide$Mean_difference_CPM > 0,
    wide$Commercial_mean_taxon_CPM,
    wide$FreeRange_mean_taxon_CPM
)

# ============================================================
# ATTRIBUTION STRENGTH
# ============================================================

wide$Attribution_strength <- cut(
    wide$Relevant_group_percent,
    breaks = c(
        -Inf,
        1,
        5,
        10,
        20,
        Inf
    ),
    labels = c(
        "Trace",
        "Weak",
        "Moderate",
        "Substantial",
        "Strong"
    ),
    right = FALSE
)

# ============================================================
# PATHWAY-LEVEL ACCOUNTED FRACTIONS
# ============================================================

accounted <- aggregate(
    Percent_of_pathway ~
        Pathway_ID +
        Management +
        Attribution_class,
    data = long,
    FUN = sum,
    na.rm = TRUE
)

# Because percentages were first computed per sample,
# calculate sample-level totals before group means as well.

sample_accounted <- aggregate(
    Percent_of_pathway ~
        Pathway_ID +
        Sample +
        Management +
        Attribution_class,
    data = long,
    FUN = sum,
    na.rm = TRUE
)

group_accounted <- aggregate(
    Percent_of_pathway ~
        Pathway_ID +
        Management +
        Attribution_class,
    data = sample_accounted,
    FUN = mean,
    na.rm = TRUE
)

colnames(group_accounted)[
    colnames(group_accounted) == "Percent_of_pathway"
] <- "Mean_percent_accounted"

# ============================================================
# DOMINANT CLASSIFIED CONTRIBUTORS
# ============================================================

classified <- wide[
    wide$Attribution_class == "Classified",
    ,
    drop = FALSE
]

dominant_list <- list()
counter <- 1

for (
    id in targets$Pathway_ID
) {

    tmp <- classified[
        classified$Pathway_ID == id &
            classified$Direction_concordant,
        ,
        drop = FALSE
    ]

    if (
        nrow(tmp) > 0
    ) {

        tmp <- tmp[
            order(
                -tmp$Relevant_group_percent
            ),
            ,
            drop = FALSE
        ]

        dominant_list[[counter]] <-
            tmp[1, ]

        counter <- counter + 1
    }
}

if (
    length(dominant_list) > 0
) {

    dominant <- do.call(
        rbind,
        dominant_list
    )

} else {

    dominant <- data.frame()
}

# ============================================================
# TARGET COVERAGE SUMMARY
# ============================================================

target_summary <- merge(
    targets,
    eff,
    by = "Pathway_ID",
    all.x = TRUE,
    sort = FALSE
)

target_summary$Stratified_rows <- sapply(
    target_summary$Pathway_ID,
    function(id) {
        sum(
            s$Pathway_ID == id
        )
    }
)

target_summary$Classified_rows <- sapply(
    target_summary$Pathway_ID,
    function(id) {
        sum(
            s$Pathway_ID == id &
                s$Taxon != "unclassified"
        )
    }
)

target_summary$Taxonomic_status <- ifelse(
    target_summary$Stratified_rows == 0,
    "No stratified attribution",
    ifelse(
        target_summary$Classified_rows == 0,
        "Unclassified only",
        "Classified attribution available"
    )
)

# ============================================================
# WRITE OUTPUTS
# ============================================================

write.table(
    long,
    file = file.path(
        outdir,
        "scfa_taxon_contributions_sample_level.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

write.table(
    wide,
    file = file.path(
        outdir,
        "scfa_taxon_contributions_group_level.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

write.table(
    group_accounted,
    file = file.path(
        outdir,
        "scfa_pathway_attribution_fraction.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

write.table(
    dominant,
    file = file.path(
        outdir,
        "scfa_dominant_concordant_taxa.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

write.table(
    target_summary,
    file = file.path(
        outdir,
        "scfa_target_taxonomic_status.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

# ============================================================
# TEXT SUMMARY
# ============================================================

summary_file <- file.path(
    outdir,
    "scfa_taxon_function_summary.txt"
)

sink(summary_file)

cat(
    "SCFA TAXON-FUNCTION INTEGRATION\n"
)

cat(
    "===============================\n\n"
)

cat(
    "TARGET ATTRIBUTION STATUS\n"
)

cat(
    "-------------------------\n"
)

for (
    i in seq_len(
        nrow(target_summary)
    )
) {

    cat(
        target_summary$Pathway_ID[i],
        " | ",
        target_summary$Functional_group[i],
        " | stratified rows=",
        target_summary$Stratified_rows[i],
        " | classified rows=",
        target_summary$Classified_rows[i],
        " | ",
        target_summary$Taxonomic_status[i],
        "\n",
        sep = ""
    )
}

cat(
    "\nDIRECTION-CONCORDANT DOMINANT CLASSIFIED TAXA\n"
)

cat(
    "--------------------------------------------\n"
)

if (
    nrow(dominant) == 0
) {

    cat(
        "None identified.\n"
    )

} else {

    for (
        i in seq_len(
            nrow(dominant)
        )
    ) {

        cat(
            dominant$Pathway_ID[i],
            " | ",
            dominant$Taxon[i],
            " | relevant-group contribution=",
            round(
                dominant$Relevant_group_percent[i],
                2
            ),
            "% | strength=",
            as.character(dominant$Attribution_strength[i]),
            "\n",
            sep = ""
        )
    }
}

cat(
    "\nIMPORTANT\n"
)

cat(
    "---------\n"
)

cat(
    paste0(
        "Taxonomic contributors are HUMAnN functional ",
        "attributions, not independent evidence that the taxa ",
        "produce measured SCFAs. Pathways with no classified ",
        "attribution should remain community-level functional ",
        "signals. Primary community taxonomy remains the ",
        "separate MetaPhlAn Jan25 analysis.\n"
    )
)

sink()

cat("\n")
cat(
    readLines(summary_file),
    sep = "\n"
)
cat("\n")

