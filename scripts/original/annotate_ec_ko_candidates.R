#!/usr/bin/env Rscript

# ============================================================
# ANNOTATE COMPLETE-SEPARATION EC / KO CANDIDATES
# AND IDENTIFY EC-KO CONVERGENCE THROUGH SHARED UNIREF50
#
# Inputs:
#   EC_cliffs_delta_1.tsv
#   KO_cliffs_delta_1.tsv
#
# Candidate definition:
#   |Cliff's delta| = 1
#   exact two-sided P = 0.10
#
# Outputs:
#   Annotated EC candidates
#   Annotated KO candidates
#   Ranked candidate tables
#   Management-exclusive candidates
#   EC-KO shared-UniRef50 convergence
#   Annotation keyword summary
# ============================================================


# ============================================================
# 1. PATHS
# ============================================================

root <- "/data/poultry_metagenome"

indir <- file.path(
    root,
    "results/functional/humann/ec_ko_feature_comparison"
)

outdir <- file.path(
    indir,
    "annotated"
)

dir.create(
    outdir,
    recursive = TRUE,
    showWarnings = FALSE
)

ec_file <- file.path(
    indir,
    "EC_cliffs_delta_1.tsv"
)

ko_file <- file.path(
    indir,
    "KO_cliffs_delta_1.tsv"
)

mapping_dir <- paste0(
    "/data/databases/humann/utility_mapping/",
    "utility_mapping"
)

ec_name_file <- file.path(
    mapping_dir,
    "map_ec_name.txt.gz"
)

ko_name_file <- file.path(
    mapping_dir,
    "map_ko_name.txt.gz"
)

ec_uniref_file <- file.path(
    mapping_dir,
    "map_level4ec_uniref50.txt.gz"
)

ko_uniref_file <- file.path(
    mapping_dir,
    "map_ko_uniref50.txt.gz"
)


# ============================================================
# 2. READ CANDIDATE RESULTS
# ============================================================

ec <- read.delim(
    ec_file,
    sep = "\t",
    header = TRUE,
    check.names = FALSE,
    quote = "",
    comment.char = "",
    stringsAsFactors = FALSE
)

ko <- read.delim(
    ko_file,
    sep = "\t",
    header = TRUE,
    check.names = FALSE,
    quote = "",
    comment.char = "",
    stringsAsFactors = FALSE
)


# ============================================================
# 3. READ NAME MAPS
# ============================================================

ec_names <- read.delim(
    gzfile(ec_name_file),
    sep = "\t",
    header = FALSE,
    quote = "",
    comment.char = "",
    stringsAsFactors = FALSE
)

colnames(ec_names)[1:2] <- c(
    "Feature",
    "Functional_name"
)

ec_names <- ec_names[, 1:2]


ko_names <- read.delim(
    gzfile(ko_name_file),
    sep = "\t",
    header = FALSE,
    quote = "",
    comment.char = "",
    stringsAsFactors = FALSE
)

colnames(ko_names)[1:2] <- c(
    "Feature",
    "Functional_name"
)

ko_names <- ko_names[, 1:2]


# ============================================================
# 4. ADD FUNCTION NAMES
# ============================================================

ec <- merge(
    ec,
    ec_names,
    by = "Feature",
    all.x = TRUE,
    sort = FALSE
)

ko <- merge(
    ko,
    ko_names,
    by = "Feature",
    all.x = TRUE,
    sort = FALSE
)

ec$Functional_name[
    is.na(ec$Functional_name)
] <- "Unannotated EC"

ko$Functional_name[
    is.na(ko$Functional_name)
] <- "Unannotated KO"


# ============================================================
# 5. DERIVED VARIABLES
# ============================================================

prepare_candidates <- function(x) {

    x$Enriched_group_mean_CPM <- ifelse(
        x$Direction == "Commercial",
        x$Commercial_mean_CPM,
        x$FreeRange_mean_CPM
    )

    x$Opposite_group_mean_CPM <- ifelse(
        x$Direction == "Commercial",
        x$FreeRange_mean_CPM,
        x$Commercial_mean_CPM
    )

    x$Exclusive_to_management <- ifelse(
        x$Commercial_prevalence == 3 &
            x$FreeRange_prevalence == 0,
        "Commercial 3/3; Free-range 0/3",

        ifelse(
            x$Commercial_prevalence == 0 &
                x$FreeRange_prevalence == 3,
            "Free-range 3/3; Commercial 0/3",
            "No"
        )
    )

    x$Present_all_six <- (
        x$Commercial_prevalence == 3 &
        x$FreeRange_prevalence == 3
    )

    x
}

ec <- prepare_candidates(ec)
ko <- prepare_candidates(ko)


# ============================================================
# 6. ANNOTATION KEYWORD SCREEN
#
# This is descriptive annotation only.
# It is NOT a substitute for a dedicated AMR/MGE pipeline.
# ============================================================

classify_annotation <- function(name) {

    z <- tolower(name)

    if (
        grepl(
            paste0(
                "aminoglycoside|kanamycin|tetracycline|",
                "macrolide|antibiotic resistance|",
                "drug resistance|beta-lactam|",
                "chloramphenicol|fosfomycin|",
                "rifamp|sulfonamide"
            ),
            z
        )
    ) {
        return("Antimicrobial-resistance-associated")
    }

    if (
        grepl(
            paste0(
                "conjugal|conjugative|transpos|",
                "integrase|recombinase|plasmid"
            ),
            z
        )
    ) {
        return("Horizontal-transfer/mobile-element-associated")
    }

    if (
        grepl(
            paste0(
                "terminase|tail sheath|capsid|",
                "phage|viral|virion|assemblin"
            ),
            z
        )
    ) {
        return("Phage-associated")
    }

    if (
        grepl(
            "transport|permease|substrate-binding",
            z
        )
    ) {
        return("Transport-associated")
    }

    return("Other")
}

ec$Annotation_category <- vapply(
    ec$Functional_name,
    classify_annotation,
    character(1)
)

ko$Annotation_category <- vapply(
    ko$Functional_name,
    classify_annotation,
    character(1)
)


# ============================================================
# 7. SORT BY ABUNDANCE IN ENRICHED MANAGEMENT
#
# This prevents extremely rare features from dominating only
# because their fold-change is large.
# ============================================================

ec <- ec[
    order(
        -ec$Enriched_group_mean_CPM,
        -abs(ec$Log2FC_Commercial_vs_FreeRange)
    ),
]

ko <- ko[
    order(
        -ko$Enriched_group_mean_CPM,
        -abs(ko$Log2FC_Commercial_vs_FreeRange)
    ),
]


# ============================================================
# 8. SAVE ANNOTATED COMPLETE-SEPARATION TABLES
# ============================================================

write.table(
    ec,
    file = file.path(
        outdir,
        "EC_complete_separation_annotated.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

write.table(
    ko,
    file = file.path(
        outdir,
        "KO_complete_separation_annotated.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)


# ============================================================
# 9. MANAGEMENT-EXCLUSIVE FEATURES
# ============================================================

ec_exclusive <- ec[
    ec$Exclusive_to_management != "No",
    ,
    drop = FALSE
]

ko_exclusive <- ko[
    ko$Exclusive_to_management != "No",
    ,
    drop = FALSE
]

write.table(
    ec_exclusive,
    file = file.path(
        outdir,
        "EC_management_exclusive.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

write.table(
    ko_exclusive,
    file = file.path(
        outdir,
        "KO_management_exclusive.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)


# ============================================================
# 10. TOP ABUNDANT CANDIDATES
# ============================================================

write.table(
    head(ec, 50),
    file = file.path(
        outdir,
        "EC_top50_by_enriched_group_abundance.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

write.table(
    head(ko, 50),
    file = file.path(
        outdir,
        "KO_top50_by_enriched_group_abundance.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)


# ============================================================
# 11. READ ONLY SELECTED GROUPS FROM LARGE UNIREF MAP FILES
#
# Mapping format:
# group<TAB>UniRef50_x<TAB>UniRef50_y...
#
# We only retain mappings for our complete-separation
# candidate ECs and KOs.
# ============================================================

read_selected_mapping <- function(
    file,
    selected_groups
) {

    con <- gzfile(
        file,
        open = "rt"
    )

    on.exit(
        close(con)
    )

    groups <- character()
    unirefs <- character()

    repeat {

        lines <- readLines(
            con,
            n = 1000
        )

        if (
            length(lines) == 0
        ) {
            break
        }

        parts <- strsplit(
            lines,
            "\t",
            fixed = TRUE
        )

        for (
            p in parts
        ) {

            if (
                length(p) < 2
            ) {
                next
            }

            group <- p[1]

            if (
                group %in%
                selected_groups
            ) {

                members <- p[-1]

                groups <- c(
                    groups,
                    rep(
                        group,
                        length(members)
                    )
                )

                unirefs <- c(
                    unirefs,
                    members
                )
            }
        }
    }

    data.frame(
        Feature = groups,
        UniRef50 = unirefs,
        stringsAsFactors = FALSE
    )
}


cat(
    "Reading selected EC -> UniRef50 mappings...\n"
)

ec_map <- read_selected_mapping(
    ec_uniref_file,
    ec$Feature
)

cat(
    "Reading selected KO -> UniRef50 mappings...\n"
)

ko_map <- read_selected_mapping(
    ko_uniref_file,
    ko$Feature
)


# ============================================================
# 12. EC-KO CROSSWALK THROUGH SHARED UNIREF50
# ============================================================

names(ec_map)[1] <- "EC"
names(ko_map)[1] <- "KO"

shared <- merge(
    ec_map,
    ko_map,
    by = "UniRef50"
)

if (
    nrow(shared) > 0
) {

    pair_counts <- aggregate(
        UniRef50 ~ EC + KO,
        data = shared,
        FUN = length
    )

    names(pair_counts)[3] <-
        "Shared_UniRef50_count"

    ec_meta <- ec[
        ,
        c(
            "Feature",
            "Functional_name",
            "Direction",
            "Enriched_group_mean_CPM",
            "Log2FC_Commercial_vs_FreeRange"
        )
    ]

    names(ec_meta) <- c(
        "EC",
        "EC_name",
        "EC_direction",
        "EC_enriched_mean_CPM",
        "EC_log2FC"
    )

    ko_meta <- ko[
        ,
        c(
            "Feature",
            "Functional_name",
            "Direction",
            "Enriched_group_mean_CPM",
            "Log2FC_Commercial_vs_FreeRange"
        )
    ]

    names(ko_meta) <- c(
        "KO",
        "KO_name",
        "KO_direction",
        "KO_enriched_mean_CPM",
        "KO_log2FC"
    )

    pair_counts <- merge(
        pair_counts,
        ec_meta,
        by = "EC",
        all.x = TRUE
    )

    pair_counts <- merge(
        pair_counts,
        ko_meta,
        by = "KO",
        all.x = TRUE
    )

    pair_counts$Direction_concordant <- (
        pair_counts$EC_direction ==
        pair_counts$KO_direction
    )

    pair_counts <- pair_counts[
        order(
            -pair_counts$Direction_concordant,
            -pair_counts$Shared_UniRef50_count,
            -pair_counts$EC_enriched_mean_CPM,
            -pair_counts$KO_enriched_mean_CPM
        ),
    ]

} else {

    pair_counts <- data.frame(
        EC = character(),
        KO = character(),
        Shared_UniRef50_count = integer()
    )
}

write.table(
    pair_counts,
    file = file.path(
        outdir,
        "EC_KO_shared_UniRef50_crosswalk.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)


# ============================================================
# 13. DIRECTION-CONCORDANT EC-KO PAIRS
# ============================================================

if (
    "Direction_concordant" %in%
    names(pair_counts)
) {

    concordant <- pair_counts[
        pair_counts$Direction_concordant,
        ,
        drop = FALSE
    ]

} else {

    concordant <- pair_counts
}

write.table(
    concordant,
    file = file.path(
        outdir,
        "EC_KO_direction_concordant_pairs.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)


# ============================================================
# 14. ANNOTATION-CATEGORY TABLE
# ============================================================

ec_cat <- as.data.frame(
    table(
        Direction =
            ec$Direction,

        Annotation_category =
            ec$Annotation_category
    )
)

ec_cat$Annotation_system <- "EC"

ko_cat <- as.data.frame(
    table(
        Direction =
            ko$Direction,

        Annotation_category =
            ko$Annotation_category
    )
)

ko_cat$Annotation_system <- "KO"

category_summary <- rbind(
    ec_cat,
    ko_cat
)

write.table(
    category_summary,
    file = file.path(
        outdir,
        "EC_KO_annotation_category_summary.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)


# ============================================================
# 15. KEYWORD-HIT TABLE
# ============================================================

interesting_categories <- c(
    "Antimicrobial-resistance-associated",
    "Horizontal-transfer/mobile-element-associated",
    "Phage-associated"
)

ec_interesting <- ec[
    ec$Annotation_category %in%
        interesting_categories,
    ,
    drop = FALSE
]

ec_interesting$Annotation_system <- "EC"

ko_interesting <- ko[
    ko$Annotation_category %in%
        interesting_categories,
    ,
    drop = FALSE
]

ko_interesting$Annotation_system <- "KO"

common_cols <- intersect(
    names(ec_interesting),
    names(ko_interesting)
)

interesting <- rbind(
    ec_interesting[, common_cols, drop = FALSE],
    ko_interesting[, common_cols, drop = FALSE]
)

write.table(
    interesting,
    file = file.path(
        outdir,
        "EC_KO_AMR_MGE_phage_annotation_hits.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)


# ============================================================
# 16. SUMMARY
# ============================================================

summary_file <- file.path(
    outdir,
    "EC_KO_annotation_convergence_summary.txt"
)

sink(summary_file)

cat(
    "EC / KO ANNOTATION AND CONVERGENCE SUMMARY\n"
)

cat(
    "=========================================\n\n"
)

cat(
    "COMPLETE-SEPARATION CANDIDATES\n"
)

cat(
    "------------------------------\n"
)

cat(
    "EC:",
    nrow(ec),
    "\n"
)

cat(
    "KO:",
    nrow(ko),
    "\n\n"
)

cat(
    "DIRECTION\n"
)

cat(
    "---------\n"
)

cat(
    "EC Commercial:",
    sum(
        ec$Direction ==
            "Commercial"
    ),
    "\n"
)

cat(
    "EC Free-range:",
    sum(
        ec$Direction ==
            "Free-range"
    ),
    "\n"
)

cat(
    "KO Commercial:",
    sum(
        ko$Direction ==
            "Commercial"
    ),
    "\n"
)

cat(
    "KO Free-range:",
    sum(
        ko$Direction ==
            "Free-range"
    ),
    "\n\n"
)

cat(
    "MANAGEMENT-EXCLUSIVE 3/3 vs 0/3\n"
)

cat(
    "-------------------------------\n"
)

cat(
    "EC:",
    nrow(ec_exclusive),
    "\n"
)

cat(
    "KO:",
    nrow(ko_exclusive),
    "\n\n"
)

cat(
    "EC-KO UNIREF50 CONVERGENCE\n"
)

cat(
    "--------------------------\n"
)

cat(
    "Candidate EC-KO pairs sharing >=1 UniRef50:",
    nrow(pair_counts),
    "\n"
)

cat(
    "Direction-concordant pairs:",
    nrow(concordant),
    "\n"
)

if (
    nrow(concordant) > 0
) {

    cat(
        "Concordant Commercial pairs:",
        sum(
            concordant$EC_direction ==
                "Commercial"
        ),
        "\n"
    )

    cat(
        "Concordant Free-range pairs:",
        sum(
            concordant$EC_direction ==
                "Free-range"
        ),
        "\n"
    )
}

cat(
    "\nANNOTATION KEYWORD SCREEN\n"
)

cat(
    "-------------------------\n"
)

print(
    category_summary[
        category_summary$Freq > 0,
        ,
        drop = FALSE
    ],
    row.names = FALSE
)

cat(
    "\nIMPORTANT NOTE\n"
)

cat(
    "--------------\n"
)

cat(
    paste0(
        "Keyword categories are descriptive only and are not ",
        "a substitute for dedicated resistome, mobilome or ",
        "virome analysis. All candidates have complete ",
        "farm-level separation (|Cliff's delta| = 1) but ",
        "the minimum exact two-sided P-value is 0.10 and ",
        "none passed BH FDR < 0.05.\n"
    )
)

sink()

cat("\n")
cat(
    readLines(summary_file),
    sep = "\n"
)
cat("\n")

