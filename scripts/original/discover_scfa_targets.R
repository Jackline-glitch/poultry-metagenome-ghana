#!/usr/bin/env Rscript

# ============================================================
# DISCOVERY OF SCFA-ASSOCIATED FUNCTIONS
#
# Annotation systems:
#   MetaCyc pathways
#   Level-4 EC
#   KEGG Orthologs
#
# Main targets:
#   acetate
#   propionate
#   butyrate
#   branched-chain SCFAs
#
# Supporting fermentation intermediates:
#   lactate
#   succinate
#
# IMPORTANT:
# This is a discovery screen.
# Hits will subsequently be manually classified as:
#   production
#   utilization
#   precursor/intermediate
#   ambiguous/unrelated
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

# ============================================================
# INPUT FILES
# ============================================================

pathway_file <- file.path(
    root,
    "results/functional/humann/pathway_comparison",
    "pathway_effects_ranked.tsv"
)

ec_file <- file.path(
    root,
    "results/functional/humann/ec_ko_feature_comparison",
    "EC_feature_effects_ranked.tsv"
)

ko_file <- file.path(
    root,
    "results/functional/humann/ec_ko_feature_comparison",
    "KO_feature_effects_ranked.tsv"
)

mapping_dir <- file.path(
    "/data/databases/humann/utility_mapping",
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

# ============================================================
# READ RESULTS
# ============================================================

paths <- read.delim(
    pathway_file,
    sep = "\t",
    header = TRUE,
    check.names = FALSE,
    quote = "",
    comment.char = "",
    stringsAsFactors = FALSE
)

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
# LOAD EC / KO NAMES
# ============================================================

ec_names <- read.delim(
    gzfile(ec_name_file),
    sep = "\t",
    header = FALSE,
    quote = "",
    comment.char = "",
    stringsAsFactors = FALSE
)

ec_names <- ec_names[, 1:2]

colnames(ec_names) <- c(
    "Feature",
    "Functional_name"
)

ko_names <- read.delim(
    gzfile(ko_name_file),
    sep = "\t",
    header = FALSE,
    quote = "",
    comment.char = "",
    stringsAsFactors = FALSE
)

ko_names <- ko_names[, 1:2]

colnames(ko_names) <- c(
    "Feature",
    "Functional_name"
)

# ============================================================
# ADD FUNCTION NAMES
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
] <- "Unannotated"

ko$Functional_name[
    is.na(ko$Functional_name)
] <- "Unannotated"

# ============================================================
# CONSERVATIVE SEARCH PATTERNS
# ============================================================

patterns <- list(

    Acetate = paste0(
        "acetate|acetic acid|",
        "acetate kinase|",
        "phosphotransacetylase|",
        "acetyl phosphate"
    ),

    Propionate = paste0(
        "propionate|propionic acid|",
        "propionyl|",
        "methylmalonyl|",
        "propanediol|",
        "acrylate"
    ),

    Butyrate = paste0(
        "butyrate|butyric acid|",
        "butyryl|",
        "butanoate|",
        "butanoyl|",
        "crotonyl"
    ),

    Branched_chain_SCFA = paste0(
        "isobutyrate|",
        "isovalerate|",
        "isovaleric|",
        "2-methylbutyrate|",
        "2-methylbutanoate|",
        "branched-chain fatty acid"
    ),

    Lactate = paste0(
        "lactate|",
        "lactic acid|",
        "lactyl"
    ),

    Succinate = paste0(
        "succinate|",
        "succinic acid|",
        "succinyl"
    ),

    Fermentation = paste0(
        "fermentation|",
        "fermentative"
    )
)

# ============================================================
# SEARCH FUNCTION
# ============================================================

find_hits <- function(
    data,
    annotation_column,
    system_name
) {

    result_list <- list()

    counter <- 1

    for (
        category in names(patterns)
    ) {

        pattern <- patterns[[category]]

        hit <- grepl(
            pattern,
            data[[annotation_column]],
            ignore.case = TRUE
        )

        tmp <- data[
            hit,
            ,
            drop = FALSE
        ]

        if (
            nrow(tmp) > 0
        ) {

            tmp$SCFA_category <- category

            tmp$Annotation_system <-
                system_name

            result_list[[counter]] <-
                tmp

            counter <- counter + 1
        }
    }

    if (
        length(result_list) == 0
    ) {
        return(
            data.frame()
        )
    }

    out <- do.call(
        rbind,
        result_list
    )

    rownames(out) <- NULL

    out
}

# ============================================================
# FIND METACYC HITS
# ============================================================

path_hits <- find_hits(
    paths,
    "Pathway",
    "MetaCyc"
)

# ============================================================
# FIND EC HITS
# ============================================================

ec_hits <- find_hits(
    ec,
    "Functional_name",
    "EC"
)

# ============================================================
# FIND KO HITS
# ============================================================

ko_hits <- find_hits(
    ko,
    "Functional_name",
    "KO"
)

# ============================================================
# SAVE FULL TABLES
# ============================================================

write.table(
    path_hits,
    file = file.path(
        outdir,
        "scfa_metacyc_discovery.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

write.table(
    ec_hits,
    file = file.path(
        outdir,
        "scfa_ec_discovery.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

write.table(
    ko_hits,
    file = file.path(
        outdir,
        "scfa_ko_discovery.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

# ============================================================
# CATEGORY SUMMARIES
# ============================================================

make_summary <- function(x) {

    if (
        nrow(x) == 0
    ) {
        return(
            data.frame(
                SCFA_category = character(),
                Number_of_hits = integer()
            )
        )
    }

    z <- as.data.frame(
        table(
            x$SCFA_category
        )
    )

    colnames(z) <- c(
        "SCFA_category",
        "Number_of_hits"
    )

    z[
        z$Number_of_hits > 0,
        ,
        drop = FALSE
    ]
}

path_summary <- make_summary(
    path_hits
)

ec_summary <- make_summary(
    ec_hits
)

ko_summary <- make_summary(
    ko_hits
)

# ============================================================
# IDENTIFY COMPLETE-SEPARATION HITS
# ============================================================

path_complete <- path_hits[
    abs(path_hits$Cliffs_delta) >
        0.999999,
    ,
    drop = FALSE
]

ec_complete <- ec_hits[
    abs(ec_hits$Cliffs_delta) >
        0.999999,
    ,
    drop = FALSE
]

ko_complete <- ko_hits[
    abs(ko_hits$Cliffs_delta) >
        0.999999,
    ,
    drop = FALSE
]

write.table(
    path_complete,
    file = file.path(
        outdir,
        "scfa_metacyc_complete_separation.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

write.table(
    ec_complete,
    file = file.path(
        outdir,
        "scfa_ec_complete_separation.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

write.table(
    ko_complete,
    file = file.path(
        outdir,
        "scfa_ko_complete_separation.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

# ============================================================
# REPORT
# ============================================================

summary_file <- file.path(
    outdir,
    "scfa_discovery_summary.txt"
)

sink(summary_file)

cat(
    "SCFA-ASSOCIATED FUNCTION DISCOVERY\n"
)

cat(
    "==================================\n\n"
)

cat(
    "METACYC PATHWAYS\n"
)

cat(
    "----------------\n"
)

print(
    path_summary,
    row.names = FALSE
)

cat(
    "\nComplete-separation MetaCyc hits:",
    nrow(path_complete),
    "\n\n"
)

cat(
    "LEVEL-4 EC FUNCTIONS\n"
)

cat(
    "--------------------\n"
)

print(
    ec_summary,
    row.names = FALSE
)

cat(
    "\nComplete-separation EC hits:",
    nrow(ec_complete),
    "\n\n"
)

cat(
    "KEGG ORTHOLOGS\n"
)

cat(
    "---------------\n"
)

print(
    ko_summary,
    row.names = FALSE
)

cat(
    "\nComplete-separation KO hits:",
    nrow(ko_complete),
    "\n\n"
)

cat(
    "IMPORTANT INTERPRETATION\n"
)

cat(
    "------------------------\n"
)

cat(
    paste0(
        "This is a discovery screen only. A keyword match does ",
        "not establish that a function produces an SCFA. ",
        "Hits must next be classified as production, utilization, ",
        "precursor/intermediate metabolism or ambiguous. ",
        "Metagenomic functions indicate metabolic potential and ",
        "do not measure actual SCFA concentrations.\n"
    )
)

sink()

cat("\n")
cat(
    readLines(summary_file),
    sep = "\n"
)
cat("\n")

