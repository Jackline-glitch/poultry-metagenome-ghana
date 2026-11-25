#!/usr/bin/env Rscript

# ============================================================
# SCFA EC/KO VALIDATION
#
# Purpose:
# Validate the curated MetaCyc SCFA results using selected
# canonical / biologically informative EC and KO functions.
#
# This does NOT estimate metabolite concentrations.
# ============================================================

root <- "/data/poultry_metagenome"

outdir <- file.path(
    root,
    "results/functional/humann/scfa/enzyme_validation"
)

dir.create(
    outdir,
    recursive = TRUE,
    showWarnings = FALSE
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

mapping_dir <- "/data/databases/humann/utility_mapping/utility_mapping"

ec_name_file <- file.path(
    mapping_dir,
    "map_ec_name.txt.gz"
)

ko_name_file <- file.path(
    mapping_dir,
    "map_ko_name.txt.gz"
)

# ============================================================
# LOAD EFFECT TABLES
# ============================================================

ec <- read.delim(
    ec_file,
    sep = "\t",
    header = TRUE,
    check.names = FALSE,
    quote = "",
    stringsAsFactors = FALSE
)

ko <- read.delim(
    ko_file,
    sep = "\t",
    header = TRUE,
    check.names = FALSE,
    quote = "",
    stringsAsFactors = FALSE
)

# ============================================================
# LOAD FUNCTION NAMES
# ============================================================

ec_names <- read.delim(
    gzfile(ec_name_file),
    sep = "\t",
    header = FALSE,
    quote = "",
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
    stringsAsFactors = FALSE
)

ko_names <- ko_names[, 1:2]

colnames(ko_names) <- c(
    "Feature",
    "Functional_name"
)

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

# ============================================================
# CANONICAL EC TARGETS
# ============================================================

targets <- data.frame(

    Feature = c(
        "2.3.1.8",    # phosphate acetyltransferase
        "2.7.2.1",    # acetate kinase

        "2.7.2.15",   # propionate kinase
        "5.4.99.2",   # methylmalonyl-CoA mutase
        "4.2.1.28",   # propanediol dehydratase

        "2.3.1.19",   # phosphate butyryltransferase
        "2.7.2.7",    # butyrate kinase

        "1.1.1.27",   # L-lactate dehydrogenase

        "2.6.1.42"    # branched-chain amino acid aminotransferase
    ),

    Metabolic_route = c(
        "Acetate",
        "Acetate",

        "Propionate",
        "Propionate",
        "Propionate",

        "Butyrate",
        "Butyrate",

        "Lactate",

        "BCFA precursor"
    ),

    Marker_role = c(
        "Acetyl-CoA to acetyl-phosphate",
        "Acetyl-phosphate to acetate",

        "Propionyl-phosphate to propionate",
        "Methylmalonyl-CoA pathway component",
        "Propanediol-associated propionate route",

        "Butyryl-CoA to butyryl-phosphate",
        "Butyryl-phosphate to butyrate",

        "Pyruvate-lactate interconversion",

        "Branched-chain amino-acid catabolism"
    ),

    stringsAsFactors = FALSE
)

ec_valid <- merge(
    targets,
    ec,
    by = "Feature",
    all.x = TRUE,
    sort = FALSE
)

ec_valid$Target_order <- match(
    ec_valid$Feature,
    targets$Feature
)

ec_valid <- ec_valid[
    order(ec_valid$Target_order),
]

# ============================================================
# KO DISCOVERY USING STRICT FUNCTIONAL TERMS
# ============================================================

ko_patterns <- data.frame(

    Metabolic_route = c(
        "Acetate",
        "Acetate",

        "Propionate",
        "Propionate",
        "Propionate",

        "Butyrate",
        "Butyrate",
        "Butyrate",

        "Lactate",

        "BCFA precursor"
    ),

    Marker_role = c(
        "Phosphate acetyltransferase",
        "Acetate kinase",

        "Propionate kinase",
        "Methylmalonyl-CoA mutase",
        "Propanediol dehydratase",

        "Phosphate butyryltransferase",
        "Butyrate kinase",
        "Butyryl-CoA dehydrogenase",

        "Lactate dehydrogenase",

        "Branched-chain amino-acid aminotransferase"
    ),

    Pattern = c(
        "phosphotransacetylase|phosphate acetyltransferase",
        "^acetate kinase",

        "^propionate kinase",
        "methylmalonyl-CoA mutase",
        "propanediol dehydratase",

        "phosphate butyryltransferase",
        "^butyrate kinase",
        "butyryl-CoA dehydrogenase",

        "lactate dehydrogenase",

        "branched-chain.*aminotransferase|branched-chain.*transaminase"
    ),

    stringsAsFactors = FALSE
)

ko_hits <- list()
counter <- 1

for (
    i in seq_len(
        nrow(ko_patterns)
    )
) {

    hit <- grepl(
        ko_patterns$Pattern[i],
        ko$Functional_name,
        ignore.case = TRUE
    )

    tmp <- ko[
        hit,
        ,
        drop = FALSE
    ]

    if (
        nrow(tmp) > 0
    ) {

        tmp$Metabolic_route <-
            ko_patterns$Metabolic_route[i]

        tmp$Marker_role <-
            ko_patterns$Marker_role[i]

        ko_hits[[counter]] <- tmp

        counter <- counter + 1
    }
}

if (
    length(ko_hits) > 0
) {

    ko_valid <- do.call(
        rbind,
        ko_hits
    )

    rownames(ko_valid) <- NULL

} else {

    ko_valid <- data.frame()
}

# ============================================================
# SAVE RESULTS
# ============================================================

write.table(
    ec_valid,
    file = file.path(
        outdir,
        "scfa_canonical_EC_validation.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

write.table(
    ko_valid,
    file = file.path(
        outdir,
        "scfa_canonical_KO_validation.tsv"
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
    "scfa_enzyme_validation_summary.txt"
)

sink(summary_file)

cat(
    "SCFA EC/KO ENZYME VALIDATION\n"
)

cat(
    "=============================\n\n"
)

cat(
    "EC TARGETS\n"
)

cat(
    "----------\n"
)

for (
    i in seq_len(
        nrow(ec_valid)
    )
) {

    if (
        is.na(
            ec_valid$Commercial_mean_CPM[i]
        )
    ) {

        cat(
            ec_valid$Feature[i],
            " | ",
            ec_valid$Metabolic_route[i],
            " | NOT DETECTED / NOT RETAINED\n",
            sep = ""
        )

    } else {

        cat(
            ec_valid$Feature[i],
            " | ",
            ec_valid$Metabolic_route[i],
            " | ",
            ec_valid$Functional_name[i],
            " | C=",
            round(
                ec_valid$Commercial_mean_CPM[i],
                2
            ),
            " | FR=",
            round(
                ec_valid$FreeRange_mean_CPM[i],
                2
            ),
            " | log2FC=",
            round(
                ec_valid$Log2FC_Commercial_vs_FreeRange[i],
                3
            ),
            " | delta=",
            round(
                ec_valid$Cliffs_delta[i],
                3
            ),
            " | P=",
            ec_valid$Exact_P[i],
            "\n",
            sep = ""
        )
    }
}

cat(
    "\nKO TARGETS\n"
)

cat(
    "----------\n"
)

if (
    nrow(ko_valid) == 0
) {

    cat(
        "No canonical KO markers recovered.\n"
    )

} else {

    for (
        i in seq_len(
            nrow(ko_valid)
        )
    ) {

        cat(
            ko_valid$Feature[i],
            " | ",
            ko_valid$Metabolic_route[i],
            " | ",
            ko_valid$Marker_role[i],
            " | C=",
            round(
                ko_valid$Commercial_mean_CPM[i],
                2
            ),
            " | FR=",
            round(
                ko_valid$FreeRange_mean_CPM[i],
                2
            ),
            " | delta=",
            round(
                ko_valid$Cliffs_delta[i],
                3
            ),
            " | P=",
            ko_valid$Exact_P[i],
            "\n",
            sep = ""
        )
    }
}

cat(
    "\nINTERPRETATION RULE\n"
)

cat(
    "-------------------\n"
)

cat(
    paste0(
        "These enzyme markers are used only as orthogonal support ",
        "for the MetaCyc pathway results. Individual enzymes can ",
        "participate in multiple metabolic contexts, so no single ",
        "EC or KO should be interpreted as proof of SCFA production. ",
        "Evidence is strongest when pathway-level and enzyme-level ",
        "results are directionally concordant.\n"
    )
)

sink()

cat("\n")
cat(
    readLines(summary_file),
    sep = "\n"
)
cat("\n")

