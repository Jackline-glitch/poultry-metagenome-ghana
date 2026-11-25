#!/usr/bin/env Rscript

infile <- paste0(
    "/data/poultry_metagenome/results/functional/humann/",
    "taxon_contributions/",
    "candidate_pathway_taxon_contributions_classified.tsv"
)

outfile <- paste0(
    "/data/poultry_metagenome/results/functional/humann/",
    "taxon_contributions/",
    "candidate_pathway_top_classified_taxa.tsv"
)

d <- read.delim(
    infile,
    sep="\t",
    header=TRUE,
    check.names=FALSE,
    quote="",
    stringsAsFactors=FALSE
)

paths <- unique(d$Pathway)

out <- do.call(
    rbind,
    lapply(paths, function(p) {

        x <- d[d$Pathway == p, , drop=FALSE]

        ctop <- x[
            which.max(x$Commercial_mean_CPM),
            ,
            drop=FALSE
        ]

        ftop <- x[
            which.max(x$FreeRange_mean_CPM),
            ,
            drop=FALSE
        ]

        data.frame(
            Pathway = p,

            Commercial_top_classified_taxon =
                ctop$Taxon,

            Commercial_CPM =
                ctop$Commercial_mean_CPM,

            Commercial_contribution_pct =
                ctop$Commercial_mean_contribution_pct,

            FreeRange_top_classified_taxon =
                ftop$Taxon,

            FreeRange_CPM =
                ftop$FreeRange_mean_CPM,

            FreeRange_contribution_pct =
                ftop$FreeRange_mean_contribution_pct,

            Same_classified_driver =
                ctop$Taxon == ftop$Taxon,

            stringsAsFactors=FALSE
        )
    })
)

write.table(
    out,
    outfile,
    sep="\t",
    quote=FALSE,
    row.names=FALSE
)

cat("Pathways summarized:", nrow(out), "\n")
cat(
    "Same classified leader:",
    sum(out$Same_classified_driver),
    "\n"
)
cat(
    "Different classified leader:",
    sum(!out$Same_classified_driver),
    "\n"
)
