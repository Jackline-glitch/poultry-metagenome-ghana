#!/usr/bin/env Rscript

# ============================================================
# PUBLICATION-QUALITY FUNCTIONAL PATHWAY FIGURE
#
# Panel A:
#   35 MetaCyc pathways showing complete group separation
#   between Commercial and Free-range farms.
#
# Panel B:
#   Selected direction-concordant classified taxa contributing
#   to management-associated pathway differences.
#
# Independent biological units:
#   Commercial = 3 farm-level composite metagenomes
#   Free-range = 3 farm-level composite metagenomes
# ============================================================


suppressPackageStartupMessages({
    library(ggplot2)
    library(grid)
})


# ============================================================
# 1. PATHS
# ============================================================

root <- "/data/poultry_metagenome"

effect_file <- file.path(
    root,
    "results/functional/humann/pathway_comparison",
    "pathway_effects_ranked.tsv"
)

driver_file <- file.path(
    root,
    "results/functional/humann/taxon_contributions",
    "candidate_pathway_direction_concordant_taxa.tsv"
)

outdir <- file.path(
    root,
    "results/functional/humann/figures"
)

dir.create(
    outdir,
    recursive = TRUE,
    showWarnings = FALSE
)


# ============================================================
# 2. COLOURS
# ============================================================

commercial_col <- "#E86E25"
freerange_col  <- "#2C974B"


# ============================================================
# 3. HELPER FUNCTIONS
# ============================================================

clean_pathway <- function(x) {

    # Replace HTML beta symbol
    x <- gsub(
        "&beta;",
        "beta",
        x,
        fixed = TRUE
    )

    # Shorten long MetaCyc descriptions for plotting only
    x <- gsub(
        "superpathway of ",
        "",
        x,
        ignore.case = TRUE
    )

    x <- gsub(
        " \\(meso-diaminopimelate containing\\)",
        "",
        x
    )

    x <- gsub(
        " \\(ortho-cleavage pathway\\)",
        "",
        x
    )

    x <- gsub(
        " \\(meta-cleavage pathway\\)",
        "",
        x
    )

    x <- gsub(
        " \\(late cobalt incorporation\\)",
        "",
        x
    )

    x <- gsub(
        " \\(from L-methionine\\)",
        "",
        x
    )

    x <- gsub(
        " \\(from threonine\\)",
        "",
        x
    )

    x
}


clean_taxon <- function(x) {

    # Example:
    # g__Escherichia.s__Escherichia_coli
    #
    # becomes:
    # Escherichia coli

    x <- sub(
        "^.*\\.s__",
        "",
        x
    )

    x <- gsub(
        "_",
        " ",
        x
    )

    x
}


# ============================================================
# 4. LOAD PATHWAY EFFECT RESULTS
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
# 5. PANEL A DATA
# ============================================================

panelA <- effects[
    abs(effects$Cliffs_delta) > 0.999999,
    ,
    drop = FALSE
]

if (nrow(panelA) != 35) {

    warning(
        paste(
            "Expected 35 complete-separation pathways;",
            "found",
            nrow(panelA)
        )
    )
}

panelA$Plot_direction <- ifelse(
    panelA$Log2FC_Commercial_vs_FreeRange > 0,
    "Commercial-associated",
    "Free-range-associated"
)

panelA$Label <- clean_pathway(
    panelA$Pathway
)

# Sort from strongest free-range effect
# to strongest commercial effect

panelA <- panelA[
    order(
        panelA$Log2FC_Commercial_vs_FreeRange
    ),
]

panelA$Label <- factor(
    panelA$Label,
    levels = rev(panelA$Label)
)

panelA$Value_label <- sprintf(
    "%.2f",
    panelA$Log2FC_Commercial_vs_FreeRange
)


# ============================================================
# 6. PANEL A PLOT
# ============================================================

pA <- ggplot(
    panelA,
    aes(
        x = Label,
        y = Log2FC_Commercial_vs_FreeRange,
        fill = Plot_direction
    )
) +

    geom_hline(
        yintercept = 0,
        linewidth = 0.5
    ) +

    geom_col(
        width = 0.72
    ) +

    geom_text(
        aes(
            label = Value_label,
            hjust = ifelse(
                Log2FC_Commercial_vs_FreeRange >= 0,
                -0.18,
                1.18
            )
        ),
        size = 3.1
    ) +

    coord_flip(
        clip = "off"
    ) +

    scale_fill_manual(
        values = c(
            "Commercial-associated" =
                commercial_col,

            "Free-range-associated" =
                freerange_col
        )
    ) +

    scale_y_continuous(
        limits = c(-4.35, 4.35),
        breaks = seq(-4, 4, 1),
        expand = c(0, 0)
    ) +

    labs(
        title =
            "A. Pathways with complete group separation",

        subtitle =
            "All pathways shown: |Cliff's delta| = 1.0; exact permutation P = 0.10",

        x = NULL,

        y =
            "log2 fold change (Commercial / Free-range)",

        fill = NULL
    ) +

    theme_classic(
        base_size = 11
    ) +

    theme(
        plot.title = element_text(
            face = "bold",
            size = 15,
            margin = margin(b = 3)
        ),

        plot.subtitle = element_text(
            size = 10,
            margin = margin(b = 8)
        ),

        axis.text.y = element_text(
            size = 8.4
        ),

        axis.text.x = element_text(
            size = 9.5
        ),

        axis.title.x = element_text(
            face = "bold",
            size = 10.5,
            margin = margin(t = 7)
        ),

        legend.position = "top",

        legend.justification = "center",

        legend.text = element_text(
            face = "bold",
            size = 10.5
        ),

        legend.key.width = unit(
            1.0,
            "cm"
        ),

        panel.grid.major =
            element_blank(),

        panel.grid.minor =
            element_blank(),

        plot.margin = margin(
            5,
            35,
            5,
            5
        )
    )


# ============================================================
# 7. LOAD TAXON-CONTRIBUTION RESULTS
# ============================================================

drivers <- read.delim(
    driver_file,
    sep = "\t",
    header = TRUE,
    check.names = FALSE,
    quote = "",
    comment.char = "",
    stringsAsFactors = FALSE
)


# ============================================================
# 8. SELECT NON-REDUNDANT PATHWAYS FOR PANEL B
# ============================================================

selected <- c(

    # --------------------------------------------------------
    # Commercial-associated
    # --------------------------------------------------------

    "PWY-7111: pyruvate fermentation to isobutanol (engineered)",

    "VALSYN-PWY: L-valine biosynthesis",

    "PWY-7560: methylerythritol phosphate pathway II",

    "ILEUSYN-PWY: L-isoleucine biosynthesis I (from threonine)",

    "PWY-5103: L-isoleucine biosynthesis III",

    "PWY-6121: 5-aminoimidazole ribonucleotide biosynthesis I",

    "FERMENTATION-PWY: mixed acid fermentation",


    # --------------------------------------------------------
    # Free-range-associated
    # --------------------------------------------------------

    "PWY0-1586: peptidoglycan maturation (meso-diaminopimelate containing)",

    "PWY0-1298: superpathway of pyrimidine deoxyribonucleosides degradation",

    "PWY-5692: allantoin degradation to glyoxylate II",

    "PROTOCATECHUATE-ORTHO-CLEAVAGE-PWY: protocatechuate degradation II (ortho-cleavage pathway)",

    "PWY0-845: superpathway of pyridoxal 5'-phosphate biosynthesis and salvage",

    "PWY-8131: 5'-deoxyadenosine degradation II",

    "PWY-6501: D-glucuronate degradation II",

    "GALLATE-DEGRADATION-II-PWY: gallate degradation I"
)


panelB <- drivers[
    drivers$Pathway %in% selected,
    ,
    drop = FALSE
]

if (nrow(panelB) != length(selected)) {

    warning(
        paste(
            "Expected",
            length(selected),
            "Panel B pathways;",
            "found",
            nrow(panelB)
        )
    )
}


# ============================================================
# 9. PREPARE PANEL B DATA
# ============================================================

panelB$order_number <- match(
    panelB$Pathway,
    selected
)

panelB <- panelB[
    order(panelB$order_number),
]

panelB$Plot_pathway <- clean_pathway(
    panelB$Pathway
)

panelB$Taxon_clean <- clean_taxon(
    panelB$Best_concordant_taxon
)


# ------------------------------------------------------------
# Signed percentage of pathway-level difference explained
# by the best direction-concordant classified taxon
# ------------------------------------------------------------

panelB$Signed_explained_pct <- ifelse(
    panelB$Pathway_direction == "Commercial",
    panelB$Directional_difference_explained_pct,
    -panelB$Directional_difference_explained_pct
)


panelB$Plot_direction <- ifelse(
    panelB$Pathway_direction == "Commercial",
    "Commercial-associated",
    "Free-range-associated"
)


panelB$Percent_label <- sprintf(
    "%.1f%%",
    abs(panelB$Signed_explained_pct)
)


# ------------------------------------------------------------
# Percentage label positions
# ------------------------------------------------------------

panelB$Percent_x <- ifelse(
    panelB$Signed_explained_pct >= 0,
    panelB$Signed_explained_pct + 2.5,
    panelB$Signed_explained_pct - 2.5
)

panelB$Percent_hjust <- ifelse(
    panelB$Signed_explained_pct >= 0,
    0,
    1
)


# ------------------------------------------------------------
# All taxon names placed in ONE aligned right-hand column
# ------------------------------------------------------------

panelB$Taxon_x <- 58
panelB$Taxon_hjust <- 0


# ------------------------------------------------------------
# Order pathways
# ------------------------------------------------------------

panelB$Plot_pathway <- factor(
    panelB$Plot_pathway,
    levels = rev(panelB$Plot_pathway)
)


# ============================================================
# 10. PANEL B PLOT
# ============================================================

pB <- ggplot(
    panelB,
    aes(
        x = Signed_explained_pct,
        y = Plot_pathway
    )
) +

    # --------------------------------------------------------
    # Zero reference line
    # --------------------------------------------------------

    geom_vline(
        xintercept = 0,
        linewidth = 0.5
    ) +

    # --------------------------------------------------------
    # Faint horizontal row guides
    # --------------------------------------------------------

    geom_hline(
        yintercept =
            seq_len(nrow(panelB)),
        linewidth = 0.15,
        colour = "grey92"
    ) +

    # --------------------------------------------------------
    # Bubbles
    #
    # Bubble position =
    # contribution to pathway-level difference
    #
    # Bubble size =
    # taxon's share of pathway abundance in enriched group
    # --------------------------------------------------------

    geom_point(
        aes(
            size =
                Relevant_group_contribution_pct,

            fill =
                Plot_direction
        ),
        shape = 21,
        colour = "white",
        stroke = 0.6
    ) +

    # --------------------------------------------------------
    # Percentage adjacent to each bubble
    # --------------------------------------------------------

    geom_text(
        aes(
            x = Percent_x,
            label = Percent_label,
            hjust = Percent_hjust
        ),
        size = 3.4,
        fontface = "bold"
    ) +

    # --------------------------------------------------------
    # Taxon names aligned in one right-hand column
    # --------------------------------------------------------

    geom_text(
        aes(
            x = Taxon_x,
            label = Taxon_clean,
            hjust = Taxon_hjust
        ),
        size = 3.25,
        fontface = "italic"
    ) +

    # --------------------------------------------------------
    # Hide fill legend because direction is already encoded
    # by bubble colour and pathway effect direction
    # --------------------------------------------------------

    scale_fill_manual(
        values = c(
            "Commercial-associated" =
                commercial_col,

            "Free-range-associated" =
                freerange_col
        ),
        guide = "none"
    ) +

    # --------------------------------------------------------
    # Bubble-size legend
    # --------------------------------------------------------

    scale_size_continuous(
        name =
            "Taxon contribution to pathway abundance\nin enriched group (%)",

        range = c(
            3.5,
            10
        ),

        breaks = c(
            5,
            10,
            15
        ),

        limits = c(
            0,
            max(
                panelB$Relevant_group_contribution_pct,
                na.rm = TRUE
            )
        ),

        guide = guide_legend(
            title.position = "top",
            title.hjust = 0.5,
            nrow = 1
        )
    ) +

    # --------------------------------------------------------
    # Wider x-axis leaves space for right taxon column
    # --------------------------------------------------------

    scale_x_continuous(
        limits = c(
            -65,
            105
        ),

        breaks = seq(
            -60,
            60,
            20
        )
    ) +

    coord_cartesian(
        clip = "off"
    ) +

    labs(
        title =
            "B. Best direction-concordant classified taxonomic contributors",

        subtitle = paste0(
            "29 of 35 candidate pathways had a direction-concordant classified contributor; ",
            "six remained taxonomically unresolved.\n",
            "Bubble position represents contribution to the pathway difference; ",
            "bubble size represents contribution to pathway abundance."
        ),

        x =
            "Contribution to pathway difference (%)",

        y = NULL
    ) +

    theme_classic(
        base_size = 11
    ) +

    theme(
        plot.title = element_text(
            face = "bold",
            size = 15,
            margin = margin(b = 3)
        ),

        plot.subtitle = element_text(
            size = 9.3,
            lineheight = 1.15,
            margin = margin(b = 10)
        ),

        axis.text.y = element_text(
            size = 8.6
        ),

        axis.text.x = element_text(
            size = 9.5
        ),

        axis.title.x = element_text(
            face = "bold",
            size = 10.5,
            margin = margin(t = 8)
        ),

        # Bubble-size legend only
        legend.position = "bottom",

        legend.direction = "horizontal",

        legend.title = element_text(
            face = "bold",
            size = 8.5
        ),

        legend.text = element_text(
            size = 8
        ),

        legend.key.width = unit(
            0.8,
            "cm"
        ),

        legend.spacing.x = unit(
            0.2,
            "cm"
        ),

        panel.grid.major =
            element_blank(),

        panel.grid.minor =
            element_blank(),

        plot.margin = margin(
            5,
            40,
            5,
            5
        )
    )


# ============================================================
# 11. COMPLETE FIGURE FUNCTION
# ============================================================

draw_complete_figure <- function() {

    grid.newpage()


    # ========================================================
    # MAIN TITLE
    # ========================================================

    grid.text(
        paste0(
            "Management-associated functional pathway ",
            "differences in poultry metagenomes"
        ),
        x = 0.50,
        y = 0.986,
        gp = gpar(
            fontsize = 18,
            fontface = "bold"
        )
    )


    # ========================================================
    # MAIN SUBTITLE
    # ========================================================

    grid.text(
        paste0(
            "HUMAnN functional profiling of six farm-level composite metagenomes ",
            "(3 Commercial, 3 Free-range); characterized MetaCyc pathways"
        ),
        x = 0.50,
        y = 0.966,
        gp = gpar(
            fontsize = 10.5
        )
    )


    # ========================================================
    # PANEL A
    # ========================================================

    print(
        pA,
        vp = viewport(
            x = 0.50,
            y = 0.700,
            width = 0.96,
            height = 0.520
        )
    )


    # ========================================================
    # PANEL B
    #
    # Slightly taller to accommodate legend
    # ========================================================

    print(
        pB,
        vp = viewport(
            x = 0.50,
            y = 0.285,
            width = 0.96,
            height = 0.355
        )
    )


    # ========================================================
    # RIGHT-COLUMN HEADER
    # ========================================================

    grid.text(
        "Best concordant classified taxon",
        x = 0.785,
        y = 0.425,
        just = "left",
        gp = gpar(
            fontsize = 8.8,
            fontface = "bold"
        )
    )


    # ========================================================
    # INTERPRETATION CALLOUT
    # ========================================================

    grid.roundrect(
        x = 0.50,
        y = 0.070,
        width = 0.93,
        height = 0.050,
        r = unit(
            0.01,
            "npc"
        ),
        gp = gpar(
            fill = "#FFF4DB",
            col = "#9A8A65",
            lwd = 0.8
        )
    )


    grid.text(
        paste0(
            "Among taxonomically resolved contributions, commercial-associated pathways ",
            "were predominantly linked to E. coli,\n",
            "whereas free-range-associated pathways involved a more diverse set of taxa."
        ),
        x = 0.50,
        y = 0.070,
        gp = gpar(
            fontsize = 9.6,
            fontface = "bold"
        )
    )


    # ========================================================
    # FOOTER
    # ========================================================

    grid.text(
        paste0(
            "Six complete-separation pathways were taxonomically unresolved: ",
            "PWY-7376, PWY-7052, PWY-8181, ILEUDEG-PWY, ",
            "PWY-7384 and P164-PWY. ",
            "Taxon attribution represents the HUMAnN-resolved fraction ",
            "of pathway abundance."
        ),
        x = 0.50,
        y = 0.025,
        gp = gpar(
            fontsize = 7.6
        )
    )
}


# ============================================================
# 12. SAVE COMBINED VECTOR PDF
# ============================================================

pdf_file <- file.path(
    outdir,
    "functional_pathway_management_figure.pdf"
)

pdf(
    pdf_file,
    width = 13,
    height = 17,
    useDingbats = FALSE
)

draw_complete_figure()

dev.off()


# ============================================================
# 13. SAVE COMBINED HIGH-RESOLUTION PNG
# ============================================================

png_file <- file.path(
    outdir,
    "functional_pathway_management_figure.png"
)

png(
    png_file,
    width = 3900,
    height = 5100,
    res = 300
)

draw_complete_figure()

dev.off()


# ============================================================
# 14. SAVE PANEL A SEPARATELY
# ============================================================

ggsave(
    filename = file.path(
        outdir,
        "functional_pathway_panelA_complete_separation.pdf"
    ),
    plot = pA,
    width = 12,
    height = 11,
    device = cairo_pdf
)

ggsave(
    filename = file.path(
        outdir,
        "functional_pathway_panelA_complete_separation.png"
    ),
    plot = pA,
    width = 12,
    height = 11,
    dpi = 600
)


# ============================================================
# 15. SAVE PANEL B SEPARATELY
# ============================================================

ggsave(
    filename = file.path(
        outdir,
        "functional_pathway_panelB_taxon_contributors.pdf"
    ),
    plot = pB,
    width = 15,
    height = 8.5,
    device = cairo_pdf
)

ggsave(
    filename = file.path(
        outdir,
        "functional_pathway_panelB_taxon_contributors.png"
    ),
    plot = pB,
    width = 15,
    height = 8.5,
    dpi = 600
)


# ============================================================
# 16. SAVE EXACT DATA USED FOR PANEL A
# ============================================================

write.table(
    panelA[
        ,
        c(
            "Pathway",
            "Direction",
            "Commercial_mean_CPM",
            "FreeRange_mean_CPM",
            "Log2FC_Commercial_vs_FreeRange",
            "Cliffs_delta",
            "Exact_P",
            "FDR_BH"
        )
    ],

    file = file.path(
        outdir,
        "functional_pathway_figure_panelA_data.tsv"
    ),

    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)


# ============================================================
# 17. SAVE EXACT DATA USED FOR PANEL B
# ============================================================

write.table(
    panelB[
        ,
        c(
            "Pathway",
            "Pathway_direction",
            "Pathway_log2FC",
            "Best_concordant_taxon",
            "Taxon_Commercial_CPM",
            "Taxon_FreeRange_CPM",
            "Directional_difference_explained_pct",
            "Relevant_group_contribution_pct",
            "Attribution_strength"
        )
    ],

    file = file.path(
        outdir,
        "functional_pathway_figure_panelB_data.tsv"
    ),

    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)


# ============================================================
# 18. FINAL REPORT
# ============================================================

cat("\n")
cat("============================================================\n")
cat("FUNCTIONAL PATHWAY FIGURE GENERATION COMPLETE\n")
cat("============================================================\n\n")

cat(
    "Panel A complete-separation pathways:",
    nrow(panelA),
    "\n"
)

cat(
    "  Free-range-associated:",
    sum(
        panelA$Direction ==
        "Free-range"
    ),
    "\n"
)

cat(
    "  Commercial-associated:",
    sum(
        panelA$Direction ==
        "Commercial"
    ),
    "\n\n"
)

cat(
    "Panel B selected pathways:",
    nrow(panelB),
    "\n"
)

cat(
    "  Free-range-associated:",
    sum(
        panelB$Pathway_direction ==
        "Free-range"
    ),
    "\n"
)

cat(
    "  Commercial-associated:",
    sum(
        panelB$Pathway_direction ==
        "Commercial"
    ),
    "\n\n"
)

cat("Main vector PDF:\n")
cat(pdf_file, "\n\n")

cat("Main 300-dpi PNG:\n")
cat(png_file, "\n\n")

cat("Separate 600-dpi panels and source-data tables:\n")
cat(outdir, "\n")

cat("\n============================================================\n")
