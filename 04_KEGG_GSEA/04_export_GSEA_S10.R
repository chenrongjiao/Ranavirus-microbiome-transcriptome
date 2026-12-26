
suppressPackageStartupMessages({
  library(openxlsx)
})

root <- Sys.getenv("ROOT")
base <- Sys.getenv("BASE")
audit <- file.path(root, "00_Revision_Audit")

resdir <- file.path(base, "Results_v1")

mapdir <- file.path(
  audit, "Orthology_Final_Historical_Mapping"
)

keggdir <- file.path(
  audit, "KEGG_Final_Historical_Mapping"
)

figdir <- file.path(base, "Figure4_Final_v3")

outdir <- file.path(
  base, "Supplementary_Table_Final"
)

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# ==================================================
# 1. Read validated source files
# ==================================================

read_tsv <- function(path) {

  if (!file.exists(path)) {
    stop("Missing file: ", path)
  }

  # Preserve pathway IDs with leading zeros
  header <- names(read.delim(
    path, nrows = 0, check.names = FALSE
  ))

  classes <- rep(NA_character_, length(header))
  names(classes) <- header

  id_cols <- intersect(
    header,
    c("Pathway_ID", "Orthogroup", "KO_ID")
  )

  classes[id_cols] <- "character"

  read.delim(
    path,
    colClasses = classes,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
}

mapping <- read_tsv(file.path(
  mapdir,
  "Final_candidate_single_copy_OG_mapping.tsv"
))

excluded <- read_tsv(file.path(
  mapdir,
  "Excluded_single_copy_OGs.tsv"
))

coverage <- read_tsv(file.path(
  keggdir,
  "KEGG_OG_coverage.tsv"
))

support <- read_tsv(file.path(
  keggdir,
  "OG_pathway_species_support.tsv"
))

gene_sets <- read_tsv(file.path(
  keggdir,
  "KEGG_gene_set_summary.tsv"
))

gsea <- read_tsv(file.path(
  resdir,
  "GSEA_all_configurations.tsv"
))

leading <- read_tsv(file.path(
  resdir,
  "GSEA_all_leading_edge.tsv"
))

core <- read_tsv(file.path(
  resdir,
  "KO_Function_Audit",
  "AC_core_genes_verified_KO.tsv"
))

figure4 <- read_tsv(file.path(
  figdir,
  "Figure4B_data.tsv"
))

# ==================================================
# 2. Validate source data
# ==================================================

stopifnot(
  nrow(mapping) == 2392,
  nrow(excluded) == 228,
  nrow(coverage) == 3,
  nrow(support) == 2070,
  nrow(gene_sets) == 3,
  nrow(gsea) == 1383,
  nrow(core) == 35,
  nrow(figure4) == 36,
  !anyDuplicated(mapping$Orthogroup),
  !anyDuplicated(
    gsea[, c(
      "Species", "Configuration", "Pathway_ID"
    )]
  ),
  !anyDuplicated(
    support[, c("Pathway_ID", "Orthogroup")]
  )
)

stopifnot(
  all(gsea$pval >= 0 & gsea$pval <= 1),
  all(gsea$FDR >= 0 & gsea$FDR <= 1),
  all(is.finite(gsea$NES))
)

primary <- gsea[
  gsea$Configuration == "Primary",
]

stopifnot(nrow(primary) == 357)

cat("\nPrimary FDR significant counts:\n")

print(table(
  primary$Species[primary$FDR < 0.05]
))

# ==================================================
# 3. Export six ranking scores
# ==================================================

ranks <- data.frame(
  Orthogroup = mapping$Orthogroup,
  stringsAsFactors = FALSE
)

for (sp in c("AS7", "QS", "AC")) {

  for (method in c("SignedLogP", "Log2FC")) {

    f <- file.path(
      base, "Ranks",
      paste0(sp, "_", method, ".rnk")
    )

    r <- read.delim(
      f,
      header = FALSE,
      colClasses = c("character", "numeric")
    )

    stopifnot(
      nrow(r) == 2392,
      !anyDuplicated(r[[1]]),
      setequal(r[[1]], ranks$Orthogroup)
    )

    idx <- match(ranks$Orthogroup, r[[1]])

    score <- r[[2]][idx]

    ranks[[paste0(sp, "_", method)]] <- score

    ranks[[paste0(sp, "_", method, "_rank")]] <- idx
  }
}

# ==================================================
# 4. Robustness across four configurations
# ==================================================

configs <- c(
  "Primary",
  "Sensitivity_Rank",
  "Sensitivity_Support2",
  "Sensitivity_Intersection"
)

robustness <- do.call(
  rbind,
  lapply(seq_len(nrow(primary)), function(i) {

    p <- primary[i, ]

    d <- gsea[
      gsea$Species == p$Species &
      gsea$Pathway_ID == p$Pathway_ID,
    ]

    d <- d[match(
      configs, d$Configuration
    ), ]

    valid <- !is.na(d$NES) &
             !is.na(d$pval) &
             !is.na(d$FDR)

    n_tested <- sum(valid)

    n_positive <- sum(d$NES[valid] > 0)
    n_negative <- sum(d$NES[valid] < 0)

    n_same_direction <- sum(
      sign(d$NES[valid]) == sign(p$NES)
    )

    n_nominal <- sum(d$pval[valid] < 0.05)
    n_fdr <- sum(d$FDR[valid] < 0.05)

    classification <- if (
      p$FDR < 0.05 &&
      n_tested == 4 &&
      n_fdr >= 3 &&
      n_same_direction == 4
    ) {

      "Primary FDR significant; supported in >=3 configurations"

    } else if (p$FDR < 0.05) {

      "Primary FDR significant; limited sensitivity support"

    } else if (
      n_tested == 4 &&
      n_same_direction == 4 &&
      n_nominal == 4
    ) {

      "Consistent direction and nominal significance"

    } else {

      "Other enrichment pattern"
    }

    out <- data.frame(
      Species = p$Species,
      Pathway_ID = p$Pathway_ID,
      Pathway_Name = p$Pathway_Name,
      Primary_NES = p$NES,
      Primary_P = p$pval,
      Primary_FDR = p$FDR,
      Configurations_tested = n_tested,
      Positive_NES_count = n_positive,
      Negative_NES_count = n_negative,
      Same_direction_count = n_same_direction,
      Nominal_P005_count = n_nominal,
      FDR005_count = n_fdr,
      Classification = classification
    )

    for (j in seq_along(configs)) {

      nm <- configs[j]

      out[[paste0(nm, "_NES")]] <- d$NES[j]
      out[[paste0(nm, "_P")]] <- d$pval[j]
      out[[paste0(nm, "_FDR")]] <- d$FDR[j]
      out[[paste0(nm, "_Size")]] <- d$size[j]
    }

    out
  })
)

rownames(robustness) <- NULL

stopifnot(nrow(robustness) == 357)

# ==================================================
# 5. Analysis overview
# ==================================================

overview <- data.frame(
  Item = c(
    "Analysis",
    "Species",
    "Original orthogroups",
    "Original shared orthogroups",
    "Original shared single-copy orthogroups",
    "Final ranked orthogroups",
    "Excluded single-copy orthogroups",
    "Primary gene set",
    "Primary ranking metric",
    "Sensitivity 1",
    "Sensitivity 2",
    "Sensitivity 3",
    "GSEA software",
    "GSEA algorithm",
    "Minimum gene set size",
    "Maximum gene set size",
    "GSEA weighting parameter",
    "Score type",
    "eps",
    "sampleSize",
    "nPermSimple",
    "Random seed",
    "Multiple testing correction",
    "Primary significance",
    "Nominal significance",
    "Primary pathway tests",
    "All configuration tests",
    "Interpretation",
    "Annotation limitation"
  ),

  Value = c(
    "Orthology-restricted KEGG GSEA",
    "AS7; QS; AC",
    "11469",
    "5035",
    "2620",
    "2392",
    "228",
    "Union of species-specific pathway assignments",
    "sign(log2FC) * (-log10(P))",
    "Union gene sets; log2FC ranking",
    "Support from >=2 species; signed logP ranking",
    "Support from all 3 species; signed logP ranking",
    "fgsea v1.34.0",
    "fgseaMultilevel",
    "5",
    "500",
    "1",
    "std",
    "0",
    "101",
    "10000",
    "20261221",
    "BH within each species and configuration",
    "FDR < 0.05",
    "P < 0.05",
    "357",
    "1383",
    paste(
      "Direction consistency is distinct from",
      "FDR significance and does not establish",
      "a between-species interaction."
    ),
    paste(
      "KO-based functional assignments",
      "are computational annotations."
    )
  ),

  stringsAsFactors = FALSE
)

# ==================================================
# 6. Definitions
# ==================================================

definitions <- data.frame(
  Field = c(
    "AS7",
    "Orthogroup",
    "Pathway_ID",
    "Pathway_Name",
    "Species",
    "Configuration",
    "Rank_method",
    "Gene_set",
    "SignedLogP",
    "Log2FC",
    "size",
    "ES",
    "NES",
    "pval",
    "FDR",
    "leadingEdge",
    "Support_count",
    "AS7_support",
    "QS_support",
    "AC_support",
    "Union",
    "Support2",
    "Intersection",
    "Configurations_tested",
    "Same_direction_count",
    "Nominal_P005_count",
    "FDR005_count",
    "Classification",
    "AC_FDR",
    "AC_KO_supports_pathway",
    "Missing values",
    "Figure significance symbols"
  ),

  Definition = c(
    "AS analysis based on the retained seven samples.",
    "OrthoFinder orthologous gene group identifier.",
    "Five-digit KEGG reference pathway identifier.",
    "KEGG pathway name.",
    "Host species identifier.",
    "Primary or one of three sensitivity configurations.",
    "Metric used to rank orthogroups.",
    "Species support rule used to construct pathways.",
    "Signed negative log10 of historical DE P value; not a Wald statistic.",
    "Historical differential expression log2 fold change.",
    "Number of ranked orthogroups assigned to the pathway.",
    "GSEA enrichment score.",
    "Normalized enrichment score.",
    "Nominal GSEA P value.",
    "BH-adjusted GSEA P value.",
    "Orthogroups contributing to the leading-edge subset.",
    "Number of species supporting an OG-pathway association.",
    "Pathway association supported by AS annotation.",
    "Pathway association supported by QS annotation.",
    "Pathway association supported by AC annotation.",
    "Pathway assignment supported by at least one species.",
    "Pathway assignment supported by at least two species.",
    "Pathway assignment supported by all three species.",
    "Number of configurations with valid enrichment statistics.",
    "Number of configurations with the same NES sign as primary.",
    "Number of configurations with nominal P < 0.05, including FDR significant results.",
    "Number of configurations with FDR < 0.05.",
    "Descriptive analytical consistency category, not an additional statistical test.",
    "Historical gene-level differential expression FDR.",
    "Direct support from AC KO assignment and KEGG KO-pathway mapping.",
    "NA indicates unavailable or untested; not zero.",
    "* nominal P < 0.05 only; ** FDR < 0.05."
  ),

  stringsAsFactors = FALSE
)

# ==================================================
# 7. Assemble supplementary workbook
# ==================================================

sheets <- list(
  Overview = overview,
  Orthogroup_mapping = mapping,
  Excluded_orthogroups = excluded,
  KEGG_coverage = coverage,
  KEGG_pathway_support = support,
  Gene_set_summary = gene_sets,
  Ranked_orthogroups = ranks,
  Primary_GSEA = primary,
  All_configurations = gsea,
  Robustness = robustness,
  Leading_edge = leading,
  AC_core_genes = core,
  Figure4_data = figure4,
  Definitions = definitions
)

wb <- createWorkbook(
  creator = "Supplementary analysis"
)

header_style <- createStyle(
  fontName = "Arial",
  fontSize = 10,
  fontColour = "#FFFFFF",
  fgFill = "#25445C",
  textDecoration = "bold",
  valign = "center",
  wrapText = TRUE
)

body_style <- createStyle(
  fontName = "Arial",
  fontSize = 10,
  valign = "top"
)

scientific_style <- createStyle(
  numFmt = "0.000E+00"
)

decimal_style <- createStyle(
  numFmt = "0.0000"
)

significant_style <- createStyle(
  fontColour = "#17663D",
  bgFill = "#E4F1E8"
)

for (nm in names(sheets)) {

  d <- sheets[[nm]]

  addWorksheet(
    wb, nm,
    gridLines = FALSE
  )

  writeData(
    wb, nm, d,
    headerStyle = header_style,
    withFilter = TRUE,
    keepNA = TRUE,
    na.string = "NA"
  )

  freezePane(
    wb, nm,
    firstRow = TRUE,
    firstCol = TRUE
  )

  setRowHeights(
    wb, nm, rows = 1,
    heights = 30
  )

  if (nrow(d) > 0) {

    addStyle(
      wb, nm, body_style,
      rows = 2:(nrow(d) + 1),
      cols = seq_len(ncol(d)),
      gridExpand = TRUE,
      stack = TRUE
    )
  }

  setColWidths(
    wb, nm,
    cols = seq_len(ncol(d)),
    widths = 18
  )

  for (j in seq_len(ncol(d))) {

    field <- names(d)[j]

    if (grepl(
      "Description|definition|leadingEdge|Pathway_Name|Classification|Exclusion_reason",
      field,
      ignore.case = TRUE
    )) {

      setColWidths(
        wb, nm, cols = j,
        widths = 48
      )
    }

    if (
      is.numeric(d[[j]]) &&
      nrow(d) > 0
    ) {

      if (grepl(
        "PValue|pval|FDR$|_P$|log2err|^padj$",
        field,
        ignore.case = TRUE
      )) {

        addStyle(
          wb, nm, scientific_style,
          rows = 2:(nrow(d) + 1),
          cols = j,
          gridExpand = TRUE,
          stack = TRUE
        )

      } else if (grepl(
        "NES|log2FC|SignedLogP|^ES$",
        field,
        ignore.case = TRUE
      ) && !grepl("_rank$", field)) {

        addStyle(
          wb, nm, decimal_style,
          rows = 2:(nrow(d) + 1),
          cols = j,
          gridExpand = TRUE,
          stack = TRUE
        )
      }

      if (grepl(
        "^FDR$|^Primary_FDR$|^AC_FDR$",
        field
      )) {

        rr <- which(
          !is.na(d[[j]]) &
          d[[j]] < 0.05
        ) + 1

        if (length(rr) > 0) {

          addStyle(
            wb, nm, significant_style,
            rows = rr,
            cols = j,
            gridExpand = TRUE,
            stack = TRUE
          )
        }
      }
    }
  }

  if (nm %in% c("Overview", "Definitions")) {

    setColWidths(wb, nm, cols = 1, widths = 36)
    setColWidths(wb, nm, cols = 2, widths = 95)

    addStyle(
      wb, nm,
      createStyle(
        wrapText = TRUE,
        valign = "top"
      ),
      rows = 2:(nrow(d) + 1),
      cols = 2,
      gridExpand = TRUE,
      stack = TRUE
    )

    setRowHeights(
      wb, nm,
      rows = 2:(nrow(d) + 1),
      heights = 32
    )
  }

  # Also export machine-readable TSV files
  write.table(
    d,
    file.path(outdir, paste0("S10_", nm, ".tsv")),
    sep = "\t",
    quote = TRUE,
    row.names = FALSE,
    na = "NA"
  )
}

outfile <- file.path(
  outdir,
  "Supplementary_Table_S10_KEGG_GSEA.xlsx"
)

saveWorkbook(
  wb, outfile,
  overwrite = TRUE
)

# ==================================================
# 8. Reopen and validate exported workbook
# ==================================================

stopifnot(
  file.exists(outfile),
  identical(
    getSheetNames(outfile),
    names(sheets)
  )
)

validation <- data.frame(
  Sheet = names(sheets),
  Expected_rows = sapply(sheets, nrow),
  Exported_rows = sapply(
    names(sheets),
    function(nm) {
      nrow(read.xlsx(
        outfile, sheet = nm,
        skipEmptyRows = FALSE
      ))
    }
  )
)

stopifnot(
  all(
    validation$Expected_rows ==
    validation$Exported_rows
  )
)

check_primary <- read.xlsx(
  outfile, sheet = "Primary_GSEA"
)

stopifnot(
  identical(
    as.character(check_primary$Pathway_ID),
    as.character(primary$Pathway_ID)
  ),
  isTRUE(all.equal(
    check_primary$NES, primary$NES,
    tolerance = 1e-12
  )),
  isTRUE(all.equal(
    check_primary$FDR, primary$FDR,
    tolerance = 1e-12
  ))
)

cat("\n===== Workbook validation =====\n")
print(validation, row.names = FALSE)

cat("\n===== Primary FDR significant pathways =====\n")

print(
  primary[
    primary$FDR < 0.05,
    c(
      "Species", "Pathway_ID", "Pathway_Name",
      "NES", "pval", "FDR"
    )
  ],
  row.names = FALSE
)

cat("\n===== Robustness classification =====\n")

print(table(
  robustness$Species,
  robustness$Classification
))

cat("\n===== Necroptosis robustness =====\n")

print(
  robustness[
    robustness$Pathway_ID == "04217" &
    robustness$Species %in% c("AS7", "QS"),
    c(
      "Species",
      "Primary_NES",
      "Same_direction_count",
      "Nominal_P005_count",
      "FDR005_count"
    )
  ],
  row.names = FALSE
)

cat("\nWorkbook size:", file.info(outfile)$size, "bytes\n")

cat("\nOutput file:", outfile, "\n")

cat("\nPASS: Complete GSEA supplementary workbook exported\n")

