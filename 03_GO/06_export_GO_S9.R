
library(readxl)

root <- Sys.getenv("ROOT")
audit <- Sys.getenv("AUDIT")
out <- Sys.getenv("OUTDIR")

read_tsv <- function(f) {
  read.delim(
    f,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
}

AS <- read_tsv(file.path(
  out, "AS_GO_standardized.tsv"
))

QS <- read_tsv(file.path(
  out, "QS_GO_standardized.tsv"
))

AC <- read_tsv(file.path(
  out, "AC_GO_standardized.tsv"
))

overview <- read_tsv(file.path(
  out, "Three_species_GO_summary.tsv"
))

fig <- read_tsv(file.path(
  out, "Supplementary_GO_three_species_plot_data.tsv"
))

qs_audit <- read_tsv(file.path(
  out, "QS_GO_nominal_all109.tsv"
))

stopifnot(
  nrow(AS) == 173,
  nrow(QS) == 10851,
  nrow(AC) == 9157,
  nrow(fig) == 22,
  sum(AS$FDR < 0.05) == 0,
  sum(QS$FDR < 0.05) == 6,
  sum(AC$FDR < 0.05) == 5
)

# ==============================================
# 1. 补齐QS GO名称
# ==============================================

QSdir <- file.path(
  root,
  "summary/8_differential_expression/COND1",
  "LC_shini_vs_LC1_shini/GO_Enrichment"
)

qs_terms <- read_excel(file.path(
  QSdir,
  "LC_shini_vs_LC1_shini_GO_enrichment.xlsx"
))

QS$GO_Term <- qs_terms$GO_Term[
  match(QS$GO_ID, qs_terms$GO_ID)
]

# 从原始GO注释文件进一步补齐
qs_ann <- as.data.frame(read_excel(
  file.path(
    root,
    "summary/4_annotation/GO/GO_annotation.xlsx"
  )
))

if (all(c("GO_ID", "GO_Term") %in% names(qs_ann))) {

  idx <- is.na(QS$GO_Term)

  QS$GO_Term[idx] <- qs_ann$GO_Term[
    match(
      QS$GO_ID[idx],
      qs_ann$GO_ID
    )
  ]
}

cat(
  "QS missing GO names:",
  sum(is.na(QS$GO_Term)),
  "\n"
)

# ==============================================
# 2. 注释可靠性标记
# ==============================================

AS$Annotation_flag <- "Not individually assessed"
AC$Annotation_flag <- "Not individually assessed"
QS$Annotation_flag <- "Not individually assessed"

idx <- match(QS$GO_ID, qs_audit$GO_ID)
has_flag <- !is.na(idx)

QS$Annotation_flag[has_flag] <-
  qs_audit$Annotation_flag[idx[has_flag]]

QS$Annotation_flag[
  QS$FDR < 0.05
] <- "Questionable host-specific annotation"

# ==============================================
# 3. 标记绘图条目
# ==============================================

prepare <- function(d, sp) {

  d$Included_in_figure <-
    d$GO_ID %in%
    fig$GO_ID[fig$Species == sp]

  d$Included_in_main_figure <-
    sp == "AC" & d$FDR < 0.05

  d$GeneRatio <- d$S / d$TS
  d$RichFactor <- d$S / d$B
  d$FDR_significant <- d$FDR < 0.05

  d[order(d$P), ]
}

AS <- prepare(AS, "AS")
QS <- prepare(QS, "QS")
AC <- prepare(AC, "AC")

# ==============================================
# 4. 提取绘图贡献基因
# ==============================================

ASgene <- as.data.frame(read_excel(
  file.path(
    root,
    "Summary-AS/8_differential_expression/COND1",
    "AS1_vs_AS2/GO_Enrichment",
    "AS1_vs_AS2_GO_enrichment_gene.xlsx"
  )
))

QSgene <- as.data.frame(read_excel(
  file.path(
    QSdir,
    "LC_shini_vs_LC1_shini_GO_enrichment_gene.xlsx"
  )
))

ACgene <- as.data.frame(read_excel(
  file.path(
    root,
    "Reanalysis_result/Reanalysis_result",
    "3.DiffExpression/RC_VS_RC1/1_GO_Enrichment",
    "RC_VS_RC1.GO_Enrichment_gene.xlsx"
  )
))

extract_genes <- function(
  d, sp, id, name, fc, annotation
) {

  d <- d[
    d$GO_ID %in%
    fig$GO_ID[fig$Species == sp],
  ]

  get_optional <- function(col) {
    if (col %in% names(d)) {
      return(d[[col]])
    }
    rep(NA_character_, nrow(d))
  }

  z <- data.frame(
    Species = sp,
    GO_ID = d$GO_ID,
    GO_Term = d$GO_Term,
    Gene_ID = d[[id]],
    Gene_Name = get_optional(name),
    Annotation = get_optional(annotation),
    log2FC = as.numeric(d[[fc]])
  )

  z$Direction <- ifelse(
    z$log2FC > 0, "Up", "Down"
  )

  z <- z[!duplicated(
    z[, c("Species", "GO_ID", "Gene_ID")]
  ), ]

  z
}

genes <- rbind(
  extract_genes(
    ASgene, "AS",
    "Gene_ID", "Name",
    "log2FC", "Annotation"
  ),
  extract_genes(
    QSgene, "QS",
    "Gene_ID", "Name",
    "log2FC", "Annotation"
  ),
  extract_genes(
    ACgene, "AC",
    "gene_id", "gene_name",
    "log2(fc)", "Description"
  )
)

stopifnot(nrow(genes) == sum(fig$S))

# ==============================================
# 5. 汇总说明
# ==============================================

overview$Reported_GO_rows <- c(
  173, 10851, 9157
)[match(
  overview$Species,
  c("AS", "QS", "AC")
)]

overview$Interpretation <- c(
  AS = paste(
    "No GO term passed full BH correction.",
    "Only hit terms are listed;",
    "BH correction includes all 10397 tested terms."
  ),
  QS = paste(
    "Six terms passed BH correction,",
    "but their host-specific annotations",
    "require caution."
  ),
  AC = paste(
    "Five GO terms passed full BH correction.",
    "All contributing DEGs were downregulated."
  )
)[as.character(overview$Species)]

notes <- data.frame(
  Field = c(
    "P", "FDR", "S", "TS", "B", "TB",
    "GeneRatio", "RichFactor",
    "AS reporting",
    "QS annotation",
    "Figure selection",
    "Missing GO names"
  ),
  Definition = c(
    "One-sided hypergeometric enrichment P value",
    "BH correction across all testable GO terms",
    "Number of DEGs assigned to the GO term",
    "Total number of GO-annotated DEGs",
    "Number of background features assigned to the term",
    "Total number of GO-annotated background features",
    "S / TS",
    "S / B",
    "173 hit terms reported; 10397 terms included in BH correction",
    "Questionable annotations retained without changing statistics",
    "Selected representative terms for exploratory visualization",
    "NA indicates a term name unavailable in the matched source annotation"
  )
)

# ==============================================
# 6. 导出补充表
# ==============================================

sheets <- list(
  Overview = overview,
  AS_GO = AS,
  QS_GO = QS,
  AC_GO = AC,
  Figure_GO = fig,
  GO_Genes = genes,
  Definitions = notes
)

for (nm in names(sheets)) {

  write.table(
    sheets[[nm]],
    file.path(out, paste0("S9_", nm, ".tsv")),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    na = ""
  )
}

xlsx <- file.path(
  out,
  "Supplementary_Table_S9_GO_enrichment.xlsx"
)

if (requireNamespace("openxlsx", quietly = TRUE)) {

  wb <- openxlsx::createWorkbook()

  header <- openxlsx::createStyle(
    fontColour = "#FFFFFF",
    fgFill = "#24476A",
    textDecoration = "bold",
    valign = "center"
  )

  for (nm in names(sheets)) {

    openxlsx::addWorksheet(wb, nm)

    openxlsx::writeData(
      wb, nm, sheets[[nm]],
      headerStyle = header,
      withFilter = TRUE
    )

    openxlsx::freezePane(
      wb, nm, firstRow = TRUE
    )

    openxlsx::setColWidths(
      wb, nm,
      cols = seq_len(ncol(sheets[[nm]])),
      widths = 18
    )

    longcols <- which(
      names(sheets[[nm]]) %in%
      c(
        "GO_Term", "Annotation",
        "Interpretation", "Definition",
        "Gene_IDs", "Annotation_flag"
      )
    )

    if (length(longcols)) {
      openxlsx::setColWidths(
        wb, nm,
        cols = longcols,
        widths = 55
      )
    }
  }

  openxlsx::saveWorkbook(
    wb, xlsx, overwrite = TRUE
  )

} else if (
  requireNamespace("writexl", quietly = TRUE)
) {

  writexl::write_xlsx(sheets, xlsx)

} else {

  cat(
    "Excel export package unavailable.",
    "All TSV tables have been saved.\n"
  )
}

cat("\n===== Supplementary Table S9 =====\n")

print(overview, row.names = FALSE)

cat("\nFigure GO terms:", nrow(fig), "\n")
cat("GO-gene associations:", nrow(genes), "\n")

cat("\nPASS: Supplementary tables prepared\n")

