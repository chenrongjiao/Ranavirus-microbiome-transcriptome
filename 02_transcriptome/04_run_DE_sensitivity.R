
suppressPackageStartupMessages({
  library(data.table)
  library(edgeR)
  library(DESeq2)
  library(ggplot2)
  library(openxlsx)
})

set.seed(20261221)

out <- "00_Revision_Audit/DE_Final_Historical_Sensitivity_20261221"

inputdir <- "RNAseq_DEG_reanalysis_package_v2/input"

histdir <- paste0(
  "00_Revision_Audit/",
  "Stage03B_DESeq2_Concordance_20261206_233847/Tables"
)

files <- c(
  AS7 = "AS7_Salmon_estimated_counts.csv",
  QS = "QS6_Salmon_estimated_counts.csv",
  AC = "AC7_integer_gene_counts.csv"
)

host_map <- c(AS7 = "AS", QS = "QS", AC = "AC")

expected_rows <- c(AS7 = 56546, QS = 64352, AC = 10176)

expected_deg <- c(AS7 = 112, QS = 174, AC = 83)

expected_neg <- c(AS7 = 4, QS = 3, AC = 3)

expected_pos <- c(AS7 = 3, QS = 3, AC = 4)

meta <- fread(file.path(inputdir, "sample_metadata.csv"))

all_summary <- list()
all_overlap <- list()
all_qc <- list()
all_tracking <- list()
all_direction <- list()

is_deg <- function(fc, fdr) {
  is.finite(fc) & is.finite(fdr) &
    abs(fc) >= 1 & fdr < 0.05
}

make_result <- function(ids, fc, p, fdr, method) {
  data.table(
    Gene_ID = ids,
    Method = method,
    log2FC = fc,
    PValue = p,
    FDR = fdr,
    DEG = is_deg(fc, fdr)
  )
}

summarise_result <- function(x, sp) {
  data.table(
    Species = sp,
    Method = unique(x$Method),
    Input_features = nrow(x),
    Valid_P = sum(is.finite(x$PValue)),
    Valid_FDR = sum(is.finite(x$FDR)),
    DEG = sum(x$DEG),
    Up = sum(x$DEG & x$log2FC > 0),
    Down = sum(x$DEG & x$log2FC < 0)
  )
}

compare_results <- function(a, b, sp) {

  z <- merge(
    a[, .(Gene_ID, FC_A = log2FC,
          DEG_A = DEG, FDR_A = FDR)],
    b[, .(Gene_ID, FC_B = log2FC,
          DEG_B = DEG, FDR_B = FDR)],
    by = "Gene_ID"
  )

  valid_fc <- is.finite(z$FC_A) & is.finite(z$FC_B)

  valid_test <- valid_fc &
    is.finite(z$FDR_A) & is.finite(z$FDR_B)

  both <- z$DEG_A & z$DEG_B

  same <- both & sign(z$FC_A) == sign(z$FC_B)

  n_a <- sum(a$DEG)
  n_b <- sum(b$DEG)
  n_shared <- sum(both)
  n_union <- n_a + n_b - n_shared

  data.table(
    Species = sp,
    Method_A = unique(a$Method),
    Method_B = unique(b$Method),
    Shared_IDs = nrow(z),
    Comparable_log2FC = sum(valid_fc),
    Comparable_FDR = sum(valid_test),
    DEG_A_total = n_a,
    DEG_B_total = n_b,
    DEG_A_comparable = sum(z$DEG_A & valid_test),
    DEG_B_comparable = sum(z$DEG_B & valid_test),
    Shared_DEG = n_shared,
    Shared_same_direction = sum(same),
    Shared_opposite_direction = n_shared - sum(same),
    Recovery_percent = if (n_a > 0)
      100 * n_shared / n_a else NA_real_,
    Jaccard = if (n_union > 0)
      n_shared / n_union else NA_real_,
    Pearson_r = if (sum(valid_fc) > 2)
      cor(z$FC_A[valid_fc], z$FC_B[valid_fc],
          method = "pearson") else NA_real_,
    Spearman_rho = if (sum(valid_fc) > 2)
      cor(z$FC_A[valid_fc], z$FC_B[valid_fc],
          method = "spearman") else NA_real_
  )
}

for (sp in names(files)) {

  cat("\n====================================\n")
  cat("Processing:", sp, "\n")
  cat("====================================\n")

  x <- fread(file.path(inputdir, files[[sp]]))

  stopifnot(
    nrow(x) == expected_rows[[sp]],
    names(x)[1] == "gene_id",
    !anyDuplicated(x$gene_id)
  )

  ids <- x$gene_id

  counts <- as.matrix(x[, -1, with = FALSE])

  rownames(counts) <- ids

  stopifnot(
    all(is.finite(counts)),
    all(counts >= 0)
  )

  # Match samples by name, not column order

  m <- meta[host == host_map[[sp]]]

  stopifnot(
    !anyDuplicated(m$analysis_sample_id),
    setequal(m$analysis_sample_id, colnames(counts))
  )

  m <- m[match(colnames(counts), analysis_sample_id)]

  stopifnot(
    identical(m$analysis_sample_id, colnames(counts))
  )

  group <- factor(
    m$condition,
    levels = c("MCP_negative", "MCP_positive")
  )

  stopifnot(
    !anyNA(group),
    sum(group == "MCP_negative") == expected_neg[[sp]],
    sum(group == "MCP_positive") == expected_pos[[sp]]
  )

  print(table(group))

  # Load and validate historical results

  h <- fread(file.path(
    histdir,
    paste0(sp, "_Historical_all_statistics.tsv")
  ))

  stopifnot(
    !anyDuplicated(h$Gene_ID),
    setequal(h$Gene_ID, ids)
  )

  historical <- make_result(
    h$Gene_ID,
    h$Historical_log2FC,
    h$Historical_PValue,
    h$Historical_FDR,
    "Historical"
  )

  stopifnot(
    sum(historical$DEG) == expected_deg[[sp]]
  )

  # Shared low-expression filtering

  design <- model.matrix(~ group)

  y0 <- DGEList(counts = counts, group = group)

  keep <- filterByExpr(y0, design = design)

  # Exclude rows becoming entirely zero after rounding
  # so all three methods use the same input features

  keep <- keep & rowSums(round(counts)) > 0

  stopifnot(sum(keep) > 0)

  filtered <- counts[keep, , drop = FALSE]

  rounded <- round(filtered)

  storage.mode(rounded) <- "integer"

  cat("Original features:", nrow(counts), "\n")
  cat("Retained features:", nrow(filtered), "\n")

  all_qc[[sp]] <- data.table(
    Species = sp,
    Input_file = file.path(inputdir, files[[sp]]),
    Input_MD5 = unname(tools::md5sum(
      file.path(inputdir, files[[sp]])
    )),
    Input_features = nrow(counts),
    Retained_features = nrow(filtered),
    Removed_features = sum(!keep),
    Negative_n = sum(group == "MCP_negative"),
    Positive_n = sum(group == "MCP_positive"),
    Fractional_input_cells =
      sum(abs(counts - round(counts)) > 1e-8),
    Fractional_retained_cells =
      sum(abs(filtered - round(filtered)) > 1e-8)
  )

  fwrite(
    data.table(Gene_ID = ids, Retained = keep),
    file.path(out, "QC", paste0(sp, "_filter_status.tsv")),
    sep = "\t"
  )

  fwrite(
    data.table(
      Sample = colnames(counts),
      MCP_status = as.character(group),
      Original_library_size = colSums(counts),
      Filtered_library_size = colSums(filtered)
    ),
    file.path(out, "QC", paste0(sp, "_sample_QC.tsv")),
    sep = "\t"
  )

  # ============================
  # 1. edgeR exact test
  # ============================

  cat("Running edgeR exact test...\n")

  y <- DGEList(counts = filtered, group = group)

  y <- calcNormFactors(y, method = "TMM")

  y <- estimateDisp(y, design, robust = TRUE)

  et <- exactTest(
    y,
    pair = c("MCP_negative", "MCP_positive")
  )

  et_tab <- et$table

  exact <- make_result(
    rownames(et_tab),
    et_tab$logFC,
    et_tab$PValue,
    p.adjust(et_tab$PValue, method = "BH"),
    "edgeR_exact"
  )

  # ============================
  # 2. edgeR quasi-likelihood
  # ============================

  cat("Running edgeR QL test...\n")

  fit <- glmQLFit(y, design, robust = TRUE)

  qlf <- glmQLFTest(fit, coef = 2)

  ql_tab <- qlf$table

  ql <- make_result(
    rownames(ql_tab),
    ql_tab$logFC,
    ql_tab$PValue,
    p.adjust(ql_tab$PValue, method = "BH"),
    "edgeR_QL"
  )

  # ============================
  # 3. DESeq2 Wald test
  # ============================

  cat("Running DESeq2...\n")

  coldata <- data.frame(
    condition = group,
    row.names = colnames(rounded)
  )

  dds <- DESeqDataSetFromMatrix(
    countData = rounded,
    colData = coldata,
    design = ~ condition
  )

  dds <- DESeq(
    dds,
    test = "Wald",
    minReplicatesForReplace = Inf,
    quiet = TRUE
  )

  dr <- results(
    dds,
    contrast = c(
      "condition",
      "MCP_positive",
      "MCP_negative"
    ),
    alpha = 0.05,
    independentFiltering = FALSE
  )

  deseq <- make_result(
    rownames(dr),
    dr$log2FoldChange,
    dr$pvalue,
    dr$padj,
    "DESeq2"
  )

  deseq[, BaseMean := dr$baseMean]
  deseq[, LFC_SE := dr$lfcSE]
  deseq[, Wald_stat := dr$stat]

  # ============================
  # 4. Save complete results
  # ============================

  result_list <- list(
    Historical = historical,
    edgeR_exact = exact,
    edgeR_QL = ql,
    DESeq2 = deseq
  )

  for (method in names(result_list)) {

    r <- result_list[[method]]

    fwrite(
      r,
      file.path(
        out, "Tables",
        paste0(sp, "_", method, "_all.tsv")
      ),
      sep = "\t"
    )

    fwrite(
      r[DEG == TRUE][order(FDR)],
      file.path(
        out, "Tables",
        paste0(sp, "_", method, "_DEG.tsv")
      ),
      sep = "\t"
    )
  }

  all_summary[[sp]] <- rbindlist(
    lapply(result_list, summarise_result, sp = sp)
  )

  pairs <- combn(names(result_list), 2, simplify = FALSE)

  all_overlap[[sp]] <- rbindlist(
    lapply(pairs, function(p) {
      compare_results(
        result_list[[p[1]]],
        result_list[[p[2]]],
        sp
      )
    })
  )

  # Track each historical DEG

  track <- historical[DEG == TRUE, .(
    Gene_ID,
    Historical_log2FC = log2FC,
    Historical_FDR = FDR
  )]

  for (method in c("edgeR_exact", "edgeR_QL", "DESeq2")) {

    rr <- result_list[[method]][, .(
      Gene_ID, log2FC, PValue, FDR, DEG
    )]

    setnames(
      rr,
      names(rr)[-1],
      paste0(method, "_", names(rr)[-1])
    )

    track <- merge(
      track, rr,
      by = "Gene_ID",
      all.x = TRUE
    )
  }

  track[, Species := sp]

  track[, Retained_after_filter :=
          Gene_ID %in% rownames(filtered)]

  all_tracking[[sp]] <- track

  all_direction[[sp]] <- rbindlist(
    lapply(c("edgeR_exact", "edgeR_QL", "DESeq2"),
           function(method) {

      z <- merge(
        historical[DEG == TRUE,
                   .(Gene_ID, Historical_FC = log2FC)],
        result_list[[method]][,
                   .(Gene_ID, New_FC = log2FC)],
        by = "Gene_ID"
      )

      z <- z[is.finite(Historical_FC) &
             is.finite(New_FC)]

      data.table(
        Species = sp,
        Method = method,
        Historical_DEG_total = sum(historical$DEG),
        Comparable_historical_DEG = nrow(z),
        Same_direction = sum(
          sign(z$Historical_FC) == sign(z$New_FC)
        ),
        Opposite_direction = sum(
          sign(z$Historical_FC) * sign(z$New_FC) < 0
        ),
        Zero_new_FC = sum(z$New_FC == 0)
      )
    })
  )

  # Historical vs DESeq2 effect-size plot

  plotdata <- merge(
    historical[, .(
      Gene_ID,
      Historical_log2FC = log2FC,
      Historical_DEG = DEG
    )],
    deseq[, .(
      Gene_ID,
      DESeq2_log2FC = log2FC,
      DESeq2_DEG = DEG
    )],
    by = "Gene_ID"
  )

  plotdata <- plotdata[
    is.finite(Historical_log2FC) &
    is.finite(DESeq2_log2FC)
  ]

  plotdata[, Category := fifelse(
    Historical_DEG & DESeq2_DEG, "Both",
    fifelse(
      Historical_DEG, "Historical only",
      fifelse(DESeq2_DEG, "DESeq2 only", "Neither")
    )
  )]

  plotdata[, Category := factor(
    Category,
    levels = c(
      "Neither", "Historical only",
      "DESeq2 only", "Both"
    )
  )]

  setorder(plotdata, Category)

  p <- ggplot(
    plotdata,
    aes(Historical_log2FC, DESeq2_log2FC)
  ) +
    geom_abline(
      slope = 1, intercept = 0,
      linetype = "dashed", colour = "grey40"
    ) +
    geom_point(
      aes(colour = Category),
      size = 0.65, alpha = 0.6
    ) +
    scale_colour_manual(values = c(
      "Neither" = "#BDBDBD",
      "Historical only" = "#0072B2",
      "DESeq2 only" = "#E69F00",
      "Both" = "#009E73"
    )) +
    coord_equal() +
    labs(
      title = sp,
      subtitle = sprintf(
        "Pearson r = %.3f; n = %d",
        cor(
          plotdata$Historical_log2FC,
          plotdata$DESeq2_log2FC
        ),
        nrow(plotdata)
      ),
      x = "Historical log2 fold change",
      y = "DESeq2 log2 fold change",
      colour = NULL
    ) +
    theme_classic(base_size = 12) +
    theme(legend.position = "bottom")

  ggsave(
    file.path(
      out, "Figures",
      paste0(sp, "_Historical_vs_DESeq2.pdf")
    ),
    p, width = 6, height = 6
  )

  ggsave(
    file.path(
      out, "Figures",
      paste0(sp, "_Historical_vs_DESeq2.png")
    ),
    p, width = 6, height = 6, dpi = 300
  )

  fwrite(
    plotdata,
    file.path(
      out, "Tables",
      paste0(sp, "_Historical_vs_DESeq2_plotdata.tsv")
    ),
    sep = "\t"
  )

  saveRDS(
    list(
      edgeR = y,
      QL_fit = fit,
      DESeq2 = dds,
      group = group,
      filter = keep
    ),
    file.path(out, "QC", paste0(sp, "_models.rds"))
  )

  print(all_summary[[sp]])

  print(all_overlap[[sp]])

  cat("Completed:", sp, "\n")
}

# ============================
# 5. Final summary
# ============================

summary_table <- rbindlist(all_summary)

overlap_table <- rbindlist(all_overlap)

qc_table <- rbindlist(all_qc)

tracking_table <- rbindlist(
  all_tracking,
  fill = TRUE
)

direction_table <- rbindlist(all_direction)

fwrite(
  summary_table,
  file.path(out, "Tables", "DEG_summary.tsv"),
  sep = "\t"
)

fwrite(
  overlap_table,
  file.path(out, "Tables", "Method_concordance.tsv"),
  sep = "\t"
)

fwrite(
  qc_table,
  file.path(out, "QC", "Input_and_filter_QC.tsv"),
  sep = "\t"
)

fwrite(
  tracking_table,
  file.path(out, "Tables", "Historical_DEG_tracking.tsv"),
  sep = "\t"
)

fwrite(
  direction_table,
  file.path(out, "Tables", "Direction_concordance.tsv"),
  sep = "\t"
)

write.xlsx(
  list(
    DEG_summary = as.data.frame(summary_table),
    Method_concordance = as.data.frame(overlap_table),
    Direction_concordance = as.data.frame(direction_table),
    Historical_DEG_tracking = as.data.frame(tracking_table),
    Input_and_filter_QC = as.data.frame(qc_table)
  ),
  file.path(out, "Tables", "DE_sensitivity_summary.xlsx"),
  overwrite = TRUE
)

capture.output(
  sessionInfo(),
  file = file.path(out, "Logs", "sessionInfo.txt")
)

cat("\n===== FINAL DEG SUMMARY =====\n")
print(summary_table)

cat("\n===== HISTORICAL vs NEW METHODS =====\n")
print(overlap_table[Method_A == "Historical"])

cat("\n===== DIRECTION CONCORDANCE =====\n")
print(direction_table)

cat("\n===== ALL ANALYSES COMPLETED =====\n")

