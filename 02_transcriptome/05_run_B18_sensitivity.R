
suppressPackageStartupMessages({
  library(data.table)
  library(tximport)
  library(edgeR)
  library(DESeq2)
  library(ggplot2)
  library(openxlsx)
  library(jsonlite)
})

set.seed(20261221)

out <- "00_Revision_Audit/B18_Final_Sensitivity_20261221"

roots <- c(
  AS7ref = "AS8_salmon112_quant",
  AS8ref = "AS8_AS8ref_final_quant"
)

expected_features <- c(
  AS7ref = 56546,
  AS8ref = 89562
)

samples <- c(
  "AS_C_1", "AS_C_2", "AS_C_3", "AS_C_4",
  "AS_I_1", "AS_I_2", "AS_I_3", "AS_I_4"
)

group <- factor(
  c(rep("MCP_negative", 4),
    rep("MCP_positive", 4)),
  levels = c("MCP_negative", "MCP_positive")
)

names(group) <- samples

b18 <- "AS_I_1"

subsets <- list(
  Exclude_B18 = setdiff(samples, b18),
  Include_B18 = samples
)

all_qc <- list()
all_summary <- list()
all_compare <- list()
all_pca <- list()
all_pca_variance <- list()
all_cor <- list()
all_filter <- list()

make_result <- function(ids, fc, p, fdr) {

  data.table(
    Gene_ID = ids,
    log2FC = fc,
    PValue = p,
    FDR = fdr,
    DEG = is.finite(fc) &
          is.finite(fdr) &
          abs(fc) >= 1 &
          fdr < 0.05
  )
}

run_de <- function(counts, grp) {

  grp <- factor(
    grp,
    levels = c("MCP_negative", "MCP_positive")
  )

  design <- model.matrix(~ grp)

  # edgeR

  y <- DGEList(counts = counts, group = grp)

  y <- calcNormFactors(y, method = "TMM")

  y <- estimateDisp(y, design, robust = TRUE)

  et <- exactTest(
    y,
    pair = c("MCP_negative", "MCP_positive")
  )$table

  exact <- make_result(
    rownames(et),
    et$logFC,
    et$PValue,
    p.adjust(et$PValue, "BH")
  )

  fit <- glmQLFit(y, design, robust = TRUE)

  ql <- glmQLFTest(fit, coef = 2)$table

  ql_result <- make_result(
    rownames(ql),
    ql$logFC,
    ql$PValue,
    p.adjust(ql$PValue, "BH")
  )

  # DESeq2

  rounded <- round(counts)

  storage.mode(rounded) <- "integer"

  dds <- DESeqDataSetFromMatrix(
    countData = rounded,
    colData = data.frame(
      condition = grp,
      row.names = colnames(counts)
    ),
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
    independentFiltering = FALSE,
    alpha = 0.05
  )

  deseq <- make_result(
    rownames(dr),
    dr$log2FoldChange,
    dr$pvalue,
    dr$padj
  )

  deseq[, Wald_stat := dr$stat]
  deseq[, BaseMean := dr$baseMean]
  deseq[, LFC_SE := dr$lfcSE]

  list(
    edgeR_exact = exact,
    edgeR_QL = ql_result,
    DESeq2 = deseq
  )
}

compare_de <- function(a, b, ref, method) {

  z <- merge(
    a[, .(
      Gene_ID,
      FC_exclude = log2FC,
      FDR_exclude = FDR,
      DEG_exclude = DEG
    )],
    b[, .(
      Gene_ID,
      FC_include = log2FC,
      FDR_include = FDR,
      DEG_include = DEG
    )],
    by = "Gene_ID"
  )

  valid <- is.finite(z$FC_exclude) &
           is.finite(z$FC_include)

  valid_fdr <- valid &
               is.finite(z$FDR_exclude) &
               is.finite(z$FDR_include)

  both <- z$DEG_exclude & z$DEG_include

  union_n <- sum(
    z$DEG_exclude | z$DEG_include
  )

  same <- sign(z$FC_exclude) ==
          sign(z$FC_include)

  n_exclude <- sum(z$DEG_exclude)

  n_include <- sum(z$DEG_include)

  historical_like <- valid & z$DEG_exclude

  summary <- data.table(
    Reference = ref,
    Method = method,
    Comparable_log2FC = sum(valid),
    Comparable_FDR = sum(valid_fdr),
    DEG_exclude = n_exclude,
    DEG_include = n_include,
    Shared_DEG = sum(both),
    Shared_same_direction = sum(both & same),
    Shared_opposite_direction = sum(both & !same),
    Exclude_only = sum(
      z$DEG_exclude & !z$DEG_include
    ),
    Include_only = sum(
      !z$DEG_exclude & z$DEG_include
    ),
    Recovery_percent = if (n_exclude > 0)
      100 * sum(both) / n_exclude else NA_real_,
    Jaccard = if (union_n > 0)
      sum(both) / union_n else NA_real_,
    Pearson_r = if (sum(valid) > 2)
      cor(z$FC_exclude[valid],
          z$FC_include[valid]) else NA_real_,
    Spearman_rho = if (sum(valid) > 2)
      cor(z$FC_exclude[valid],
          z$FC_include[valid],
          method = "spearman") else NA_real_,
    Comparable_exclude_DEG = sum(historical_like),
    Exclude_DEG_same_direction = sum(
      historical_like & same
    )
  )

  fwrite(
    z,
    file.path(
      out, "Tables",
      paste0(ref, "_", method, "_B18_tracking.tsv")
    ),
    sep = "\t"
  )

  list(summary = summary, tracking = z)
}

for (ref in names(roots)) {

  cat("\n====================================\n")
  cat("Reference:", ref, "\n")
  cat("====================================\n")

  root <- roots[[ref]]

  files <- setNames(
    file.path(root, samples, "quant.sf"),
    samples
  )

  stopifnot(all(file.exists(files)))

  qc <- list()
  ids_list <- list()
  commands <- list()

  # 1. Validate Salmon reference and parameters

  for (s in samples) {

    p <- file.path(root, s)

    cmd <- fromJSON(
      file.path(p, "cmd_info.json")
    )

    info <- fromJSON(
      file.path(p, "aux_info/meta_info.json")
    )

    q <- fread(files[[s]])

    stopifnot(
      nrow(q) == expected_features[[ref]],
      !anyDuplicated(q$Name),
      all(is.finite(q$NumReads)),
      all(q$NumReads >= 0)
    )

    ids_list[[s]] <- sort(q$Name)

    # Remove sample-specific paths from command record

    cmd$mates1 <- NULL
    cmd$mates2 <- NULL
    cmd$output <- NULL

    commands[[s]] <- cmd[sort(names(cmd))]

    stopifnot(
      !is.null(info$index_seq_hash),
      nzchar(info$index_seq_hash)
    )

    qc[[s]] <- data.table(
      Reference = ref,
      Sample = s,
      MCP_status = as.character(group[s]),
      Features = nrow(q),
      Salmon_version = info$salmon_version,
      Index = cmd$index,
      Index_hash = info$index_seq_hash,
      Processed_fragments = info$num_processed,
      Mapped_fragments = info$num_mapped,
      Mapping_rate = info$percent_mapped
    )
  }

  qc <- rbindlist(qc)

  stopifnot(
    uniqueN(qc$Index_hash) == 1,
    uniqueN(qc$Index) == 1,
    uniqueN(qc$Salmon_version) == 1,
    all(vapply(
      ids_list,
      function(x) identical(x, ids_list[[1]]),
      logical(1)
    )),
    all(vapply(
      commands,
      function(x) identical(x, commands[[1]]),
      logical(1)
    ))
  )

  cat("PASS: Reference and command consistency\n")

  all_qc[[ref]] <- qc

  print(qc[, .(Sample, Mapping_rate)])

  # 2. Import all eight samples together
  # Reference targets are representative Unigenes

  txi <- tximport(
    files,
    type = "salmon",
    txOut = TRUE,
    countsFromAbundance = "lengthScaledTPM"
  )

  counts8 <- txi$counts

  stopifnot(
    nrow(counts8) == expected_features[[ref]],
    identical(colnames(counts8), samples),
    all(is.finite(counts8)),
    all(counts8 >= 0)
  )

  fwrite(
    data.table(
      Gene_ID = rownames(counts8),
      as.data.table(counts8)
    ),
    file.path(
      out, "Tables",
      paste0(ref, "_8samples_counts.tsv")
    ),
    sep = "\t"
  )

  saveRDS(
    txi,
    file.path(
      out, "QC",
      paste0(ref, "_tximport.rds")
    )
  )

  # 3. Fixed filtering set within each reference
  # Require features to pass in both sample subsets

  keep_list <- lapply(subsets, function(ss) {

    cc <- counts8[, ss, drop = FALSE]

    yy <- DGEList(
      counts = cc,
      group = group[ss]
    )

    filterByExpr(
      yy,
      group = group[ss]
    ) & rowSums(round(cc)) > 0
  })

  keep <- Reduce("&", keep_list)

  stopifnot(sum(keep) > 0)

  counts <- counts8[keep, , drop = FALSE]

  all_filter[[ref]] <- data.table(
    Reference = ref,
    Original_features = nrow(counts8),
    Pass_exclude = sum(
      keep_list[["Exclude_B18"]]
    ),
    Pass_include = sum(
      keep_list[["Include_B18"]]
    ),
    Common_retained = sum(keep)
  )

  fwrite(
    data.table(
      Gene_ID = rownames(counts8),
      Pass_exclude = keep_list[["Exclude_B18"]],
      Pass_include = keep_list[["Include_B18"]],
      Common_retained = keep
    ),
    file.path(
      out, "QC",
      paste0(ref, "_filter_status.tsv")
    ),
    sep = "\t"
  )

  cat("Common retained features:",
      nrow(counts), "\n")

  # 4. PCA and Pearson correlation
  # Use log2(TPM + 1), same features in both subsets

  log_expr <- log2(
    txi$abundance[keep, , drop = FALSE] + 1
  )

  cm <- cor(log_expr, method = "pearson")

  fwrite(
    data.table(
      Sample = rownames(cm),
      as.data.table(cm)
    ),
    file.path(
      out, "Tables",
      paste0(ref, "_Pearson_matrix.tsv")
    ),
    sep = "\t"
  )

  other <- setdiff(samples, b18)

  all_cor[[ref]] <- data.table(
    Reference = ref,
    B18_vs_others_mean = mean(cm[b18, other]),
    B18_vs_others_min = min(cm[b18, other]),
    B18_vs_others_max = max(cm[b18, other]),
    Other_pairs_mean = mean(
      cm[other, other][upper.tri(cm[other, other])]
    ),
    Other_pairs_min = min(
      cm[other, other][upper.tri(cm[other, other])]
    )
  )

  pdf(
    file.path(
      out, "Figures",
      paste0(ref, "_Pearson_heatmap.pdf")
    ),
    width = 7,
    height = 7
  )

  heatmap(
    cm,
    symm = TRUE,
    scale = "none",
    margins = c(8, 8),
    col = colorRampPalette(
      c("#2166AC", "white", "#B2182B")
    )(100),
    breaks = seq(-1, 1, length.out = 101),
    main = paste(ref, "sample Pearson correlation")
  )

  dev.off()

  ref_results <- list()

  for (subset_name in names(subsets)) {

    ss <- subsets[[subset_name]]

    cat("\nRunning:", ref, subset_name, "\n")

    cc <- counts[, ss, drop = FALSE]

    grp <- group[ss]

    key <- paste(ref, subset_name, sep = "_")

    # PCA

    pca <- prcomp(
      t(log_expr[, ss, drop = FALSE]),
      center = TRUE,
      scale. = FALSE
    )

    ve <- 100 * pca$sdev^2 /
      sum(pca$sdev^2)

    pd <- data.table(
      Reference = ref,
      Subset = subset_name,
      Sample = ss,
      MCP_status = as.character(grp),
      PC1 = pca$x[, 1],
      PC2 = pca$x[, 2],
      B18 = ss == b18
    )

    all_pca[[key]] <- pd

    all_pca_variance[[key]] <- data.table(
      Reference = ref,
      Subset = subset_name,
      PC1_percent = ve[1],
      PC2_percent = ve[2]
    )

    p <- ggplot(
      pd,
      aes(
        PC1, PC2,
        colour = MCP_status,
        shape = MCP_status
      )
    ) +
      geom_point(size = 3.5) +
      geom_text(
        aes(label = Sample),
        vjust = -0.9,
        size = 3,
        show.legend = FALSE
      ) +
      scale_colour_manual(values = c(
        MCP_negative = "#0072B2",
        MCP_positive = "#E69F00"
      )) +
      scale_shape_manual(values = c(
        MCP_negative = 16,
        MCP_positive = 17
      )) +
      labs(
        title = paste(ref, subset_name),
        x = sprintf("PC1 (%.1f%%)", ve[1]),
        y = sprintf("PC2 (%.1f%%)", ve[2]),
        colour = NULL,
        shape = NULL
      ) +
      theme_classic(base_size = 12) +
      theme(legend.position = "bottom") +
      scale_x_continuous(
        expand = expansion(mult = 0.15)
      ) +
      scale_y_continuous(
        expand = expansion(mult = 0.15)
      )

    ggsave(
      file.path(
        out, "Figures",
        paste0(key, "_PCA.pdf")
      ),
      p, width = 6, height = 5.5
    )

    ggsave(
      file.path(
        out, "Figures",
        paste0(key, "_PCA.png")
      ),
      p, width = 6, height = 5.5,
      dpi = 300
    )

    # Differential expression

    rr <- run_de(cc, grp)

    ref_results[[subset_name]] <- rr

    for (method in names(rr)) {

      r <- rr[[method]]

      all_summary[[
        paste(key, method, sep = "_")
      ]] <- data.table(
        Reference = ref,
        Subset = subset_name,
        Method = method,
        Sample_n = length(ss),
        MCP_negative = sum(
          grp == "MCP_negative"
        ),
        MCP_positive = sum(
          grp == "MCP_positive"
        ),
        Input_features = nrow(r),
        Valid_P = sum(is.finite(r$PValue)),
        Valid_FDR = sum(is.finite(r$FDR)),
        DEG = sum(r$DEG),
        Up = sum(r$DEG & r$log2FC > 0),
        Down = sum(r$DEG & r$log2FC < 0)
      )

      fwrite(
        r,
        file.path(
          out, "Tables",
          paste0(key, "_", method, "_all.tsv")
        ),
        sep = "\t"
      )

      fwrite(
        r[DEG == TRUE][order(FDR)],
        file.path(
          out, "Tables",
          paste0(key, "_", method, "_DEG.tsv")
        ),
        sep = "\t"
      )
    }
  }

  # 5. Compare inclusion versus exclusion

  for (method in c(
    "edgeR_exact", "edgeR_QL", "DESeq2"
  )) {

    comp <- compare_de(
      ref_results[["Exclude_B18"]][[method]],
      ref_results[["Include_B18"]][[method]],
      ref,
      method
    )

    all_compare[[
      paste(ref, method, sep = "_")
    ]] <- comp$summary

    z <- comp$tracking[
      is.finite(FC_exclude) &
      is.finite(FC_include)
    ]

    z[, Category := fifelse(
      DEG_exclude & DEG_include, "Both",
      fifelse(
        DEG_exclude, "Exclude only",
        fifelse(
          DEG_include, "Include only", "Neither"
        )
      )
    )]

    z[, Category := factor(
      Category,
      levels = c(
        "Neither", "Exclude only",
        "Include only", "Both"
      )
    )]

    setorder(z, Category)

    p <- ggplot(
      z,
      aes(FC_exclude, FC_include)
    ) +
      geom_abline(
        slope = 1,
        intercept = 0,
        linetype = "dashed"
      ) +
      geom_point(
        aes(colour = Category),
        size = 0.6,
        alpha = 0.6
      ) +
      scale_colour_manual(values = c(
        "Neither" = "#BDBDBD",
        "Exclude only" = "#0072B2",
        "Include only" = "#E69F00",
        "Both" = "#009E73"
      )) +
      coord_equal() +
      labs(
        title = paste(ref, method),
        subtitle = sprintf(
          "Pearson r = %.3f",
          comp$summary$Pearson_r
        ),
        x = "log2FC excluding B18",
        y = "log2FC including B18",
        colour = NULL
      ) +
      theme_classic(base_size = 12) +
      theme(legend.position = "bottom")

    ggsave(
      file.path(
        out, "Figures",
        paste0(
          ref, "_", method,
          "_B18_log2FC.pdf"
        )
      ),
      p, width = 6, height = 6
    )
  }

  cat("Completed reference:", ref, "\n")
}

# 6. Export final summaries

qc_table <- rbindlist(all_qc)

deg_table <- rbindlist(all_summary)

compare_table <- rbindlist(all_compare)

filter_table <- rbindlist(all_filter)

pca_table <- rbindlist(all_pca)

variance_table <- rbindlist(all_pca_variance)

cor_table <- rbindlist(all_cor)

tables <- list(
  Mapping_QC = qc_table,
  Filter_summary = filter_table,
  DEG_summary = deg_table,
  B18_concordance = compare_table,
  Pearson_summary = cor_table,
  PCA_coordinates = pca_table,
  PCA_variance = variance_table
)

for (nm in names(tables)) {

  fwrite(
    tables[[nm]],
    file.path(
      out, "Tables",
      paste0(nm, ".tsv")
    ),
    sep = "\t"
  )
}

write.xlsx(
  lapply(tables, as.data.frame),
  file.path(
    out, "Tables",
    "B18_sensitivity_summary.xlsx"
  ),
  overwrite = TRUE
)

capture.output(
  sessionInfo(),
  file = file.path(
    out, "Logs", "sessionInfo.txt"
  )
)

cat("\n===== MAPPING QC =====\n")

print(qc_table[, .(
  Reference, Sample, Mapping_rate
)])

cat("\n===== FILTER SUMMARY =====\n")
print(filter_table)

cat("\n===== PEARSON SUMMARY =====\n")
print(cor_table)

cat("\n===== PCA VARIANCE =====\n")
print(variance_table)

cat("\n===== DEG SUMMARY =====\n")
print(deg_table)

cat("\n===== B18 CONCORDANCE =====\n")
print(compare_table)

cat("\n===== ALL B18 ANALYSES COMPLETED =====\n")

