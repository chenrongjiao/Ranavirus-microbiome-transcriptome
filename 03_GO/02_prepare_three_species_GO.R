
root <- Sys.getenv("ROOT")
audit <- Sys.getenv("AUDIT")
out <- Sys.getenv("OUTDIR")

files <- c(
  AS = file.path(
    root,
    "AS7_GO_diagnostic_v2_comparison.tsv"
  ),
  QS = file.path(
    audit,
    "QS_GO_Final_Audit",
    "QS_GO_reconstructed.tsv"
  ),
  AC = file.path(
    audit,
    "AC_GO_Final_Reconstruction",
    "AC_GO_all_9157.tsv"
  )
)

stopifnot(all(file.exists(files)))

expected <- data.frame(
  Species = c("AS", "QS", "AC"),
  TB = c(12885, 13171, 8975),
  TS = c(40, 49, 68),
  Tested = c(10397, 10851, 9157),
  Hit = c(173, 200, 426),
  Nominal = c(92, 109, 186),
  Significant = c(0, 6, 5)
)

getcol <- function(d, aliases, required = TRUE) {

  hit <- intersect(aliases, names(d))

  if (!length(hit)) {

    if (required) {
      stop(
        "缺少字段: ",
        paste(aliases, collapse = " / ")
      )
    }

    return(rep(NA, nrow(d)))
  }

  d[[hit[1]]]
}

all_results <- list()
stats <- list()

for (sp in names(files)) {

  cat("\n============================\n")
  cat("物种:", sp, "\n")
  cat("============================\n")

  d <- read.delim(
    files[[sp]],
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  print(names(d))

  e <- expected[expected$Species == sp, ]

  # 统一列名
  z <- data.frame(
    Species = sp,

    GO_ID = getcol(d, c("GO_ID", "GO.ID")),

    GO_Term = getcol(
      d,
      c("GO_Term", "GO_Term.x",
        "GO_Term.company", "GO_Term_company"),
      required = FALSE
    ),

    S = as.numeric(getcol(
      d,
      c("S", "S_gene_number", "S gene number",
        "S_company", "S_rebuilt")
    )),

    TS = as.numeric(getcol(
      d,
      c("TS", "TS_gene_number", "TS gene number")
    )),

    B = as.numeric(getcol(
      d,
      c("B", "B_gene_number", "B gene number",
        "B_company", "B_rebuilt")
    )),

    TB = as.numeric(getcol(
      d,
      c("TB", "TB_gene_number", "TB gene number")
    ))
  )

  stopifnot(
    !anyDuplicated(z$GO_ID),
    all(z$TS == e$TS),
    all(z$TB == e$TB),
    all(z$S >= 0),
    all(z$S <= z$TS),
    all(z$S <= z$B),
    all(z$B <= z$TB)
  )

  # 根据已经核查的计数恢复原始P值
  z$P <- phyper(
    z$S - 1,
    z$B,
    z$TB - z$B,
    z$TS,
    lower.tail = FALSE
  )

  if (sp == "AS") {

    stopifnot(
      nrow(z) == 173,
      all(z$S > 0)
    )

    # 其余未命中条目的P值均为1
    z$FDR <- p.adjust(
      z$P,
      method = "BH",
      n = 10397
    )

  } else {

    stopifnot(nrow(z) == e$Tested)

    z$FDR <- p.adjust(
      z$P,
      method = "BH"
    )
  }

  z$GeneRatio <- z$S / z$TS
  z$RichFactor <- z$S / z$B
  z$FDR_significant <- z$FDR < 0.05

  z <- z[order(z$P), ]

  # 确保结果与此前核查一致
  stopifnot(
    sum(z$S > 0) == e$Hit,
    sum(z$P < 0.05) == e$Nominal,
    sum(z$FDR < 0.05) == e$Significant
  )

  cand <- z[z$P < 0.05, ]

  write.table(
    z,
    file.path(
      out,
      paste0(sp, "_GO_standardized.tsv")
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )

  write.table(
    cand,
    file.path(
      out,
      paste0(sp, "_GO_nominal_all.tsv")
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )

  cat("背景基因:", unique(z$TB), "\n")
  cat("输入基因:", unique(z$TS), "\n")
  cat("完整检验数量:", e$Tested, "\n")
  cat("命中GO条目:", sum(z$S > 0), "\n")
  cat("原始P<0.05:", nrow(cand), "\n")
  cat("FDR<0.05:", sum(z$FDR < 0.05), "\n")

  cat("\n前20个候选条目:\n")

  print(
    head(
      cand[, c(
        "GO_ID", "GO_Term",
        "S", "P", "FDR"
      )],
      20
    ),
    row.names = FALSE
  )

  all_results[[sp]] <- cand

  stats[[sp]] <- data.frame(
    Species = sp,
    Background = e$TB,
    Input = e$TS,
    Tested = e$Tested,
    Hit = e$Hit,
    Nominal = nrow(cand),
    Significant = sum(z$FDR < 0.05)
  )
}

summary <- do.call(rbind, stats)

cat("\n===== 三物种最终GO统计 =====\n")
print(summary, row.names = FALSE)

write.table(
  summary,
  file.path(out, "Three_species_GO_summary.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  do.call(rbind, all_results),
  file.path(out, "Three_species_GO_nominal_all.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

cat("\nPASS: 三个物种GO绘图数据统一完成\n")

