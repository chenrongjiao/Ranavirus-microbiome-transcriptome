library(readxl)

root <- Sys.getenv("ROOT", unset = getwd())
out <- file.path(root, "00_Revision_Audit/GO_Supplementary_Final")

gofile <- file.path(
  root,
  "00_Revision_Audit/QS_GO_Final_Audit/QS_GO_reconstructed.tsv"
)

genefile <- file.path(
  root,
  "summary/8_differential_expression/COND1",
  "LC_shini_vs_LC1_shini/GO_Enrichment",
  "LC_shini_vs_LC1_shini_GO_enrichment_gene.xlsx"
)

termfile <- file.path(
  dirname(genefile),
  "LC_shini_vs_LC1_shini_GO_enrichment.xlsx"
)

stopifnot(
  file.exists(gofile),
  file.exists(genefile),
  file.exists(termfile)
)

go <- read.delim(
  gofile,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

genes <- read_excel(genefile)
terms <- read_excel(termfile)

cat("\n===== 1. 文件结构 =====\n")
print(colnames(go))
print(colnames(genes))

stopifnot(
  all(c("GO_ID", "S", "P", "FDR") %in% names(go)),
  all(c("GO_ID", "Gene_ID", "log2FC") %in% names(genes)),
  all(c("GO_ID", "GO_Term") %in% names(terms))
)

# 核对最终统计结果
cat("\n===== 2. QS最终GO统计 =====\n")
cat("完整GO条目:", nrow(go), "\n")
cat("P<0.05:", sum(go$P < 0.05, na.rm=TRUE), "\n")
cat("FDR<0.05:", sum(go$FDR < 0.05, na.rm=TRUE), "\n")

stopifnot(
  nrow(go) == 10851,
  sum(go$P < 0.05, na.rm=TRUE) == 109,
  sum(go$FDR < 0.05, na.rm=TRUE) == 6
)

# 已识别的可疑注释基因
suspect <- c(
  "TRINITY_DN26179_c0_g1",
  "TRINITY_DN18246_c0_g1",
  "TRINITY_DN3966_c0_g1",
  "TRINITY_DN3966_c0_g2",
  "TRINITY_DN47766_c0_g1",
  "TRINITY_DN48058_c0_g1"
)

# 提取109个名义富集条目
cand <- go[!is.na(go$P) & go$P < 0.05, ]

cand$GO_Term <- terms$GO_Term[
  match(cand$GO_ID, terms$GO_ID)
]

cand$GeneRatio <- cand$S / 49
cand$FDR_significant <- cand$FDR < 0.05

cand$Up <- 0L
cand$Down <- 0L
cand$Suspect_count <- 0L
cand$Suspect_fraction <- 0
cand$Gene_IDs <- ""
cand$Expression_direction <- ""
cand$Annotation_flag <- ""

for (i in seq_len(nrow(cand))) {

  g <- genes[genes$GO_ID == cand$GO_ID[i], ]
  g <- g[!duplicated(g$Gene_ID), ]

  stopifnot(nrow(g) == cand$S[i])
  stopifnot(all(is.finite(g$log2FC)))

  cand$Up[i] <- sum(g$log2FC > 0)
  cand$Down[i] <- sum(g$log2FC < 0)

  cand$Suspect_count[i] <- sum(
    g$Gene_ID %in% suspect
  )

  cand$Suspect_fraction[i] <-
    cand$Suspect_count[i] / nrow(g)

  cand$Gene_IDs[i] <- paste(
    g$Gene_ID, collapse = ";"
  )

  cand$Expression_direction[i] <-
    if (all(g$log2FC > 0)) {
      "Up"
    } else if (all(g$log2FC < 0)) {
      "Down"
    } else {
      "Mixed"
    }
}

# 标记植物相关功能名称
plant_pattern <- paste(
  "seed",
  "abscisic",
  "germination",
  "chloroplast",
  "photosynthesis",
  "plant",
  "thylakoid",
  "stomatal",
  "water deprivation",
  sep = "|"
)

cand$Plant_related <- grepl(
  plant_pattern,
  cand$GO_Term,
  ignore.case = TRUE
)

cand$Root_term <- cand$GO_ID %in% c(
  "GO:0003674",
  "GO:0005575",
  "GO:0008150"
)

cand$Annotation_flag <- ifelse(
  cand$Plant_related,
  "Plant-related or questionable term",
  ifelse(
    cand$Suspect_count > 0,
    "Contains questionable Unigene",
    ifelse(
      cand$Root_term,
      "GO root term",
      "Candidate"
    )
  )
)

cand <- cand[order(cand$P), ]

# 保存全部109个条目，不删除统计结果
write.table(
  cand,
  file.path(out, "QS_GO_nominal_all109.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# 初步筛选用于绘图的候选条目
plotcand <- cand[
  !cand$Plant_related &
  !cand$Root_term &
  cand$Suspect_count == 0 &
  cand$S >= 2,
]

write.table(
  plotcand,
  file.path(out, "QS_GO_plot_candidates.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

cat("\n===== 3. QS六个FDR显著条目 =====\n")

showcols <- c(
  "GO_ID", "GO_Term", "S", "P", "FDR",
  "Up", "Down", "Suspect_count",
  "Annotation_flag"
)

print(
  cand[cand$FDR_significant, showcols],
  row.names = FALSE
)

cat("\n===== 4. QS补充图候选条目 =====\n")
cat("候选条目数:", nrow(plotcand), "\n")

print(
  plotcand[, showcols],
  row.names = FALSE
)

cat("\n===== 5. 候选条目的贡献基因 =====\n")

detail <- genes[
  genes$GO_ID %in% plotcand$GO_ID,
]

detailcols <- intersect(
  c(
    "GO_ID", "GO_Term", "Gene_ID",
    "Name", "Annotation", "log2FC",
    "regulation"
  ),
  names(detail)
)

print(
  as.data.frame(detail[, detailcols]),
  row.names = FALSE
)

write.table(
  detail,
  file.path(out, "QS_GO_plot_candidate_genes.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

cat("\nPASS: QS补充图候选条目提取完成\n")
