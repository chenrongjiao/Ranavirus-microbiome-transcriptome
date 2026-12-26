
library(readxl)

ROOT <- Sys.getenv("ROOT", unset = getwd())

DEG <- read_excel(file.path(ROOT,
"summary/8_differential_expression/COND1/LC_shini_vs_LC1_shini/LC_shini_vs_LC1_shini_diff_exp.xlsx"))

GO <- read_excel(file.path(ROOT,
"summary/8_differential_expression/COND1/LC_shini_vs_LC1_shini/GO_Enrichment/LC_shini_vs_LC1_shini_GO_enrichment.xlsx"))

GO_gene <- read_excel(file.path(ROOT,
"summary/8_differential_expression/COND1/LC_shini_vs_LC1_shini/GO_Enrichment/LC_shini_vs_LC1_shini_GO_enrichment_gene.xlsx"))

ANN <- read_excel(file.path(ROOT,
"summary/4_annotation/gene_annotation.xlsx"))

GO_ANN <- read_excel(file.path(ROOT,
"summary/4_annotation/GO/GO_annotation.xlsx"))

clean <- function(x) {
  x <- trimws(as.character(x))
  x[is.na(x) | x %in% c("", "-", "NA", "NaN")] <- NA
  x
}

cat("\n===== 1. DEG统计 =====\n")

DEG$Gene_ID <- clean(DEG$Gene_ID)

sig <- tolower(clean(DEG$significant)) == "yes" &
       !is.na(DEG$FDR) &
       DEG$FDR < 0.05 &
       abs(DEG$log2FC) >= 1

DEG_input <- unique(DEG$Gene_ID[sig])
DEG_input <- DEG_input[!is.na(DEG_input)]

cat("全部基因:", length(unique(DEG$Gene_ID)), "\n")
cat("FDR<0.05且|log2FC|>=1:", length(DEG_input), "\n")

cat("\n===== 2. 重建GO注释映射 =====\n")

parse_go <- function(ids, genes) {

  result <- list()

  for (i in seq_along(ids)) {

    s <- clean(ids[i])

    if (is.na(s)) next

    terms <- unlist(strsplit(s, ";", fixed=TRUE))

    terms <- sub("\\(.*$", "", terms)

    terms <- terms[grepl("^GO:[0-9]{7}$", terms)]

    if (length(terms) > 0) {

      result[[length(result)+1]] <-
        data.frame(gene=genes[i], go=terms)

    }
  }

  do.call(rbind, result)
}

ANN$Gene_ID <- clean(ANN$Gene_ID)

map1 <- parse_go(ANN$GO_Term, ANN$Gene_ID)

map1 <- unique(map1)

GO_ANN$Query <- clean(GO_ANN$Query)
GO_ANN$GO_ID <- clean(GO_ANN$GO_ID)

map2 <- unique(data.frame(
  gene=GO_ANN$Query,
  go=GO_ANN$GO_ID
))

map2 <- map2[
  !is.na(map2$gene) &
  !is.na(map2$go) &
  grepl("^GO:[0-9]{7}$", map2$go),
]

BG <- unique(map1$gene)

cat("gene_annotation背景:", length(BG), "\n")
cat("GO_annotation Query:", length(unique(map2$gene)), "\n")
cat("gene_annotation GO映射:", nrow(map1), "\n")
cat("GO_annotation GO映射:", nrow(map2), "\n")

pair1 <- unique(paste(map1$gene, map1$go, sep="|"))
pair2 <- unique(paste(map2$gene, map2$go, sep="|"))

cat("两种注释共同映射:", length(intersect(pair1,pair2)), "\n")
cat("gene_annotation独有映射:", length(setdiff(pair1,pair2)), "\n")
cat("GO_annotation独有映射:", length(setdiff(pair2,pair1)), "\n")

map2 <- map2[map2$gene %in% BG, ]

if (length(setdiff(pair1, pair2)) > 0 ||
    length(setdiff(pair2, pair1)) > 0) {

  cat("\nSTOP: 两种GO注释映射不完全一致，暂不确定最终统计结果。\n")

  quit(save="no", status=0)
}

cat("\n===== 3. 核实输入基因 =====\n")

INPUT <- intersect(DEG_input, BG)

GO_gene_ids <- unique(clean(GO_gene$Gene_ID))
GO_gene_ids <- GO_gene_ids[!is.na(GO_gene_ids)]

cat("重建输入基因:", length(INPUT), "\n")
cat("公司GO_gene唯一基因:", length(GO_gene_ids), "\n")
cat("两者完全一致:", setequal(INPUT, GO_gene_ids), "\n")

cat("公司GO表TS:", unique(GO$`TS gene number`), "\n")
cat("公司GO表TB:", unique(GO$`TB gene number`), "\n")

if (!setequal(INPUT, GO_gene_ids) ||
    length(INPUT) != unique(GO$`TS gene number`)[1] ||
    length(BG) != unique(GO$`TB gene number`)[1]) {

  cat("\nSTOP: 输入基因或背景数量与公司结果不一致。\n")

  quit(save="no", status=0)
}

cat("\n===== 4. 完整GO超几何检验 =====\n")

N <- length(BG)
n <- length(INPUT)

go_list <- split(map1$gene, map1$go)

RES <- do.call(rbind, lapply(names(go_list), function(id) {

  genes <- unique(go_list[[id]])

  K <- length(genes)
  k <- sum(genes %in% INPUT)

  data.frame(
    GO_ID=id,
    S=k,
    TS=n,
    B=K,
    TB=N,
    P=phyper(k-1, K, N-K, n, lower.tail=FALSE)
  )
}))

RES$FDR <- p.adjust(RES$P, method="BH")

cat("完整可检验GO条目:", nrow(RES), "\n")
cat("原始P<0.05:", sum(RES$P<0.05), "\n")
cat("BH FDR<0.05:", sum(RES$FDR<0.05), "\n")

cat("\n===== 5. 与公司GO结果比较 =====\n")

GO$GO_ID <- clean(GO$GO_ID)

M <- merge(
  GO,
  RES,
  by="GO_ID",
  suffixes=c("_company","_rebuild")
)

cat("公司GO条目:", nrow(GO), "\n")
cat("成功匹配:", nrow(M), "\n")

cat("P值最大差异:",
    max(abs(M$pvalue-M$P), na.rm=TRUE), "\n")

cat("S数量不一致:",
    sum(M$`S gene number` != M$S), "\n")

cat("B数量不一致:",
    sum(M$`B gene number` != M$B), "\n")

cat("\n===== 6. BH显著GO条目 =====\n")

print(
  RES[RES$FDR<0.05,][order(RES$FDR[RES$FDR<0.05]),]
)

write.table(
  RES,
  file=file.path(ROOT,"00_Revision_Audit/QS_GO_Final_Audit/QS_GO_reconstructed.tsv"),
  sep="\t",
  quote=FALSE,
  row.names=FALSE
)

write.table(
  M,
  file=file.path(ROOT,"00_Revision_Audit/QS_GO_Final_Audit/QS_GO_company_comparison.tsv"),
  sep="\t",
  quote=FALSE,
  row.names=FALSE
)

cat("\nPASS: QS GO重建完成\n")

