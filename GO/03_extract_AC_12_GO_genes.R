suppressPackageStartupMessages(library(readxl))

root <- Sys.getenv("ROOT", unset = getwd())
f <- file.path(root, "Reanalysis_result/Reanalysis_result/3.DiffExpression/RC_VS_RC1/1_GO_Enrichment/RC_VS_RC1.GO_Enrichment_gene.xlsx")

out <- file.path(root, "00_Revision_Audit/AC_GO_Final_Reconstruction")

if (!file.exists(f)) {
    stop("找不到原始GO贡献基因文件，请检查路径")
}

dir.create(out, recursive=TRUE, showWarnings=FALSE)

df <- read_excel(f, sheet="Sheet1")

stopifnot(all(c("GO_ID", "gene_id") %in% names(df)))

cat("原始数据维度:", nrow(df), "行 ×", ncol(df), "列\n")

target_GO <- c(
  "GO:0004222",
  "GO:0016175",
  "GO:0042554",
  "GO:0006508",
  "GO:0043020"
)

sub <- df[df$GO_ID %in% target_GO, ]

genes <- sort(unique(as.character(sub$gene_id)))
genes <- genes[!is.na(genes) & genes != ""]

cat("\n===== 1. 唯一贡献基因统计 =====\n")
cat("涉及基因总数:", length(genes), "\n")

cat("\n===== 2. 每个GO条目的基因数 =====\n")

for (g in target_GO) {
    z <- unique(sub$gene_id[sub$GO_ID == g])
    z <- z[!is.na(z)]
    cat(g, ":", length(z), "genes\n")
}

keep <- c(
  "gene_id",
  "gene_name",
  "Description",
  "KO_ENTRY",
  "EC",
  "GO",
  "KEGG",
  "log2(fc)",
  "pval",
  "qval",
  "regulation",
  "significant",
  "RC_I_1","RC_I_2","RC_I_3","RC_I_4",
  "RC_C_1","RC_C_2","RC_C_3"
)

keep <- intersect(keep, names(df))

gene_table <- df[
  match(genes, as.character(df$gene_id)),
  keep,
  drop=FALSE
]

gene_table <- as.data.frame(gene_table)

cat("\n===== 3. 基因注释表 =====\n")
print(gene_table, row.names=FALSE)

write.table(
  gene_table,
  file=file.path(out, "AC_12_GO_genes_annotation.tsv"),
  sep="\t",
  quote=FALSE,
  row.names=FALSE,
  na=""
)

map_keep <- c(
  "GO_ID","GO_Term","GO_Category",
  "P.value","Q.value",
  "gene_id","gene_name","Description",
  "KO_ENTRY","log2(fc)","pval","qval",
  "regulation","significant"
)

map_keep <- intersect(map_keep, names(sub))

go_gene_map <- unique(
  as.data.frame(sub[, map_keep, drop=FALSE])
)

write.table(
  go_gene_map,
  file=file.path(out, "AC_GO_gene_GO_mapping.tsv"),
  sep="\t",
  quote=FALSE,
  row.names=FALSE,
  na=""
)

cat("\n===== 4. 输出核查 =====\n")
cat("唯一基因数:", nrow(gene_table), "\n")
cat("GO-基因对应关系数:", nrow(go_gene_map), "\n")
cat("基因注释文件是否存在:",
    file.exists(file.path(out, "AC_12_GO_genes_annotation.tsv")), "\n")
cat("GO对应关系文件是否存在:",
    file.exists(file.path(out, "AC_GO_gene_GO_mapping.tsv")), "\n")

cat("\nPASS: AC GO贡献基因提取完成\n")
