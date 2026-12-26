
suppressPackageStartupMessages({
    library(tximport)
})

ROOT <- Sys.getenv("ROOT", unset = getwd())

QROOT <- file.path(ROOT, "AS8_salmon112_quant")

OUTDIR <- file.path(ROOT, "AS7_requant_tximport")

dir.create(OUTDIR, showWarnings=FALSE, recursive=TRUE)

# 原AS7七个样本，不包含新增B18
samples <- c(
    "AS_C_1",
    "AS_C_2",
    "AS_C_3",
    "AS_C_4",
    "AS_I_2",
    "AS_I_3",
    "AS_I_4"
)

files <- file.path(
    QROOT,
    samples,
    "quant.sf"
)

names(files) <- samples

cat("===== 1. 检查定量文件 =====\n")

if (!all(file.exists(files))) {
    stop("存在缺失的quant.sf文件")
}

print(files)

# 检查参考Gene_ID一致性
cat("\n===== 2. 检查Gene_ID =====\n")

first <- read.delim(
    files[1],
    check.names=FALSE
)

required <- c(
    "Name",
    "Length",
    "EffectiveLength",
    "TPM",
    "NumReads"
)

if (!all(required %in% colnames(first))) {
    stop("quant.sf列名不符合要求")
}

ref_ids <- first$Name

for (s in samples) {

    x <- read.delim(
        files[s],
        check.names=FALSE
    )

    if (!identical(x$Name, ref_ids)) {
        stop(paste("Gene_ID不一致:", s))
    }

    if (anyNA(x) ||
        any(!is.finite(x$NumReads)) ||
        any(x$NumReads < 0)) {
        stop(paste("定量文件存在异常:", s))
    }

    cat("PASS:", s, "\n")
}

# 导入Salmon结果
cat("\n===== 3. tximport导入 =====\n")

txi <- tximport(
    files,
    type="salmon",
    txOut=TRUE,
    countsFromAbundance="lengthScaledTPM"
)

# 检查矩阵
cat("\n===== 4. 矩阵检查 =====\n")

print(dim(txi$counts))
print(colnames(txi$counts))

stopifnot(
    nrow(txi$counts) == 56546,
    ncol(txi$counts) == 7
)

# 保存矩阵
write.table(
    data.frame(
        Gene_ID=rownames(txi$counts),
        txi$counts,
        check.names=FALSE
    ),
    file.path(OUTDIR, "AS7_lengthScaledTPM_counts.tsv"),
    sep="\t",
    quote=FALSE,
    row.names=FALSE
)

write.table(
    data.frame(
        Gene_ID=rownames(txi$abundance),
        txi$abundance,
        check.names=FALSE
    ),
    file.path(OUTDIR, "AS7_abundance.tsv"),
    sep="\t",
    quote=FALSE,
    row.names=FALSE
)

write.table(
    data.frame(
        Gene_ID=rownames(txi$length),
        txi$length,
        check.names=FALSE
    ),
    file.path(OUTDIR, "AS7_length.tsv"),
    sep="\t",
    quote=FALSE,
    row.names=FALSE
)

# 保存元数据
metadata <- data.frame(
    Sample=samples,
    Group=c(
        rep("MCP_negative", 4),
        rep("MCP_positive", 3)
    )
)

write.table(
    metadata,
    file.path(OUTDIR, "AS7_metadata.tsv"),
    sep="\t",
    quote=FALSE,
    row.names=FALSE
)

saveRDS(
    txi,
    file.path(OUTDIR, "AS7_tximport.rds")
)

cat("\n===== 最终结果 =====\n")

cat("基因数量:", nrow(txi$counts), "\n")
cat("样本数量:", ncol(txi$counts), "\n")
cat("导入方式: lengthScaledTPM\n")
cat("PASS: AS7表达矩阵构建完成\n")

