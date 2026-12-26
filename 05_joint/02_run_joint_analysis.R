
suppressPackageStartupMessages({
    library(ggplot2)
    library(openxlsx)
})

options(stringsAsFactors = FALSE)

BASE <- "00_Revision_Audit"

# Require an explicit output directory to avoid overwriting frozen results.
OUT <- Sys.getenv("JOINT_OUT")
if (!nzchar(OUT)) stop("Set JOINT_OUT to a new output directory.")

read_tsv <- function(f) {
    stopifnot(file.exists(f))

    read.delim(
        f,
        header = TRUE,
        sep = "\t",
        quote = "\"",
        comment.char = "",
        check.names = FALSE,
        colClasses = "character"
    )
}

save_tsv <- function(x, f) {
    write.table(
        x,
        file.path(OUT, f),
        sep = "\t",
        quote = FALSE,
        row.names = FALSE,
        na = "NA"
    )
}

to_numeric <- function(x) {
    suppressWarnings(as.numeric(x))
}

# ==================================================
# 1. Input files
# ==================================================

MAP <- file.path(
    BASE,
    "Orthology_Final_Historical_Mapping",
    "Final_candidate_single_copy_OG_mapping.tsv"
)

LE <- file.path(
    BASE,
    "GSEA_Final_Historical_Analysis",
    "Results_v1",
    "GSEA_all_leading_edge.tsv"
)

EXPR <- file.path(
    BASE,
    "Stage01C_20261206_205730",
    "Extracted_matrices"
)

# Require the final-genus PCoA output; do not silently fall back to old coordinates.
PCOA_DIR <- Sys.getenv("JOINT_PCOA_DIR")
if (!nzchar(PCOA_DIR)) stop("Set JOINT_PCOA_DIR to the final-genus PCoA output.")
stopifnot(file.exists(file.path(PCOA_DIR, "Genus_input_checksum.tsv")))

PCOA <- file.path(
    PCOA_DIR,
    "Integration_PCoA_Historical20.tsv"
)

VAR <- file.path(
    PCOA_DIR,
    "Genus_PCoA_variance_explained.tsv"
)

expr_files <- c(
    AS = file.path(
        EXPR, "AS_Source_TPM_candidate.tsv"
    ),
    QS = file.path(
        EXPR, "QS_Source_TPM_candidate.tsv"
    ),
    AC = file.path(
        EXPR, "AC_Source_FPKM.tsv"
    )
)

gene_columns <- c(
    AS = "AS7_gene_ID",
    QS = "QS_gene_ID",
    AC = "AC_gene_ID"
)

gsea_species <- c(
    AS = "AS7",
    QS = "QS",
    AC = "AC"
)

abundance_type <- c(
    AS = "TPM",
    QS = "TPM",
    AC = "FPKM"
)

expected_n <- c(
    AS = 7,
    QS = 6,
    AC = 7
)

expected_features <- c(
    AS = 56546,
    QS = 64352,
    AC = 10176
)

hosts <- c("AS", "QS", "AC")

# ==================================================
# 2. Fixed pathway panel
# ==================================================

panel <- data.frame(
    Pathway_ID = c(
        "00564",
        "04142",
        "00380",
        "04217",
        "04110",
        "03030",
        "04620",
        "04621",
        "04622",
        "04623",
        "04010",
        "04916"
    ),
    Pathway = c(
        "Glycerophospholipid metabolism",
        "Lysosome",
        "Tryptophan metabolism",
        "Necroptosis",
        "Cell cycle",
        "DNA replication",
        "Toll-like receptor signalling",
        "NOD-like receptor signalling",
        "RIG-I-like receptor signalling",
        "Cytosolic DNA-sensing pathway",
        "MAPK signalling",
        "Melanogenesis"
    )
)

save_tsv(
    panel,
    "Input/Selected_12_KEGG_pathways.tsv"
)

# ==================================================
# 3. Validate orthogroup mapping
# ==================================================

cat("\n========== ORTHOGROUP MAPPING ==========\n")

og <- read_tsv(MAP)

stopifnot(
    all(c(
        "Orthogroup",
        "AS7_gene_ID",
        "QS_gene_ID",
        "AC_gene_ID",
        "Final_include"
    ) %in% names(og))
)

og <- og[
    toupper(og$Final_include) == "TRUE",
    ,
    drop = FALSE
]

stopifnot(
    nrow(og) == 2392,
    !anyDuplicated(og$Orthogroup)
)

for (host in hosts) {

    ids <- og[[gene_columns[[host]]]]

    stopifnot(
        !anyNA(ids),
        all(nzchar(ids)),
        !anyDuplicated(ids)
    )
}

cat("Retained orthogroups:", nrow(og), "\n")

# ==================================================
# 4. Validate primary leading-edge genes
# ==================================================

cat("\n========== PRIMARY LEADING EDGE ==========\n")

le <- read_tsv(LE)

stopifnot(
    all(c(
        "Species",
        "Configuration",
        "Pathway_ID",
        "Orthogroup"
    ) %in% names(le))
)

le <- le[
    le$Configuration == "Primary" &
    le$Species %in% unname(gsea_species) &
    le$Pathway_ID %in% panel$Pathway_ID,
    ,
    drop = FALSE
]

stopifnot(
    nrow(le) > 0,
    all(le$Orthogroup %in% og$Orthogroup),
    !anyDuplicated(
        le[, c(
            "Species",
            "Pathway_ID",
            "Orthogroup"
        )]
    )
)

print(
    table(le$Species, le$Pathway_ID)
)

save_tsv(
    le,
    "Input/Primary_selected_leading_edge.tsv"
)

# ==================================================
# 5. Validate matched individuals
# ==================================================

cat("\n========== MATCHED SAMPLES ==========\n")

pcoa <- read_tsv(PCOA)
variance <- read_tsv(VAR)

stopifnot(
    all(c(
        "Sample_ID",
        "Host",
        "MCP_status",
        "RNA_expression_ID",
        "PCoA1",
        "PCoA2"
    ) %in% names(pcoa)),
    nrow(pcoa) == 20,
    !anyDuplicated(pcoa$Sample_ID),
    !anyDuplicated(pcoa$RNA_expression_ID),
    all(pcoa$Historical20 == "YES"),
    all(pcoa$MCP_status %in% c(
        "MCP-positive",
        "MCP-negative"
    ))
)

pcoa$PCoA1 <- to_numeric(pcoa$PCoA1)
pcoa$PCoA2 <- to_numeric(pcoa$PCoA2)

stopifnot(
    all(is.finite(pcoa$PCoA1)),
    all(is.finite(pcoa$PCoA2))
)

for (host in hosts) {
    stopifnot(
        sum(pcoa$Host == host) ==
        expected_n[[host]]
    )
}

print(
    table(pcoa$Host, pcoa$MCP_status)
)

print(variance)

save_tsv(
    pcoa,
    "Input/Matched_samples_20.tsv"
)

save_tsv(
    variance,
    "Input/PCoA_variance_explained.tsv"
)

# ==================================================
# 6. Calculate pathway expression scores
# ==================================================

cat("\n========== PATHWAY EXPRESSION SCORES ==========\n")

scores_list <- list()
gene_qc_list <- list()
pathway_qc_list <- list()
expression_qc_list <- list()

for (host in hosts) {

    cat("\nHOST:", host, "\n")

    md <- pcoa[
        pcoa$Host == host,
        ,
        drop = FALSE
    ]

    d <- read_tsv(expr_files[[host]])

    stopifnot(
        names(d)[1] == "Gene_ID",
        !anyDuplicated(d$Gene_ID),
        !anyDuplicated(names(d)),
        nrow(d) == expected_features[[host]],
        setequal(
            names(d)[-1],
            md$RNA_expression_ID
        )
    )

    x <- as.matrix(
        d[, md$RNA_expression_ID, drop = FALSE]
    )

    storage.mode(x) <- "double"
    rownames(x) <- d$Gene_ID

    stopifnot(
        all(is.finite(x)),
        all(x >= 0)
    )

    idx <- match(
        og[[gene_columns[[host]]]],
        rownames(x)
    )

    stopifnot(!anyNA(idx))

    x <- x[idx, , drop = FALSE]
    rownames(x) <- og$Orthogroup

    # log2 abundance transformation
    log_x <- log2(x + 1)

    # Gene-wise standardisation
    mu <- rowMeans(log_x)
    sd_x <- apply(log_x, 1, sd)

    valid <- is.finite(sd_x) & sd_x > 0

    z <- sweep(
        log_x[valid, , drop = FALSE],
        1,
        mu[valid],
        "-"
    )

    z <- sweep(
        z,
        1,
        sd_x[valid],
        "/"
    )

    stopifnot(
        all(is.finite(z)),
        max(abs(rowMeans(z))) < 1e-8
    )

    expression_qc_list[[host]] <- data.frame(
        Host = host,
        Abundance_type = abundance_type[[host]],
        Original_features = nrow(d),
        Matched_samples = nrow(md),
        Mapped_orthogroups = nrow(x),
        Nonconstant_orthogroups = sum(valid),
        Zero_variance_orthogroups = sum(!valid)
    )

    save_tsv(
        data.frame(
            Orthogroup = rownames(z),
            z,
            check.names = FALSE
        ),
        paste0(
            "Pathway_Scores/",
            host,
            "_orthogroup_Z_scores.tsv"
        )
    )

    for (i in seq_len(nrow(panel))) {

        pid <- panel$Pathway_ID[i]
        pname <- panel$Pathway[i]

        core <- unique(
            le$Orthogroup[
                le$Species == gsea_species[[host]] &
                le$Pathway_ID == pid
            ]
        )

        used <- intersect(core, rownames(z))
        excluded <- setdiff(core, used)

        score <- if (length(used) > 0) {
            colMeans(
                z[used, , drop = FALSE]
            )
        } else {
            rep(NA_real_, nrow(md))
        }

        status <- if (length(core) == 0) {
            "No_leading_edge"
        } else if (length(used) == 0) {
            "No_variable_genes"
        } else if (sd(score) <= 1e-12) {
            "Constant_pathway_score"
        } else {
            "PASS"
        }

        key <- paste(host, pid, sep = "_")

        pathway_qc_list[[key]] <- data.frame(
            Host = host,
            Pathway_ID = pid,
            Pathway = pname,
            Leading_edge_N = length(core),
            Used_N = length(used),
            Excluded_N = length(excluded),
            Status = status
        )

        if (length(core) > 0) {

            gene_qc_list[[key]] <- data.frame(
                Host = host,
                Pathway_ID = pid,
                Pathway = pname,
                Orthogroup = core,
                Gene_ID = og[
                    match(core, og$Orthogroup),
                    gene_columns[[host]]
                ],
                Included = core %in% used,
                Reason = ifelse(
                    core %in% used,
                    "Included",
                    "Zero_variance"
                )
            )
        }

        scores_list[[key]] <- data.frame(
            Host = host,
            Sample_ID = md$Sample_ID,
            RNA_expression_ID =
                md$RNA_expression_ID,
            MCP_status = md$MCP_status,
            Pathway_ID = pid,
            Pathway = pname,
            Leading_edge_N = length(core),
            Used_N = length(used),
            Pathway_score = as.numeric(score),
            PCoA1 = md$PCoA1,
            PCoA2 = md$PCoA2,
            Status = status
        )
    }
}

scores <- do.call(rbind, scores_list)
gene_qc <- do.call(rbind, gene_qc_list)
pathway_qc <- do.call(rbind, pathway_qc_list)
expression_qc <- do.call(rbind, expression_qc_list)

rownames(scores) <- NULL
rownames(gene_qc) <- NULL
rownames(pathway_qc) <- NULL
rownames(expression_qc) <- NULL

stopifnot(
    nrow(scores) == 240,
    nrow(pathway_qc) == 36
)

save_tsv(
    scores,
    "Pathway_Scores/All_pathway_scores_long.tsv"
)

save_tsv(
    gene_qc,
    "QC/Leading_edge_gene_usage.tsv"
)

save_tsv(
    pathway_qc,
    "QC/Pathway_score_QC.tsv"
)

save_tsv(
    expression_qc,
    "QC/Expression_matrix_QC.tsv"
)

print(expression_qc)
print(pathway_qc)

# ==================================================
# 7. Exact Spearman permutation test
# ==================================================

cat("\n========== EXACT SPEARMAN TEST ==========\n")

# Generate every permutation of sample indices.
# n = 6: 720 permutations
# n = 7: 5040 permutations

all_permutations <- function(v) {

    if (length(v) == 1L) {
        return(matrix(v, nrow = 1L))
    }

    do.call(
        rbind,
        lapply(seq_along(v), function(i) {

            cbind(
                v[i],
                all_permutations(v[-i])
            )
        })
    )
}

perm_cache <- list(
    "6" = all_permutations(seq_len(6)),
    "7" = all_permutations(seq_len(7))
)

stopifnot(
    nrow(perm_cache[["6"]]) == 720,
    nrow(perm_cache[["7"]]) == 5040
)

exact_spearman <- function(x, y) {

    stopifnot(
        length(x) == length(y),
        all(is.finite(x)),
        all(is.finite(y))
    )

    n <- length(x)

    if (
        length(unique(x)) < 2 ||
        length(unique(y)) < 2
    ) {
        return(c(
            rho = NA_real_,
            p = NA_real_,
            permutations = NA_real_
        ))
    }

    # Spearman correlation is Pearson
    # correlation between average ranks.

    rx <- rank(x, ties.method = "average")
    ry <- rank(y, ties.method = "average")

    rx <- rx - mean(rx)
    ry <- ry - mean(ry)

    denominator <- sqrt(
        sum(rx^2) * sum(ry^2)
    )

    observed <- sum(rx * ry) / denominator

    perms <- perm_cache[[as.character(n)]]

    stopifnot(!is.null(perms))

    perm_y <- matrix(
        ry[perms],
        nrow = nrow(perms),
        ncol = ncol(perms)
    )

    null_rho <- as.numeric(
        perm_y %*% rx
    ) / denominator

    p <- mean(
        abs(null_rho) >=
        abs(observed) - 1e-12
    )

    stopifnot(
        abs(
            observed -
            cor(x, y, method = "spearman")
        ) < 1e-10
    )

    c(
        rho = observed,
        p = p,
        permutations = nrow(perms)
    )
}

# Basic validation of the permutation test

test6 <- exact_spearman(1:6, 1:6)
test7 <- exact_spearman(1:7, 7:1)

stopifnot(
    abs(test6[["rho"]] - 1) < 1e-10,
    abs(test6[["p"]] - 2 / 720) < 1e-10,
    abs(test7[["rho"]] + 1) < 1e-10,
    abs(test7[["p"]] - 2 / 5040) < 1e-10
)

cat("Permutation test self-check: PASS\n")

# ==================================================
# 8. Correlations and BH adjustment
# ==================================================

res_list <- list()

for (host in hosts) {

    for (pid in panel$Pathway_ID) {

        a <- scores[
            scores$Host == host &
            scores$Pathway_ID == pid,
            ,
            drop = FALSE
        ]

        stopifnot(
            nrow(a) == expected_n[[host]],
            !anyDuplicated(a$Sample_ID)
        )

        for (axis in c("PCoA1", "PCoA2")) {

            key <- paste(
                host, pid, axis,
                sep = "_"
            )

            if (all(a$Status == "PASS")) {

                test <- exact_spearman(
                    a[[axis]],
                    a$Pathway_score
                )

                status <- if (
                    is.finite(test[["p"]])
                ) {
                    "PASS"
                } else {
                    "Not_testable"
                }

            } else {

                test <- c(
                    rho = NA_real_,
                    p = NA_real_,
                    permutations = NA_real_
                )

                status <- unique(a$Status)
            }

            res_list[[key]] <- data.frame(
                Host = host,
                Pathway_ID = pid,
                Pathway = a$Pathway[1],
                Axis = axis,
                Matched_N = nrow(a),
                Leading_edge_N =
                    a$Leading_edge_N[1],
                Used_N = a$Used_N[1],
                Spearman_rho = test[["rho"]],
                P_value = test[["p"]],
                Permutations =
                    test[["permutations"]],
                Status = status
            )
        }
    }
}

res <- do.call(rbind, res_list)
rownames(res) <- NULL

stopifnot(nrow(res) == 72)

res$FDR <- NA_real_

for (host in hosts) {

    ix <- which(
        res$Host == host &
        is.finite(res$P_value)
    )

    res$FDR[ix] <- p.adjust(
        res$P_value[ix],
        method = "BH"
    )
}

res$Significance <- ifelse(
    is.na(res$FDR),
    "Not_testable",
    ifelse(
        res$FDR < 0.05,
        "FDR_significant",
        ifelse(
            res$P_value < 0.05,
            "Nominal_only",
            "Not_significant"
        )
    )
)

save_tsv(
    res,
    "Results/All_Spearman_correlations.tsv"
)

nominal <- res[
    !is.na(res$P_value) &
    res$P_value < 0.05,
    ,
    drop = FALSE
]

significant <- res[
    !is.na(res$FDR) &
    res$FDR < 0.05,
    ,
    drop = FALSE
]

save_tsv(
    nominal,
    "Results/Nominal_P005_correlations.tsv"
)

save_tsv(
    significant,
    "Results/FDR005_correlations.tsv"
)

summary_table <- do.call(
    rbind,
    lapply(hosts, function(host) {

        a <- res[res$Host == host, ]

        data.frame(
            Host = host,
            Matched_N = expected_n[[host]],
            Planned_tests = nrow(a),
            Actual_tests = sum(
                is.finite(a$P_value)
            ),
            Nominal_P005 = sum(
                a$P_value < 0.05,
                na.rm = TRUE
            ),
            FDR005 = sum(
                a$FDR < 0.05,
                na.rm = TRUE
            ),
            Min_P = if (
                any(is.finite(a$P_value))
            ) {
                min(a$P_value, na.rm = TRUE)
            } else {
                NA_real_
            },
            Min_FDR = if (
                any(is.finite(a$FDR))
            ) {
                min(a$FDR, na.rm = TRUE)
            } else {
                NA_real_
            }
        )
    })
)

save_tsv(
    summary_table,
    "Results/Correlation_summary.tsv"
)

cat("\n========== CORRELATION SUMMARY ==========\n")

print(summary_table, row.names = FALSE)

cat("\n========== NOMINAL ASSOCIATIONS ==========\n")

print(
    nominal[
        order(nominal$P_value),
        ,
        drop = FALSE
    ],
    row.names = FALSE
)

cat("\n========== FDR-SIGNIFICANT ASSOCIATIONS ==========\n")

print(significant, row.names = FALSE)

# ==================================================
# 9. Supplementary correlation heatmap
# ==================================================

plot_data <- res

plot_data$Host <- factor(
    plot_data$Host,
    levels = hosts
)

plot_data$Axis <- factor(
    plot_data$Axis,
    levels = c("PCoA1", "PCoA2")
)

plot_data$Pathway <- factor(
    plot_data$Pathway,
    levels = rev(panel$Pathway)
)

plot_data$Label <- ifelse(
    is.na(plot_data$Spearman_rho),
    "NA",
    paste0(
        sprintf(
            "%.2f",
            plot_data$Spearman_rho
        ),
        ifelse(
            !is.na(plot_data$FDR) &
            plot_data$FDR < 0.05,
            "**",
            ifelse(
                !is.na(plot_data$P_value) &
                plot_data$P_value < 0.05,
                "*",
                ""
            )
        )
    )
)

plot_data$Label_colour <- ifelse(
    !is.na(plot_data$Spearman_rho) &
    abs(plot_data$Spearman_rho) >= 0.65,
    "white",
    "black"
)

p <- ggplot(
    plot_data,
    aes(
        x = Axis,
        y = Pathway,
        fill = Spearman_rho
    )
) +
    geom_tile(
        colour = "white",
        linewidth = 0.7
    ) +
    geom_text(
        aes(
            label = Label,
            colour = Label_colour
        ),
        size = 3.2
    ) +
    scale_colour_identity() +
    scale_fill_gradient2(
        low = "#2166AC",
        mid = "#FFFFFF",
        high = "#B2182B",
        midpoint = 0,
        limits = c(-1, 1),
        breaks = c(-1, -0.5, 0, 0.5, 1),
        na.value = "grey85",
        name = "Spearman rho"
    ) +
    facet_grid(. ~ Host) +
    labs(
        x = NULL,
        y = NULL,
        caption = paste(
            "* Nominal P < 0.05;",
            "** FDR < 0.05;",
            "NA: not testable"
        )
    ) +
    theme_minimal(base_size = 11) +
    theme(
        panel.grid = element_blank(),
        axis.text.x = element_text(
            colour = "black"
        ),
        axis.text.y = element_text(
            colour = "black"
        ),
        strip.text = element_text(
            face = "bold",
            size = 12
        ),
        legend.position = "right",
        panel.spacing.x = grid::unit(
            0.3, "cm"
        ),
        plot.caption = element_text(
            hjust = 0,
            size = 9
        ),
        plot.margin = margin(
            10, 10, 10, 10
        )
    )

figbase <- file.path(
    OUT,
    "Figures",
    "Supplementary_Joint_correlation_heatmap"
)

ggsave(
    paste0(figbase, ".pdf"),
    p,
    width = 9,
    height = 6.2,
    units = "in"
)

ggsave(
    paste0(figbase, ".png"),
    p,
    width = 9,
    height = 6.2,
    units = "in",
    dpi = 600
)

ggsave(
    paste0(figbase, ".tiff"),
    p,
    width = 9,
    height = 6.2,
    units = "in",
    dpi = 600,
    compression = "lzw"
)

# ==================================================
# 10. Supplementary Table S8
# ==================================================

definitions <- data.frame(
    Item = c(
        "Sample set",
        "Orthogroup reference",
        "Pathway selection",
        "Leading-edge source",
        "AS and QS expression",
        "AC expression",
        "Transformation",
        "Standardisation",
        "Pathway score",
        "Zero-variance genes",
        "PCoA",
        "Correlation",
        "Permutation test",
        "Multiple testing",
        "Interpretation"
    ),
    Definition = c(
        "Historical20: AS7, QS6 and AC7",
        "2392 shared single-copy orthogroups",
        "Fixed panel of 12 pathways in Figure 4B",
        "Primary orthology-restricted KEGG-GSEA",
        "TPM",
        "FPKM",
        "log2(x+1)",
        "Gene-wise Z-score within each host",
        "Mean Z-score of variable leading-edge genes",
        "Excluded and documented",
        paste(
            "Host-specific genus-level",
            "Bray-Curtis PCoA;",
            "coordinates extracted for matched individuals"
        ),
        "Spearman rank correlation",
        paste(
            "Two-sided complete permutation;",
            "720 or 5040 sample permutations"
        ),
        "BH adjustment across testable correlations within each host",
        "Exploratory unadjusted cross-omics associations"
    )
)

wb <- createWorkbook()

sheets <- list(
    Overview = summary_table,
    Correlations = res,
    Nominal_associations = nominal,
    FDR_significant = significant,
    Pathway_scores = scores,
    Leading_edge_genes = gene_qc,
    Pathway_QC = pathway_qc,
    Expression_QC = expression_qc,
    Matched_samples = pcoa,
    PCoA_variance = variance,
    Pathway_panel = panel,
    Definitions = definitions
)

header_style <- createStyle(
    fontColour = "#FFFFFF",
    fgFill = "#24476B",
    textDecoration = "bold",
    valign = "center",
    wrapText = TRUE
)

for (nm in names(sheets)) {

    dat <- sheets[[nm]]

    addWorksheet(wb, nm)

    writeData(
        wb,
        nm,
        dat,
        headerStyle = header_style,
        withFilter = nrow(dat) > 0,
        keepNA = TRUE
    )

    freezePane(
        wb,
        nm,
        firstRow = TRUE
    )

    setColWidths(
        wb,
        nm,
        cols = seq_len(ncol(dat)),
        widths = "auto"
    )
}

setColWidths(
    wb,
    "Definitions",
    cols = 2,
    widths = 90
)

xlsx <- file.path(
    OUT,
    "Supplementary_Table",
    "Supplementary_Table_S8_Joint_analysis.xlsx"
)

saveWorkbook(
    wb,
    xlsx,
    overwrite = TRUE
)

stopifnot(
    file.exists(xlsx),
    file.info(xlsx)$size > 0,
    length(getSheetNames(xlsx)) == 12
)

# ==================================================
# 11. Reproducibility records
# ==================================================

input_files <- c(
    MAP,
    LE,
    PCOA,
    VAR,
    unname(expr_files)
)

save_tsv(
    data.frame(
        File = input_files,
        MD5 = unname(
            tools::md5sum(input_files)
        )
    ),
    "QC/Input_file_checksums.tsv"
)

capture.output(
    sessionInfo(),
    file = file.path(
        OUT,
        "Logs",
        "R_sessionInfo.txt"
    )
)

cat("\n========== FINAL STATUS ==========\n")
cat("Orthogroups:", nrow(og), "\n")
cat("Matched individuals:", nrow(pcoa), "\n")
cat("Pathway-host combinations:", nrow(pathway_qc), "\n")
cat("Planned correlations:", nrow(res), "\n")
cat("Actual correlations:", sum(is.finite(res$P_value)), "\n")
cat("Nominal associations:", nrow(nominal), "\n")
cat("FDR-significant associations:", nrow(significant), "\n")
cat("Supplementary workbook:", xlsx, "\n")
cat("Analysis completed successfully.\n")

