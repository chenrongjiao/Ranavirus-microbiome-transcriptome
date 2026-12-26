args <- commandArgs(trailingOnly = TRUE)

C <- args[1]
F <- args[2]
G <- args[3]
OUT <- args[4]

FIG <- file.path(OUT, "Figures")
TAB <- file.path(OUT, "Tables")

write_tsv <- function(x, filename, row.names = FALSE) {
    write.table(
        x,
        file.path(TAB, filename),
        sep = "\t",
        quote = FALSE,
        row.names = row.names,
        na = "NA"
    )
}

COL <- c(
    C = "#3977A8",
    I = "#CB6249"
)

ID_MAP <- c(
    AS1_B18 = "AS_I_1",
    AS1_B21 = "AS_I_2",
    AS1_B22 = "AS_I_3",
    AS1_B9  = "AS_I_4",
    AS2_B10 = "AS_C_1",
    AS2_B12 = "AS_C_2",
    AS2_B14 = "AS_C_3",
    AS2_B17 = "AS_C_4",

    LC_shiniA20  = "QS_I_1",
    LC_shiniA13  = "QS_I_2",
    LC_shiniA9   = "QS_I_3",
    LC1_shiniA11 = "QS_C_1",
    LC1_shiniA15 = "QS_C_2",
    LC1_shiniA16 = "QS_C_3",

    RC_I_1 = "AC_I_1",
    RC_I_2 = "AC_I_2",
    RC_I_3 = "AC_I_3",
    RC_I_4 = "AC_I_4",
    RC_C_1 = "AC_C_1",
    RC_C_2 = "AC_C_2",
    RC_C_3 = "AC_C_3"
)

load_matrix <- function(path) {

    if (!file.exists(path)) {
        stop("Missing matrix: ", path)
    }

    d <- read.delim(
        path,
        check.names = FALSE,
        stringsAsFactors = FALSE
    )

    stopifnot(
        names(d)[1] == "Gene_ID",
        !anyNA(d$Gene_ID),
        !anyDuplicated(d$Gene_ID),
        !anyDuplicated(names(d))
    )

    m <- as.matrix(d[, -1, drop = FALSE])

    storage.mode(m) <- "double"
    rownames(m) <- d$Gene_ID

    stopifnot(
        all(is.finite(m)),
        all(m >= 0)
    )

    m
}

get_metadata <- function(m) {

    sid <- unname(
        ID_MAP[colnames(m)]
    )

    if (anyNA(sid)) {
        stop(
            "Unknown sample IDs: ",
            paste(
                colnames(m)[is.na(sid)],
                collapse = ", "
            )
        )
    }

    data.frame(
        RNA_ID = colnames(m),
        Sample_ID_candidate = sid,
        Group = sub(
            "^[A-Z]+_([CI])_.*$",
            "\\1",
            sid
        ),
        stringsAsFactors = FALSE
    )
}

run_pca <- function(m, label, measure) {

    meta <- get_metadata(m)

    # Descriptive PCA:
    # log2(abundance + 1)
    # Center genes, no variance scaling.
    # All nonconstant features are retained.

    x <- log2(m + 1)

    keep <- apply(
        x,
        1,
        var
    ) > 0

    if (sum(keep) < 2) {
        stop("Insufficient variable features")
    }

    p <- prcomp(
        t(x[keep, , drop = FALSE]),
        center = TRUE,
        scale. = FALSE
    )

    pct <- 100 * p$sdev^2 /
        sum(p$sdev^2)

    scores <- cbind(
        meta,
        as.data.frame(p$x)
    )

    write_tsv(
        scores,
        paste0(label, "_PCA_scores.tsv")
    )

    write_tsv(
        data.frame(
            PC = paste0(
                "PC",
                seq_along(pct)
            ),
            Variance_percent = pct
        ),
        paste0(
            label,
            "_PCA_variance.tsv"
        )
    )

    cor_mat <- cor(
        x,
        method = "pearson"
    )

    write_tsv(
        data.frame(
            RNA_ID = rownames(cor_mat),
            cor_mat,
            check.names = FALSE
        ),
        paste0(
            label,
            "_Pearson.tsv"
        )
    )

    summary <- data.frame(
        Analysis = label,
        Abundance_measure = measure,
        Input_features = nrow(m),
        PCA_features = sum(keep),
        Samples = ncol(m),
        Control_n = sum(
            meta$Group == "C"
        ),
        Positive_n = sum(
            meta$Group == "I"
        ),
        PC1_percent = pct[1],
        PC2_percent = pct[2]
    )

    print(summary)

    list(
        scores = scores,
        pct = pct,
        correlation = cor_mat,
        summary = summary
    )
}

draw_pca <- function(obj, title) {

    d <- obj$scores

    plot(
        d$PC1,
        d$PC2,

        col = COL[d$Group],

        pch = ifelse(
            d$Group == "I",
            19,
            15
        ),

        cex = 1.4,

        xlab = sprintf(
            "PC1 (%.2f%%)",
            obj$pct[1]
        ),

        ylab = sprintf(
            "PC2 (%.2f%%)",
            obj$pct[2]
        ),

        main = title,

        bty = "l",

        xlim = extendrange(
            d$PC1,
            f = 0.22
        ),

        ylim = extendrange(
            d$PC2,
            f = 0.22
        )
    )

    abline(
        h = 0,
        v = 0,
        col = "grey85",
        lty = 3
    )

    points(
        d$PC1,
        d$PC2,
        col = COL[d$Group],
        pch = ifelse(
            d$Group == "I",
            19,
            15
        ),
        cex = 1.4
    )

    text(
        d$PC1,
        d$PC2,
        labels = d$Sample_ID_candidate,
        pos = 3,
        cex = 0.65
    )
}

draw_heatmap <- function(obj, title) {

    z <- obj$correlation

    n <- nrow(z)

    lab <- unname(
        ID_MAP[rownames(z)]
    )

    palette <- colorRampPalette(
        c(
            "#B74D3E",
            "#FFFFFF",
            "#28659B"
        )
    )(101)

    plot.new()

    plot.window(
        xlim = c(0.5, n + 1.65),
        ylim = c(0.5, n + 0.5),
        asp = 1
    )

    for (i in seq_len(n)) {

        for (j in seq_len(n)) {

            v <- z[i, j]

            k <- 1 + round(
                (v + 1) / 2 * 100
            )

            rect(
                j - 0.5,
                n - i + 0.5,
                j + 0.5,
                n - i + 1.5,
                col = palette[k],
                border = "white"
            )

            text(
                j,
                n - i + 1,
                sprintf("%.2f", v),
                cex = 0.73,
                col = ifelse(
                    abs(v) > 0.7,
                    "white",
                    "black"
                )
            )
        }
    }

    axis(
        1,
        at = seq_len(n),
        labels = lab,
        las = 2,
        tick = FALSE,
        cex.axis = 0.75
    )

    axis(
        2,
        at = seq_len(n),
        labels = rev(lab),
        las = 2,
        tick = FALSE,
        cex.axis = 0.75
    )

    title(main = title)

    # Color scale: -1 to +1.

    yy <- seq(
        0.7,
        n + 0.3,
        length.out = 102
    )

    for (k in seq_len(101)) {
        rect(
            n + 0.7,
            yy[k],
            n + 0.95,
            yy[k + 1],
            col = palette[k],
            border = NA
        )
    }

    text(
        n + 1.02,
        c(
            0.7,
            (n + 1) / 2,
            n + 0.3
        ),
        labels = c("-1", "0", "1"),
        pos = 4,
        cex = 0.75
    )
}

render <- function(
    name,
    width,
    height,
    plot_function
) {

    pdf(
        file.path(
            FIG,
            paste0(name, ".pdf")
        ),
        width = width,
        height = height,
        useDingbats = FALSE
    )

    plot_function()
    dev.off()

    png(
        file.path(
            FIG,
            paste0(name, ".png")
        ),
        width = width,
        height = height,
        units = "in",
        res = 600
    )

    plot_function()
    dev.off()
}

cat(
    "\n========== 1. LOAD AUDITED MATRICES ==========\n"
)

AS7 <- load_matrix(
    file.path(
        C,
        "Extracted_matrices",
        "AS_Source_TPM_candidate.tsv"
    )
)

QS <- load_matrix(
    file.path(
        C,
        "Extracted_matrices",
        "QS_Source_TPM_candidate.tsv"
    )
)

AC <- load_matrix(
    file.path(
        C,
        "Extracted_matrices",
        "AC_Source_FPKM.tsv"
    )
)

AS8 <- load_matrix(
    file.path(
        F,
        "Extracted_matrices",
        "AS8_Source_TPM.tsv"
    )
)

AS8minus <- load_matrix(
    file.path(
        F,
        "Extracted_matrices",
        "AS8ref_7samples_TPM.tsv"
    )
)

stopifnot(
    identical(dim(AS7), c(56546L, 7L)),
    identical(dim(QS), c(64352L, 6L)),
    identical(dim(AC), c(10176L, 7L)),
    identical(dim(AS8), c(89562L, 8L)),
    identical(dim(AS8minus), c(89562L, 7L)),
    identical(
        rownames(AS8),
        rownames(AS8minus)
    ),
    identical(
        AS8minus,
        AS8[
            ,
            colnames(AS8) != "AS1_B18",
            drop = FALSE
        ]
    )
)

cat("Matrix dimensions and AS8 subset: PASS\n")

cat(
    "\n========== 2. PCA ANALYSES ==========\n"
)

pAS7 <- run_pca(
    AS7,
    "AS7_original_reference",
    "TPM"
)

pQS <- run_pca(
    QS,
    "QS",
    "TPM"
)

pAC <- run_pca(
    AC,
    "AC",
    "FPKM"
)

pAS8 <- run_pca(
    AS8,
    "AS8_full_reference",
    "TPM"
)

pAS8minus <- run_pca(
    AS8minus,
    "AS8_reference_minus_B18",
    "TPM"
)

pca_summary <- do.call(
    rbind,
    lapply(
        list(
            pAS7,
            pQS,
            pAC,
            pAS8,
            pAS8minus
        ),
        function(x) x$summary
    )
)

write_tsv(
    pca_summary,
    "RNA_PCA_summary.tsv"
)

cat(
    "\n========== 3. THREE-HOST PCA ==========\n"
)

render(
    "RNA_Three_Host_PCA_CANDIDATE",
    12,
    4.3,
    function() {

        par(
            mfrow = c(1, 3),
            mar = c(4.2, 4.2, 3, 1),
            oma = c(2, 0, 0, 0)
        )

        draw_pca(
            pAS7,
            "A  Amolops sinensis"
        )

        draw_pca(
            pQS,
            "B  Quasipaa shini"
        )

        draw_pca(
            pAC,
            "C  Aquarana catesbeiana"
        )

        mtext(
            "Blue squares: MCP-negative   |   Red circles: MCP-positive",
            side = 1,
            outer = TRUE,
            line = 0.3,
            cex = 0.9
        )
    }
)

cat(
    "\n========== 4. B18 PCA COMPARISON ==========\n"
)

render(
    "AS_B18_PCA_Sensitivity_CANDIDATE",
    12,
    4.3,
    function() {

        par(
            mfrow = c(1, 3),
            mar = c(4.2, 4.2, 3, 1)
        )

        draw_pca(
            pAS8,
            "A  AS8 reference: n = 8"
        )

        draw_pca(
            pAS8minus,
            "B  AS8 reference: n = 7"
        )

        draw_pca(
            pAS7,
            "C  AS7 reference: n = 7"
        )
    }
)

cat(
    "\n========== 5. AS8 CORRELATION HEATMAP ==========\n"
)

render(
    "AS8_Pearson_Heatmap",
    7,
    6.5,
    function() {

        par(
            mar = c(6, 6, 3, 2)
        )

        draw_heatmap(
            pAS8,
            "AS: pre-exclusion expression correlation"
        )
    }
)

cat(
    "\n========== 6. CORRELATION SENSITIVITY ==========\n"
)

sens <- read.delim(
    file.path(
        G,
        "B18_correlation_sensitivity.tsv"
    )
)

labs <- c(
    "All features",
    "TPM >= 1 in >= 3/8",
    "TPM >= 1 in >= 3/7",
    "Detected in all 8",
    "Exclude B18-only features"
)

stopifnot(
    identical(
        sens$Feature_set,
        c(
            "All_features",
            "TPM_ge1_in_at_least3_of8",
            "TPM_ge1_in_at_least3_of7_retained",
            "Count_gt0_in_all8",
            "Exclude_B18_exclusive_features"
        )
    )
)

render(
    "B18_Correlation_Sensitivity",
    8,
    4.8,
    function() {

        par(
            mar = c(4.5, 12, 2, 2)
        )

        y <- rev(seq_len(nrow(sens)))

        plot(
            NA,
            xlim = c(-0.5, 1.05),
            ylim = c(0.5, 5.5),
            xlab = "Pearson correlation",
            ylab = "",
            yaxt = "n",
            bty = "l"
        )

        axis(
            2,
            at = y,
            labels = labs,
            las = 1,
            cex.axis = 0.85
        )

        abline(
            v = 0,
            lty = 3,
            col = "grey70"
        )

        segments(
            sens$B18_Pearson_min,
            y + 0.14,
            sens$B18_Pearson_max,
            y + 0.14,
            col = COL["I"],
            lwd = 2
        )

        points(
            sens$B18_Pearson_median,
            y + 0.14,
            pch = 19,
            col = COL["I"]
        )

        segments(
            sens$Retained_pairwise_min,
            y - 0.14,
            sens$Retained_pairwise_max,
            y - 0.14,
            col = COL["C"],
            lwd = 2
        )

        points(
            sens$Retained_pairwise_median,
            y - 0.14,
            pch = 15,
            col = COL["C"]
        )

        legend(
            "bottomleft",
            legend = c(
                "B18 vs others",
                "Remaining samples"
            ),
            pch = c(19, 15),
            col = c(COL["I"], COL["C"]),
            bty = "n",
            cex = 0.8
        )
    }
)

write_tsv(
    sens,
    "B18_correlation_sensitivity.tsv"
)

cat(
    "\n========== 7. R PACKAGE CHECK ==========\n"
)

packages <- c(
    "edgeR",
    "DESeq2",
    "limma",
    "tximport",
    "ggplot2",
    "ggrepel",
    "clusterProfiler"
)

package_info <- data.frame(
    Package = packages,
    Installed = vapply(
        packages,
        requireNamespace,
        logical(1),
        quietly = TRUE
    ),
    Version = vapply(
        packages,
        function(p) {
            if (
                requireNamespace(
                    p,
                    quietly = TRUE
                )
            ) {
                as.character(
                    packageVersion(p)
                )
            } else {
                "Not_installed"
            }
        },
        character(1)
    )
)

print(package_info)

write_tsv(
    package_info,
    "R_package_versions.tsv"
)

capture.output(
    sessionInfo(),
    file = file.path(
        OUT,
        "R_sessionInfo.txt"
    )
)

cat(
    "\n========== FINAL PCA SUMMARY ==========\n"
)

print(pca_summary)

cat("\nPCA/QC plotting: COMPLETE\n")
cat("Group confidence ellipses: NOT DRAWN\n")
cat("DE refitting: NOT PERFORMED\n")
cat("Sample selection: NOT FINALIZED\n")
cat("Output:", OUT, "\n")

