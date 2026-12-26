#!/usr/bin/env Rscript
# MANUSCRIPT PRIMARY: structural-zero screening with neg_lb=FALSE.
# Historical output folder name retained; FALSE is primary in the revised manuscript.
# Run from 01_run_files with the final genus count workbook.
# Important: comparison flags correspond specifically to InfectionPositive.

options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  if (!requireNamespace("phyloseq", quietly = TRUE)) stop("Missing R package: phyloseq")
  if (!requireNamespace("ANCOMBC", quietly = TRUE)) stop("Missing R package: ANCOMBC")
})

input_csv <- "ANCOMBC2_28samples_Unrarefied_Genus_Counts_FINAL.csv"
input_xlsx <- "ANCOMBC2_28samples_Unrarefied_Genus_Counts_FINAL.xlsx"
out_dir <- "ANCOMBC2_neg_lb_FALSE_sensitivity_results"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

if (file.exists(input_csv)) {
  counts_df <- read.csv(input_csv, check.names = FALSE, fileEncoding = "UTF-8-BOM")
  cat("Input: ", input_csv, "\n", sep = "")
} else if (file.exists(input_xlsx)) {
  if (!requireNamespace("readxl", quietly = TRUE)) stop("Only XLSX present; install readxl or upload the CSV.")
  sheet_names <- readxl::excel_sheets(input_xlsx)
  sheet <- if ("Genus_counts" %in% sheet_names) "Genus_counts" else sheet_names[1]
  counts_df <- as.data.frame(readxl::read_excel(input_xlsx, sheet = sheet))
  cat("Input: ", input_xlsx, " (sheet: ", sheet, ")\n", sep = "")
} else {
  stop("No FINAL genus count file in this folder. Run pwd and ls -lh first.")
}

names(counts_df)[1] <- sub("^\\ufeff", "", names(counts_df)[1])
if (names(counts_df)[1] != "Genus") stop("First column must be Genus; found: ", names(counts_df)[1])
if (anyNA(counts_df$Genus) || anyDuplicated(counts_df$Genus) || any(counts_df$Genus == "")) {
  stop("Invalid or duplicate genus identifiers.")
}

sample_names <- names(counts_df)[-1]
expected <- c(paste0("AS_C_",1:4), paste0("AS_I_",1:4),
              paste0("QS_C_",1:5), paste0("QS_I_",1:5),
              paste0("RC_C_",1:5), paste0("RC_I_",1:5))
if (length(sample_names) != 28L || !setequal(sample_names, expected)) {
  stop("Sample names do not match all 28 IDs from Supplementary Table S1. Missing: ",
       paste(setdiff(expected, sample_names), collapse = ", "),
       "; unexpected: ", paste(setdiff(sample_names, expected), collapse = ", "))
}

counts_mat <- as.matrix(counts_df[, -1, drop = FALSE])
suppressWarnings(storage.mode(counts_mat) <- "double")
if (anyNA(counts_mat) || any(!is.finite(counts_mat)) || any(counts_mat < 0) ||
    any(abs(counts_mat - round(counts_mat)) > 1e-8)) {
  stop("Counts contain missing, negative, non-finite, or non-integer values.")
}
rownames(counts_mat) <- counts_df$Genus
counts_mat <- round(counts_mat)
storage.mode(counts_mat) <- "integer"
expected_depth <- c(AS = 609060L, QS = 695586L, RC = 628280L)
actual_depth <- sapply(names(expected_depth), function(h) sum(counts_mat[, grepl(paste0("^",h,"_"), colnames(counts_mat)), drop=FALSE]))
if (!identical(unname(as.numeric(actual_depth)), unname(as.numeric(expected_depth)))) {
  stop("Count totals differ from verified ASV matrices: ", paste(actual_depth, collapse=", "))
}
cat("QC passed: ", nrow(counts_mat), " genera; ", ncol(counts_mat),
    " samples; total counts = ", sum(counts_mat), "\n", sep="")

meta <- data.frame(
  SampleID = sample_names,
  Host = ifelse(grepl("^AS_", sample_names), "AS",
         ifelse(grepl("^QS_", sample_names), "QS", "AC")),
  Infection = ifelse(grepl("_(C)_", sample_names), "Negative", "Positive"),
  stringsAsFactors = FALSE, row.names = sample_names
)
meta$Infection <- factor(meta$Infection, levels = c("Negative", "Positive"))
write.csv(meta, file.path(out_dir, "Sample_metadata_used.csv"), row.names = FALSE)

# Save information needed to reproduce the exact analysis.
writeLines(c(
  paste0("Input: ", if(file.exists(input_csv)) input_csv else input_xlsx),
  "Input: original unrarefied genus-level integer counts, host-specific analyses.",
  "Sample ID suffix _C_ = MCP-PCR-negative; _I_ = MCP-PCR-positive (verified with S1).",
  "fixed formula: Infection; reference: Negative; coefficient: InfectionPositive",
  "Parameters: p_adj_method=BH, prv_cut=0.10, lib_cut=0, group=Infection, struc_zero=TRUE, neg_lb=FALSE, pseudo_sens=TRUE, alpha=0.05",
  "Primary: q_InfectionPositive < 0.05 and diff_InfectionPositive == TRUE",
  "Robust: primary AND passed_ss_InfectionPositive AND diff_robust_InfectionPositive == TRUE",
  paste0("R: ", R.version.string),
  paste0("ANCOMBC: ", as.character(utils::packageVersion("ANCOMBC"))),
  paste0("phyloseq: ", as.character(utils::packageVersion("phyloseq")))
), file.path(out_dir, "ANALYSIS_METHODS.txt"))

results <- list()
summary_rows <- list()
zero_rows <- list()

for (h in c("AS", "QS", "AC")) {
  cat("\n===== Starting host: ", h, " =====\n", sep="")
  meta_h <- meta[meta$Host == h, , drop = FALSE]
  cm <- counts_mat[, rownames(meta_h), drop = FALSE]
  # This manually reproduces the original 10% prevalence filtering;
  # ANCOM-BC2 also applies prv_cut=0.10.
  present_fraction <- rowMeans(cm > 0L)
  cm <- cm[present_fraction >= 0.10 & rowSums(cm) > 0L, , drop = FALSE]
  cat("Samples: ", ncol(cm), "; genera after prevalence: ", nrow(cm), "\n", sep="")
  if (nrow(cm) < 2L) stop("Fewer than 2 genera remain in ", h)

  otu <- phyloseq::otu_table(cm, taxa_are_rows = TRUE)
  tax_df <- matrix(rownames(cm), ncol = 1L,
                   dimnames = list(rownames(cm), "Genus"))
  tax <- phyloseq::tax_table(tax_df)
  sam <- phyloseq::sample_data(meta_h)
  ps <- phyloseq::phyloseq(otu, tax, sam)

  set.seed(20261213)
  result <- ANCOMBC::ancombc2(
    data = ps, assay_name = "counts", tax_level = "Genus",
    fix_formula = "Infection", rand_formula = NULL,
    p_adj_method = "BH", prv_cut = 0.10, lib_cut = 0,
    group = "Infection", struc_zero = TRUE, neg_lb = FALSE,
    alpha = 0.05, global = FALSE, pairwise = FALSE,
    dunnet = FALSE, trend = FALSE, pseudo_sens = TRUE, verbose = FALSE
  )
  res_df <- as.data.frame(result$res)
  res_df$Host <- h
  write.csv(res_df, file.path(out_dir, paste0("ANCOMBC2_",h,"_full_results.csv")), row.names=FALSE)

  required <- paste0(c("lfc_", "p_", "q_", "diff_", "passed_ss_", "diff_robust_"),
                     "InfectionPositive")
  if (!all(required %in% names(res_df))) {
    stop("Host ",h, " is missing essential ANCOMBC output columns: ",
         paste(setdiff(required, names(res_df)), collapse=", "),
         ". Actual columns: ",paste(names(res_df),collapse=", "))
  }
  primary <- !is.na(res_df$q_InfectionPositive) & res_df$q_InfectionPositive < 0.05 &
             !is.na(res_df$diff_InfectionPositive) & res_df$diff_InfectionPositive
  robust <- primary &
            !is.na(res_df$passed_ss_InfectionPositive) & res_df$passed_ss_InfectionPositive &
            !is.na(res_df$diff_robust_InfectionPositive) & res_df$diff_robust_InfectionPositive
  primary[is.na(primary)] <- FALSE
  robust[is.na(robust)] <- FALSE
  write.csv(res_df[primary, , drop=FALSE],
            file.path(out_dir, paste0("ANCOMBC2_",h,"_FDR_primary.csv")), row.names=FALSE)
  write.csv(res_df[robust, , drop=FALSE],
            file.path(out_dir, paste0("ANCOMBC2_",h,"_FDR_robust.csv")), row.names=FALSE)

  # Structural zeros are returned separately from the primary coefficient table.
  zi <- result$zero_ind
  if (is.null(zi)) {
    writeLines("zero_ind was NULL (no separate structural-zero indicator object returned).",
               file.path(out_dir,paste0("ANCOMBC2_",h,"_structural_zeros_NOTE.txt")))
  } else {
    zi_df <- as.data.frame(zi)
    if (!"taxon" %in% names(zi_df)) zi_df <- cbind(taxon = rownames(zi_df), zi_df)
    zi_df$Host <- h
    write.csv(zi_df, file.path(out_dir,paste0("ANCOMBC2_",h,"_structural_zeros.csv")),row.names=FALSE)
    zero_rows[[h]] <- zi_df
  }
  results[[h]] <- res_df
  summary_rows[[h]] <- data.frame(
    Host=h, N_samples=ncol(cm), N_Negative=sum(meta_h$Infection=="Negative"),
    N_Positive=sum(meta_h$Infection=="Positive"),
    N_genera_prevalence=nrow(cm), N_primary_FDR=sum(primary), N_robust_FDR=sum(robust),
    stringsAsFactors=FALSE
  )
  cat("Completed host ",h,"; primary FDR=",sum(primary),"; robust FDR=",sum(robust),"\n",sep="")
}

summary_df <- do.call(rbind,summary_rows)
full_df <- do.call(rbind,results)
write.csv(summary_df, file.path(out_dir,"ANCOMBC2_summary_by_host_FINAL.csv"), row.names=FALSE)
write.csv(full_df, file.path(out_dir,"ANCOMBC2_all_hosts_full_results.csv"), row.names=FALSE)

rikenella <- full_df[grepl("(^|__)Rikenella$", full_df$taxon, ignore.case=TRUE),,drop=FALSE]
write.csv(rikenella,file.path(out_dir,"Rikenella_all_hosts.csv"),row.names=FALSE)

sink(file.path(out_dir,"R_sessionInfo.txt"))
print(sessionInfo())
sink()

cat("\nAll analyses finished. Output folder: ",out_dir,"\n",sep="")
print(summary_df)
cat("Rikenella rows written: ",nrow(rikenella),"\n",sep="")
