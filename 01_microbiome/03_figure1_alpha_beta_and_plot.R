# ======================================================================
# FIGURE 1 (A-F): three-host alpha + within-host beta diversity
# Input: same verified unified ASV counts and analysis metadata as beta model.
# A-C: alpha diversity on ONE reproducible rarefaction to 30,000 reads/sample.
# D-F: independently computed within-host PCoA on UNRAREFIED relative ASV
#      abundances and Bray-Curtis distances, as in final beta analysis.
# ======================================================================

needed <- c("readxl", "vegan", "ggplot2")
missing <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Missing R packages: ", paste(missing, collapse=", "))
suppressPackageStartupMessages({
  library(readxl)
  library(vegan)
  library(ggplot2)
})

input_file <- "Three_species_unified_ASV_matrix_with_metadata.xlsx"
results_root <- "16S_vegan_results"
output_dir <- file.path(results_root, "Figure1_final")
stopifnot(file.exists(input_file))
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# --------------------- Parameters / reproducibility --------------------
RAREFACTION_DEPTH <- 30000L     # all 28 samples have >= 32,242 counts
RANDOM_SEED <- 20261213L
sp_names <- c("Amolops sinensis", "Quasipaa shini", "Aquarana catesbeiana")
sp_abbr  <- c("A. sinensis", "Q. shini", "A. catesbeiana")
sp_codes <- c("AS", "QS", "AC")
expected_n <- c(8L, 10L, 10L)
cols <- c("Negative" = "#0072B2", "Positive" = "#D55E00")
shapes <- c("Negative" = 16, "Positive" = 17)
metrics <- c("Chao1", "Observed ASVs", "Shannon", "Simpson")

# --------------------- 1. Read and validate inputs ----------------------
df <- as.data.frame(readxl::read_excel(input_file, sheet = "ASV_Counts"),
                    check.names = FALSE)
if (!"Unified_ASV_ID" %in% names(df)) stop("Missing Unified_ASV_ID")
if (anyDuplicated(df$Unified_ASV_ID)) stop("Duplicated unified ASV IDs")
rownames(df) <- df$Unified_ASV_ID
df$Unified_ASV_ID <- NULL
counts <- t(as.matrix(df))  # samples x ASVs
storage.mode(counts) <- "numeric"
if (anyNA(counts) || any(!is.finite(counts)) || any(counts < 0))
  stop("Invalid sample count values")
if (any(abs(counts - round(counts)) > 1e-8))
  stop("ASV counts must be raw whole-number counts")
if (anyDuplicated(rownames(counts))) stop("Duplicated count matrix sample IDs")

meta <- as.data.frame(readxl::read_excel(input_file,
                           sheet = "Analysis_Metadata"), check.names = FALSE)
required <- c("Sample_ID", "Host_species", "MCP_status")
if (!all(required %in% names(meta))) stop("Metadata fields missing")
if (anyDuplicated(meta$Sample_ID)) stop("Duplicated metadata sample IDs")
rownames(meta) <- meta$Sample_ID
if (!setequal(rownames(counts), rownames(meta)))
  stop("ASV counts and analysis metadata sample IDs differ")
meta <- meta[rownames(counts), , drop = FALSE]
meta$MCP_status <- factor(trimws(as.character(meta$MCP_status)),
                          levels = c("Negative", "Positive"))
if (anyNA(meta$MCP_status)) stop("Invalid MCP status in metadata")
if (nrow(counts) != 28L) stop("Expected 28 samples")
if (!setequal(unique(as.character(meta$Host_species)), sp_names))
  stop("Host species names unexpectedly differ")

raw_depths <- rowSums(counts)
if (any(raw_depths < RAREFACTION_DEPTH)) {
  stop("Some sample depths below rarefaction depth: ",
       paste(names(raw_depths)[raw_depths < RAREFACTION_DEPTH], collapse = ", "))
}

# --------------------- 2. Calculate alpha diversity --------------------
# ONE subsample per sample without replacement, with fixed random seed.
# This differs from the FINAL beta distance method by design.
set.seed(RANDOM_SEED)
rare <- vegan::rrarefy(counts, sample = RAREFACTION_DEPTH)
stopifnot(identical(rownames(rare), rownames(counts)))
stopifnot(all(rowSums(rare) == RAREFACTION_DEPTH))

est <- vegan::estimateR(rare) # rows: S.obs, S.chao1 ... ; columns: samples
if (!("S.chao1" %in% rownames(est))) stop("vegan estimateR lacks Chao1")
if (!setequal(colnames(est), rownames(rare)))
  stop("Chao1 estimate sample names do not match")

alpha_wide <- data.frame(
  Sample_ID = rownames(rare),
  Host_species = as.character(meta$Host_species),
  MCP_status = meta$MCP_status,
  Reads_before_rarefaction = as.numeric(raw_depths),
  Reads_after_rarefaction = as.numeric(rowSums(rare)),
  Chao1 = as.numeric(est["S.chao1", rownames(rare)]),
  Observed_ASVs = as.numeric(vegan::specnumber(rare)),
  Shannon = as.numeric(vegan::diversity(rare, index = "shannon")),
  Simpson = as.numeric(vegan::diversity(rare, index = "simpson")),
  stringsAsFactors = FALSE
)
if (anyNA(alpha_wide[, c("Chao1", "Observed_ASVs", "Shannon", "Simpson")]))
  stop("Missing alpha diversity index values")

map_metric_to_col <- c("Chao1" = "Chao1", "Observed ASVs" = "Observed_ASVs",
                       "Shannon" = "Shannon", "Simpson" = "Simpson")
alpha_long <- do.call(rbind, lapply(names(map_metric_to_col), function(metric) {
  data.frame(Sample_ID = alpha_wide$Sample_ID,
             Host_species = alpha_wide$Host_species,
             MCP_status = alpha_wide$MCP_status,
             Metric = metric,
             Value = alpha_wide[[map_metric_to_col[[metric]]]],
             stringsAsFactors = FALSE)
}))
alpha_long$Metric <- factor(alpha_long$Metric, levels = metrics)
alpha_long$MCP_status <- factor(alpha_long$MCP_status,
                                levels = c("Negative", "Positive"))

# 12 tests (4 alpha metrics x 3 hosts); one BH family across all 12.
alpha_tests <- do.call(rbind, lapply(seq_along(sp_names), function(i) {
  sp <- sp_names[i]
  do.call(rbind, lapply(metrics, function(metric) {
    d <- alpha_long[alpha_long$Host_species == sp &
                     alpha_long$Metric == metric, , drop = FALSE]
    neg <- d$Value[d$MCP_status == "Negative"]
    pos <- d$Value[d$MCP_status == "Positive"]
    if (length(neg) < 2L || length(pos) < 2L)
      stop("Insufficient samples in alpha group: ", sp)
    wt <- suppressWarnings(stats::wilcox.test(
      neg, pos, alternative = "two.sided", exact = FALSE,
      correct = TRUE, conf.int = FALSE
    ))
    data.frame(Host_species = sp, Metric = metric,
               N_Negative = length(neg), N_Positive = length(pos),
               Median_Negative = median(neg), Median_Positive = median(pos),
               Wilcoxon_W = as.numeric(wt$statistic),
               P_unadjusted = wt$p.value, stringsAsFactors = FALSE)
  }))
}))
alpha_tests$P_BH_across_12 <- stats::p.adjust(alpha_tests$P_unadjusted,
                                               method = "BH")
if (nrow(alpha_tests) != 12L) stop("Expected exactly 12 alpha tests")

write.csv(alpha_wide, file.path(output_dir, "Alpha_diversity_per_sample_30000.csv"),
          row.names = FALSE)
write.csv(alpha_tests, file.path(output_dir, "Alpha_diversity_12_Wilcoxon_BH.csv"),
          row.names = FALSE)
write.csv(data.frame(Sample_ID=rownames(rare), Original_count=raw_depths,
                     Rarefied_count=rowSums(rare)),
          file.path(output_dir, "Alpha_depth_quality_check.csv"),
          row.names = FALSE)

# --------------------- 3. Make host-specific alpha panels --------------
make_alpha_plot <- function(index) {
  sp <- sp_names[index]
  d <- alpha_long[alpha_long$Host_species == sp, , drop = FALSE]
  st <- alpha_tests[alpha_tests$Host_species == sp, , drop = FALSE]
  st <- st[match(metrics, st$Metric), , drop = FALSE]
  facet_titles <- setNames(
    paste0(metrics, "  (q = ", sprintf("%.3f", st$P_BH_across_12), ")"),
    metrics)
  ggplot(d, aes(x = MCP_status, y = Value, color = MCP_status)) +
    geom_boxplot(width = 0.56, linewidth = 0.43, outlier.shape = NA) +
    geom_point(position = position_jitter(width = 0.10, height = 0,
                                          seed = RANDOM_SEED),
               size = 2.0, alpha = 0.95) +
    facet_wrap(~ Metric, ncol = 2, scales = "free_y",
               labeller = as_labeller(facet_titles)) +
    scale_color_manual(values = cols, drop = FALSE) +
    scale_x_discrete(labels = c("Negative" = "Neg", "Positive" = "Pos")) +
    scale_y_continuous(expand = expansion(mult = c(0.06, 0.12))) +
    labs(title = paste0(LETTERS[index], "  ", sp_abbr[index]),
         x = NULL, y = NULL) +
    theme_bw(base_size = 9.3) +
    theme(
      plot.title = element_text(size = 13, face = "bold", margin = margin(b = 6)),
      strip.text = element_text(size = 8.2, face = "bold"),
      strip.background = element_rect(fill = "grey95", colour = "grey80"),
      legend.position = "none",
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      axis.text = element_text(size = 8.2),
      plot.margin = margin(6, 6, 6, 6)
    )
}

# --------------------- 4. Independently replot within-host PCoA --------
stats_file <- file.path(results_root, "Within_host_PERMANOVA.csv")
if (!file.exists(stats_file))
  stop("Missing verified beta statistics: ", stats_file)
stats_beta <- read.csv(stats_file, stringsAsFactors = FALSE)
if (!all(c("Host_species", "R2", "P", "P_Bonferroni") %in% names(stats_beta)))
  stop("Unexpected columns in Within_host_PERMANOVA.csv")
old_dm_file <- file.path(results_root, "Bray_Curtis_distance_matrix.csv")
if (!file.exists(old_dm_file))
  stop("Missing verified original Bray distance matrix: ", old_dm_file)
old_dm <- as.matrix(read.csv(old_dm_file, row.names = 1,
                               check.names = FALSE))
if (!setequal(rownames(old_dm), rownames(counts)))
  stop("Previous Bray distance matrix samples differ")

make_beta_plot <- function(index) {
  sp <- sp_names[index]
  ids <- rownames(meta)[as.character(meta$Host_species) == sp]
  if (length(ids) != expected_n[index]) stop("Unexpected n for host: ", sp)
  csub <- counts[ids, , drop = FALSE]
  rsub <- vegan::decostand(csub, "total")
  bray <- vegan::vegdist(rsub, method = "bray")
  err <- max(abs(as.matrix(bray) - old_dm[ids, ids]))
  if (err > 1e-8) stop("Beta distance mismatch for ", sp, "; max error ", err)
  pc <- stats::cmdscale(bray, eig = TRUE, k = 2, add = FALSE)
  pos_eig <- pc$eig[pc$eig > 1e-10]
  if (length(pos_eig) < 2) stop("Insufficient positive PCoA axes for ", sp)
  pct <- 100 * pc$eig[1:2] / sum(pos_eig)
  coord <- data.frame(Sample_ID = ids, Host_species = sp,
                      MCP_status = meta[ids, "MCP_status"],
                      PCoA1 = pc$points[, 1], PCoA2 = pc$points[, 2],
                      stringsAsFactors = FALSE)
  coord_list[[sp_codes[index]]] <<- coord
  sb <- stats_beta[stats_beta$Host_species == sp, , drop = FALSE]
  if (nrow(sb) != 1) stop("Cannot match beta stats for ", sp)
  sum_beta_list[[sp_codes[index]]] <<- data.frame(
    Host_species = sp, N = length(ids), PCoA1_percent = pct[1],
    PCoA2_percent = pct[2], PERMANOVA_R2 = sb$R2,
    PERMANOVA_P = sb$P, PERMANOVA_P_Bonferroni = sb$P_Bonferroni,
    Bray_distance_max_difference = err
  )
  ggplot(coord, aes(PCoA1, PCoA2, color = MCP_status,
                     shape = MCP_status)) +
    geom_hline(yintercept = 0, linewidth = 0.32, color = "grey86") +
    geom_vline(xintercept = 0, linewidth = 0.32, color = "grey86") +
    geom_point(size = 3.0, alpha = 0.97) +
    scale_color_manual(values = cols, drop = FALSE) +
    scale_shape_manual(values = shapes, drop = FALSE) +
    scale_x_continuous(expand = expansion(mult = 0.14)) +
    scale_y_continuous(expand = expansion(mult = 0.14)) +
    coord_equal() +
    labs(title = paste0(LETTERS[index+3L], "  ", sp_abbr[index]),
         subtitle = sprintf("PERMANOVA R² = %.3f  |  adjusted P = %.3f",
                            sb$R2, sb$P_Bonferroni),
         x = sprintf("PCoA1 (%.1f%%)", pct[1]),
         y = sprintf("PCoA2 (%.1f%%)", pct[2]),
         color = "MCP-PCR status", shape = "MCP-PCR status") +
    theme_classic(base_size = 10) +
    theme(plot.title = element_text(size = 13, face = "bold"),
          plot.subtitle = element_text(size = 8.3),
          legend.position = if (index == 3) "bottom" else "none",
          legend.title = element_blank(),
          legend.text = element_text(size = 8.3),
          axis.title = element_text(size = 9.5),
          panel.border = element_rect(colour = "grey55", fill = NA, linewidth = .3),
          plot.margin = margin(6, 6, 6, 6))
}

coord_list <- list()
sum_beta_list <- list()
alpha_plots <- lapply(seq_along(sp_names), make_alpha_plot)
beta_plots <- lapply(seq_along(sp_names), make_beta_plot)

# --------------------- 5. Publication figures --------------------------
for (i in seq_along(sp_names)) {
  ggplot2::ggsave(file.path(output_dir, paste0("Figure1_", LETTERS[i],
                                               "_Alpha_", sp_codes[i], ".png")),
                  alpha_plots[[i]], width = 5.5, height = 5.2, dpi = 400,
                  bg = "white")
  ggplot2::ggsave(file.path(output_dir, paste0("Figure1_", LETTERS[i],
                                               "_Alpha_", sp_codes[i], ".pdf")),
                  alpha_plots[[i]], width = 5.5, height = 5.2)
  ggplot2::ggsave(file.path(output_dir, paste0("Figure1_", LETTERS[i+3],
                                               "_PCoA_", sp_codes[i], ".png")),
                  beta_plots[[i]], width = 5.5, height = 5.0, dpi = 400,
                  bg = "white")
  ggplot2::ggsave(file.path(output_dir, paste0("Figure1_", LETTERS[i+3],
                                               "_PCoA_", sp_codes[i], ".pdf")),
                  beta_plots[[i]], width = 5.5, height = 5.0)
}

plot_six <- function() {
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(
    nrow = 2, ncol = 3,
    heights = grid::unit(c(1.1, 1), "null"),
    widths = grid::unit(c(1, 1, 1), "null"))))
  for (i in seq_along(sp_names)) {
    print(alpha_plots[[i]],
          vp = grid::viewport(layout.pos.row=1, layout.pos.col=i),
          newpage=FALSE)
    print(beta_plots[[i]],
          vp = grid::viewport(layout.pos.row=2, layout.pos.col=i),
          newpage=FALSE)
  }
  grid::popViewport()
}

grDevices::png(filename = file.path(output_dir, "Figure1_ABCDEF_FINAL.png"),
               width = 5100, height = 3400, res = 300, bg = "white")
plot_six()
grDevices::dev.off()

grDevices::pdf(file = file.path(output_dir, "Figure1_ABCDEF_FINAL.pdf"),
               width = 17, height = 11.33, onefile = FALSE,
               useDingbats = FALSE)
plot_six()
grDevices::dev.off()

write.csv(do.call(rbind, sum_beta_list),
          file.path(output_dir, "Beta_PCoA_within_host_summary.csv"),
          row.names=FALSE)
write.csv(do.call(rbind, coord_list),
          file.path(output_dir, "Beta_PCoA_within_host_coordinates.csv"),
          row.names=FALSE)

writeLines(c(
  "FINAL FIGURE 1: A-C alpha, D-F within-host PCoA",
  paste0("All 28 samples retained: AS=8, QS=10, AC=10."),
  paste0("Alpha: raw ASV counts -> rrarefy to ", RAREFACTION_DEPTH,
         " reads/sample (one subsample; set.seed(", RANDOM_SEED,
         ")) -> vegan::estimateR [Chao1], specnumber [Observed ASVs],",
         " vegan::diversity(index=shannon/simpson)."),
  "Alpha tests: two-sided Wilcoxon rank-sum (exact=FALSE, continuity correction=TRUE);",
  "BH correction across 4 indices * 3 species = 12 comparisons; plot facet labels show q values.",
  "Beta: UNRAREFIED raw ASV counts -> within-sample relative abundance ->",
  "Bray-Curtis -> independently compute PCoA in each species, with cmdscale(add=FALSE).",
  "PCoA percentages use positive eigenvalues as denominator, matching prior plot.",
  "Beta distances are independently verified against prior full 28x28 distance matrix.",
  "PERMANOVA R2 and Bonferroni P are read from existing verified results, not re-estimated.",
  "Figure is based on final consistent methods; alpha and beta intentionally differ in preprocessing.",
  "Alphas recalculated with rarefaction depth 30,000; values MAY differ from earlier figure."
), file.path(output_dir, "METHODS_AND_QC.txt"))

cat("COMPLETED FIGURE 1 A-F\n")
cat("Input samples:", nrow(counts), " | min original count:", min(raw_depths),
    "| alpha rarefaction depth:", RAREFACTION_DEPTH, "\n")
cat("Alpha BH results:\n"); print(alpha_tests)
cat("Figure directory:", normalizePath(output_dir), "\n")
