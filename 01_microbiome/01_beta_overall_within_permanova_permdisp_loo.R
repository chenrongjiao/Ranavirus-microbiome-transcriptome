# 16S beta-diversity analysis using vegan
# Input workbook: Three_species_unified_ASV_matrix_with_metadata.xlsx
# Primary distance: Bray-Curtis on per-sample relative abundance.
# No rarefaction and no Hellinger transformation are applied to the beta-diversity matrix.
# Host_sampling_context is a composite host + actual sampling-site/source factor;
# it does NOT estimate an independent host-species effect or an independent source effect.

suppressPackageStartupMessages({
  library(readxl)
  library(vegan)
  library(ggplot2)
  library(dplyr)
  library(tibble)
})

infile <- "Three_species_unified_ASV_matrix_with_metadata.xlsx"
outdir <- "16S_vegan_results"
dir.create(outdir, showWarnings = FALSE)

# Read and transpose ASV count matrix
asv <- as.data.frame(read_excel(infile, sheet = "ASV_Counts"))
rownames(asv) <- asv$Unified_ASV_ID
asv$Unified_ASV_ID <- NULL
count_mat <- t(as.matrix(asv))
storage.mode(count_mat) <- "numeric"

# Read metadata and align it exactly to count-matrix sample order
meta <- as.data.frame(read_excel(infile, sheet = "Analysis_Metadata"))
rownames(meta) <- meta$Sample_ID
meta <- meta[rownames(count_mat), , drop = FALSE]
stopifnot(identical(rownames(count_mat), rownames(meta)))
stopifnot(nrow(meta) == 28)
stopifnot(!anyNA(meta$Host_sampling_context), !anyNA(meta$MCP_status))

meta$Host_sampling_context <- factor(
  meta$Host_sampling_context,
  levels = c("AS_Dadeng_Field", "QS_Yinshan_Field", "AC_Hailufeng_Market")
)
meta$MCP_status <- factor(meta$MCP_status, levels = c("Negative", "Positive"))
meta$Host_species <- factor(meta$Host_species)

# Relative abundance and Bray-Curtis distance
rel_abund <- decostand(count_mat, method = "total")
bray <- vegdist(rel_abund, method = "bray")
write.csv(as.matrix(bray), file.path(outdir, "Bray_Curtis_distance_matrix.csv"))

# Overall PCoA
pco <- cmdscale(bray, k = 2, eig = TRUE, add = FALSE)
positive_eig <- pco$eig[pco$eig > 0]
axis_pct <- 100 * pco$eig[1:2] / sum(positive_eig)
pco_df <- data.frame(
  Sample_ID = rownames(pco$points),
  PCoA1 = pco$points[, 1],
  PCoA2 = pco$points[, 2]
) %>% left_join(meta %>% rownames_to_column("Sample_ID"), by = "Sample_ID")
write.csv(pco_df, file.path(outdir, "Overall_PCoA_coordinates.csv"), row.names = FALSE)

p <- ggplot(pco_df, aes(PCoA1, PCoA2,
                        colour = Host_sampling_context,
                        shape = MCP_status)) +
  geom_point(size = 3.2, alpha = 0.9) +
  labs(
    x = sprintf("PCoA1 (%.2f%%)", axis_pct[1]),
    y = sprintf("PCoA2 (%.2f%%)", axis_pct[2]),
    colour = "Host-sampling context",
    shape = "MCP-PCR status"
  ) +
  theme_classic(base_size = 12) +
  theme(legend.position = "right")
ggsave(file.path(outdir, "Overall_PCoA.png"), p, width = 8, height = 6, dpi = 300)

# Overall PERMANOVA: marginal tests for context and MCP-PCR status
set.seed(20261212)
perm_overall <- adonis2(
  bray ~ Host_sampling_context + MCP_status,
  data = meta,
  permutations = 9999,
  by = "margin"
)
capture.output(perm_overall, file = file.path(outdir, "Overall_PERMANOVA.txt"))

# Overall multivariate dispersion tests
set.seed(20261212)
bd_context <- betadisper(bray, group = meta$Host_sampling_context, type = "centroid")
bd_context_test <- permutest(bd_context, permutations = 9999)
capture.output(bd_context_test, file = file.path(outdir, "PERMDISP_Host_sampling_context.txt"))

set.seed(20261213)
bd_mcp <- betadisper(bray, group = meta$MCP_status, type = "centroid")
bd_mcp_test <- permutest(bd_mcp, permutations = 9999)
capture.output(bd_mcp_test, file = file.path(outdir, "PERMDISP_MCP_status.txt"))

# Within-host PERMANOVA and dispersion, using the same distance method
within_results <- list()
within_dispersion <- list()
for (sp in levels(meta$Host_species)) {
  idx <- which(meta$Host_species == sp)
  dsub <- as.dist(as.matrix(bray)[idx, idx])
  msub <- droplevels(meta[idx, , drop = FALSE])

  set.seed(20261212)
  a <- adonis2(dsub ~ MCP_status, data = msub, permutations = 9999)
  within_results[[sp]] <- data.frame(
    Host_species = sp,
    F = a$F[1],
    R2 = a$R2[1],
    p = a$`Pr(>F)`[1],
    n = nrow(msub)
  )

  set.seed(20261212)
  bd <- betadisper(dsub, group = msub$MCP_status, type = "centroid")
  bdtest <- permutest(bd, permutations = 9999)
  within_dispersion[[sp]] <- data.frame(
    Host_species = sp,
    F = unname(bdtest$tab[1, "F"]),
    p = unname(bdtest$tab[1, "Pr(>F)"])
  )
}
within_df <- bind_rows(within_results)
within_df$p_Bonferroni <- p.adjust(within_df$p, method = "bonferroni")
write.csv(within_df, file.path(outdir, "Within_host_PERMANOVA.csv"), row.names = FALSE)
write.csv(bind_rows(within_dispersion), file.path(outdir, "Within_host_PERMDISP.csv"), row.names = FALSE)

# Q. shini leave-one-out sensitivity analysis
qs_name <- "Quasipaa shini"
iqs <- which(meta$Host_species == qs_name)
dqs <- as.matrix(bray)[iqs, iqs]
mqs <- droplevels(meta[iqs, , drop = FALSE])
jackknife <- vector("list", length(iqs))

for (i in seq_along(iqs)) {
  keep <- setdiff(seq_along(iqs), i)
  dloo <- as.dist(dqs[keep, keep])
  mloo <- droplevels(mqs[keep, , drop = FALSE])
  set.seed(3000 + i)
  a <- adonis2(dloo ~ MCP_status, data = mloo, permutations = 9999)
  jackknife[[i]] <- data.frame(
    omitted_sample = rownames(mqs)[i],
    F = a$F[1],
    R2 = a$R2[1],
    p = a$`Pr(>F)`[1]
  )
}
write.csv(bind_rows(jackknife), file.path(outdir, "Q_shini_leave_one_out_PERMANOVA.csv"), row.names = FALSE)

write.csv(meta, file.path(outdir, "Analysis_metadata_used.csv"), row.names = TRUE)
message("Completed. Results saved in: ", outdir)
