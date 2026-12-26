
suppressPackageStartupMessages({
  library(ggplot2)
  library(fgsea)
  library(patchwork)
  library(scales)
})

# ==================================================
# 0. Paths and global settings
# ==================================================

root <- Sys.getenv("ROOT")
audit <- file.path(root, "00_Revision_Audit")

base <- file.path(
  audit, "GSEA_Final_Historical_Analysis"
)

resdir <- file.path(base, "Results_v1")
figdir <- file.path(base, "Figure4_Final_v3")

dir.create(
  figdir, recursive = TRUE,
  showWarnings = FALSE
)

read_tsv <- function(f) {
  stopifnot(file.exists(f))
  read.delim(
    f,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
}

save_data <- function(d, name) {
  write.table(
    d,
    file.path(figdir, name),
    sep = "\t",
    quote = TRUE,
    row.names = FALSE
  )
}

save_fig <- function(p, name, w, h) {

  ggsave(
    file.path(figdir, paste0(name, ".pdf")),
    plot = p,
    width = w, height = h,
    units = "in", bg = "white"
  )

  ggsave(
    file.path(figdir, paste0(name, ".png")),
    plot = p,
    width = w, height = h,
    units = "in", dpi = 600,
    bg = "white"
  )

  ggsave(
    file.path(figdir, paste0(name, ".tiff")),
    plot = p,
    width = w, height = h,
    units = "in", dpi = 600,
    compression = "lzw",
    bg = "white"
  )
}

col_pos <- "#B64D45"
col_neg <- "#376FA6"
col_curve <- "#32846F"

theme_pub <- theme_classic(
  base_size = 10,
  base_family = "sans"
) +
  theme(
    axis.text = element_text(color = "black"),
    axis.title = element_text(color = "black"),
    plot.title = element_text(
      face = "bold", size = 11
    ),
    plot.subtitle = element_text(size = 9),
    legend.title = element_text(size = 9),
    legend.text = element_text(size = 8),
    plot.tag = element_text(
      face = "bold", size = 15
    ),
    plot.margin = margin(8, 8, 8, 8)
  )

# ==================================================
# 1. Figure 4A: AC GO enrichment
# ==================================================

go <- read_tsv(
  file.path(
    audit,
    "AC_GO_Final_Reconstruction",
    "AC_GO_FDR005.tsv"
  )
)

cat("\nGO columns:\n")
print(names(go))

stopifnot(nrow(go) == 5)

go_ids <- c(
  "GO:0004222",
  "GO:0016175",
  "GO:0042554",
  "GO:0006508",
  "GO:0043020"
)

go_labels <- c(
  "Metalloendopeptidase activity",
  "Superoxide-generating\nNADPH oxidase activity",
  "Superoxide anion generation",
  "Proteolysis",
  "NADPH oxidase complex"
)

names(go_labels) <- go_ids

stopifnot(
  all(c("GO_ID", "S", "FDR") %in% names(go)),
  setequal(go$GO_ID, go_ids)
)

go$Term <- go_labels[go$GO_ID]
go$Gene_ratio <- go$S / 68
go$NegLogFDR <- -log10(go$FDR)

go <- go[order(go$FDR), ]

go$Term <- factor(
  go$Term,
  levels = rev(go$Term)
)

pA <- ggplot(
  go,
  aes(
    x = Gene_ratio,
    y = Term,
    size = S,
    color = NegLogFDR
  )
) +
  geom_point() +
  scale_color_gradient(
    low = "#E2B6A9",
    high = "#A92D32",
    name = expression(-log[10](FDR))
  ) +
  scale_size_continuous(
    range = c(3, 8),
    breaks = c(3, 7, 9),
    name = "Gene count"
  ) +
  scale_x_continuous(
    breaks = c(0.04, 0.08, 0.12),
    limits = c(0.025, 0.15)
  ) +
  labs(
    title = "GO enrichment in AC",
    x = "Gene ratio",
    y = NULL
  ) +
  theme_pub +
  theme(
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.y = element_text(size = 9),
    panel.grid.major.y = element_line(
      color = "grey92", linewidth = 0.35
    ),
    legend.position = "right"
  )

save_fig(pA, "Figure4A_GO_AC", 6.5, 4)
save_data(go, "Figure4A_data.tsv")

# ==================================================
# 2. Figure 4B: Primary GSEA heatmap
# ==================================================

gsea <- read.delim(
  file.path(
    resdir, "GSEA_all_configurations.tsv"
  ),
  colClasses = c(Pathway_ID = "character"),
  check.names = FALSE
)

stopifnot(nrow(gsea) == 1383)

ids <- c(
  "00564", "04142", "00380",
  "04217", "04110", "03030",
  "04620", "04621", "04622",
  "04623", "04010", "04916"
)

path_labels <- c(
  "Glycerophospholipid metabolism",
  "Lysosome",
  "Tryptophan metabolism",
  "Necroptosis",
  "Cell cycle",
  "DNA replication",
  "Toll-like receptor signaling",
  "NOD-like receptor signaling",
  "RIG-I-like receptor signaling",
  "Cytosolic DNA-sensing",
  "MAPK signaling",
  "Melanogenesis"
)

names(path_labels) <- ids

primary <- gsea[
  gsea$Configuration == "Primary" &
  gsea$Pathway_ID %in% ids,
]

stopifnot(
  nrow(primary) == 36,
  !anyDuplicated(
    primary[, c("Species", "Pathway_ID")]
  )
)

primary$Host <- factor(
  primary$Species,
  levels = c("AS7", "QS", "AC"),
  labels = c("AS", "QS", "AC")
)

primary$Pathway <- factor(
  path_labels[primary$Pathway_ID],
  levels = rev(unname(path_labels))
)

primary$Mark <- ifelse(
  primary$FDR < 0.05, "**",
  ifelse(primary$pval < 0.05, "*", "")
)

primary$Label <- paste0(
  sprintf("%.2f", primary$NES),
  primary$Mark
)

primary$TextColor <- ifelse(
  abs(primary$NES) >= 1.5,
  "white", "black"
)

pB <- ggplot(
  primary,
  aes(Host, Pathway, fill = NES)
) +
  geom_tile(
    color = "white",
    linewidth = 0.7
  ) +
  geom_hline(
    yintercept = c(6.5, 9.5),
    color = "white", linewidth = 1.4
  ) +
  geom_text(
    aes(
      label = Label,
      color = TextColor
    ),
    size = 3
  ) +
  scale_color_identity() +
  scale_fill_gradient2(
    low = col_neg,
    mid = "#F7F7F7",
    high = col_pos,
    midpoint = 0,
    limits = c(-2.2, 2.2),
    oob = scales::squish,
    breaks = c(-2, -1, 0, 1, 2),
    name = "NES"
  ) +
  scale_x_discrete(position = "top") +
  labs(
    title = "Orthology-restricted KEGG-GSEA",
    x = NULL,
    y = NULL,
    caption = "* Nominal P < 0.05; ** FDR < 0.05"
  ) +
  theme_pub +
  theme(
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    axis.text.x = element_text(
      face = "bold", size = 10
    ),
    axis.text.y = element_text(size = 8),
    plot.caption = element_text(size = 8)
  )

save_fig(pB, "Figure4B_GSEA_heatmap", 7, 5.4)
save_data(primary, "Figure4B_data.tsv")

# ==================================================
# 3. Figure 4C-D: Enrichment curves
# ==================================================

rank <- read.delim(
  file.path(
    base, "Ranks", "AC_SignedLogP.rnk"
  ),
  header = FALSE,
  colClasses = c("character", "numeric")
)

stats <- rank[[2]]
names(stats) <- rank[[1]]

stopifnot(
  length(stats) == 2392,
  !anyDuplicated(names(stats)),
  all(is.finite(stats)),
  all(diff(stats) <= 0)
)

term2gene <- read.delim(
  file.path(
    audit,
    "KEGG_Final_Historical_Mapping",
    "TERM2GENE_Union.tsv"
  ),
  colClasses = "character"
)

pathways <- split(
  term2gene$Orthogroup,
  term2gene$Pathway_ID
)

make_curve <- function(id, stat, species) {

  d <- gsea[
    gsea$Species == species &
    gsea$Configuration == "Primary" &
    gsea$Pathway_ID == id,
  ]

  stopifnot(nrow(d) == 1)

  genes <- intersect(
    unique(pathways[[id]]),
    names(stat)
  )

  stopifnot(length(genes) == d$size)

  p <- plotEnrichment(
    genes,
    stat,
    gseaParam = 1
  ) +
    labs(
      title = d$Pathway_Name,
      subtitle = sprintf(
        "NES = %.3f; FDR = %.4f",
        d$NES, d$FDR
      ),
      x = "Ranked orthogroups",
      y = "Enrichment score"
    ) +
    theme_pub

  # Modify existing fgsea layers without changing data
  for (j in seq_along(p$layers)) {

    layer <- p$layers[[j]]

    if (inherits(layer$geom, "GeomLine") ||
        inherits(layer$geom, "GeomPath")) {

      p$layers[[j]]$aes_params$colour <- "#32846F"
      p$layers[[j]]$aes_params$linewidth <- 0.85
    }

    if (inherits(layer$geom, "GeomHline")) {

      p$layers[[j]]$aes_params$colour <- "grey65"
      p$layers[[j]]$aes_params$linewidth <- 0.35
    }
  }

  p <- p +
    scale_x_continuous(
      breaks = c(0, 500, 1000, 1500, 2000, 2392),
      expand = expansion(mult = c(0.02, 0.02))
    )

  # Inspect actual enrichment curve coordinates
  built <- ggplot_build(p)

  for (j in seq_along(p$layers)) {

    if (inherits(p$layers[[j]]$geom, "GeomLine") ||
        inherits(p$layers[[j]]$geom, "GeomPath")) {

      dd <- built$data[[j]]
      dd <- dd[order(dd$x), ]

      cat("\nCurve:", id, "\n")
      cat("X range:", range(dd$x, na.rm = TRUE), "\n")
      cat("First and last coordinates:\n")

      print(head(dd[, c("x", "y")], 2))
      print(tail(dd[, c("x", "y")], 2))
    }
  }

  p
}

pC <- make_curve("00564", stats, "AC")
pD <- make_curve("04142", stats, "AC")

save_fig(
  pC,
  "Figure4C_Glycerophospholipid",
  5.8, 4
)

save_fig(
  pD,
  "Figure4D_Lysosome",
  5.8, 4
)

# Also save the third significant pathway
p_tryptophan <- make_curve(
  "00380", stats, "AC"
)

save_fig(
  p_tryptophan,
  "Supplementary_AC_Tryptophan",
  5.8, 4
)

save_data(
  gsea[
    gsea$Species == "AC" &
    gsea$Configuration == "Primary" &
    gsea$Pathway_ID %in%
      c("00564", "04142", "00380"),
  ],
  "Figure4CD_curve_statistics.tsv"
)

# ==================================================
# 4. Figure 4E: Shared leading-edge genes
# ==================================================

core <- read.delim(
  file.path(
    resdir,
    "KO_Function_Audit",
    "AC_core_genes_verified_KO.tsv"
  ),
  colClasses = c(Pathway_ID = "character"),
  check.names = FALSE
)

stopifnot(
  length(unique(core$AC_gene_ID)) == 29
)

core <- core[
  core$Pathway_ID %in% c(
    "00564", "04142",
    "04620", "04621", "04622"
  ),
]

stopifnot(
  all(core$AC_KO_supports_pathway)
)

core$Module <- ifelse(
  core$Pathway_ID == "00564",
  "Glycerophospholipid metabolism",
  ifelse(
    core$Pathway_ID == "04142",
    "Lysosome",
    "Innate immune signaling"
  )
)

# Deduplicate shared immune genes
core <- core[
  !duplicated(
    core[, c("Module", "AC_gene_ID")]
  ),
]

stopifnot(
  nrow(core) == 25,
  length(unique(core$AC_gene_ID)) == 25
)

# KO-based display names
# Preserve original IDs for conflicting annotation

gene_labels <- c(
  K15728 = "LPIN",
  K13506 = "GPAT3/4",
  K16860 = "PLD3/4",
  K13512 = "LPCAT4",
  K08729 = "PTDSS1",
  K00901 = "DGK",
  K01217 = "IDUA",
  K12384 = "SCARB2",
  K02154 = "ATP6V0A",
  K01195 = "GUSB",
  K01189 = "GLA",
  K01136 = "IDS",
  K01134 = "ARSA",
  K01204 = "NAGA",
  K01363 = "CTSB",
  K01279 = "TPP1",
  K12386 = "CTNS",
  K10030 = "CXCL8",
  K02580 = "NFKB1",
  K00922 = "PIK3C family",
  K04735 = "RELA",
  K20910 = "AB205_0025000",
  K11859 = "TNFAIP3",
  K16060 = "BIRC2/3",
  K12799 = "PYCARD"
)

core$Gene <- unname(
  gene_labels[core$KO_ID]
)

stopifnot(
  !anyNA(core$Gene),
  !anyDuplicated(core$Gene)
)

core$Module <- factor(
  core$Module,
  levels = c(
    "Glycerophospholipid metabolism",
    "Lysosome",
    "Innate immune signaling"
  )
)

core$Direction <- ifelse(
  core$AC_log2FC > 0,
  "Positive", "Negative"
)

core$Significance <- ifelse(
  core$AC_FDR < 0.05,
  "FDR < 0.05",
  "FDR >= 0.05"
)

core <- core[order(
  core$Module,
  -abs(core$AC_log2FC)
), ]

core$Gene <- factor(
  core$Gene,
  levels = rev(core$Gene)
)

pE <- ggplot(
  core,
  aes(
    x = AC_log2FC,
    y = Gene,
    color = Direction
  )
) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    linewidth = 0.4,
    color = "grey55"
  ) +
  geom_segment(
    aes(
      x = 0,
      xend = AC_log2FC,
      yend = Gene
    ),
    linewidth = 0.65
  ) +
  geom_point(
    aes(shape = Significance),
    size = 2.8,
    stroke = 0.9
  ) +
  scale_shape_manual(
    values = c(
      "FDR < 0.05" = 19,
      "FDR >= 0.05" = 1
    ),
    name = "Gene FDR"
  ) +
  scale_color_manual(
    values = c(
      Positive = col_pos,
      Negative = col_neg
    ),
    guide = "none"
  ) +
  scale_x_continuous(
    limits = c(-4.4, 2.3),
    breaks = c(-4, -2, 0, 2)
  ) +
  facet_wrap(
    ~Module,
    nrow = 1,
    scales = "free_y"
  ) +
  labs(
    title = "Shared leading-edge genes in AC",
    x = expression(log[2]~fold~change),
    y = NULL
  ) +
  theme_pub +
  theme(
    strip.background = element_rect(
      fill = "#F2F2F2",
      color = NA
    ),
    strip.text = element_text(
      face = "bold",
      size = 9
    ),
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.y = element_text(size = 9),
    legend.position = "bottom",
    panel.spacing = grid::unit(0.5, "cm")
  )

save_fig(
  pE,
  "Figure4E_Leading_edge_genes",
  12, 4.8
)

save_data(core, "Figure4E_data.tsv")

# ==================================================
# 5. Assemble final Figure 4
# ==================================================

layout <- "
AABB
AABB
CCDD
EEEE
EEEE
"

combined <- (
  pA + pB + pC + pD + pE
) +
  plot_layout(
    design = layout,
    heights = c(
      1.0, 1.0, 1.65, 1.05, 1.05
    )
  ) +
  plot_annotation(
    tag_levels = "A"
  ) &
  theme(
    plot.tag = element_text(
      face = "bold", size = 16
    )
  )

save_fig(
  combined,
  "Figure4_Final_Combined",
  13.5, 13.5
)

# ==================================================
# 6. Validation
# ==================================================

cat("\n===== Figure 4 validation =====\n")

cat("Panel A GO terms:", nrow(go), "\n")
cat("Panel B heatmap cells:", nrow(primary), "\n")
cat("Panel C-D enrichment curves: 2\n")
cat("Panel E genes:", nrow(core), "\n")

cat("\nPanel E module counts:\n")
print(table(core$Module))

cat("\nPanel E gene-level FDR < 0.05:\n")

print(
  core[
    core$AC_FDR < 0.05,
    c(
      "AC_gene_ID", "Gene",
      "AC_log2FC", "AC_FDR"
    )
  ],
  row.names = FALSE
)

cat("\nOutput files:\n")
print(list.files(figdir))

writeLines(
  capture.output(sessionInfo()),
  file.path(figdir, "Figure4_sessionInfo.txt")
)

cat("\nOutput directory:", figdir, "\n")
cat("PASS: Figure 4 completed\n")

