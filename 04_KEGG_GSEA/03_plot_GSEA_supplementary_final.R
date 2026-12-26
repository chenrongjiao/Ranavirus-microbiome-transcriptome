
suppressPackageStartupMessages({
  library(ggplot2)
  library(fgsea)
  library(patchwork)
  library(scales)
})

root <- Sys.getenv("ROOT")
base <- Sys.getenv("BASE")
audit <- file.path(root, "00_Revision_Audit")
resdir <- file.path(base, "Results_v1")
outdir <- file.path(base, "Supplementary_Figures_Final")

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

gsea <- read.delim(
  file.path(resdir, "GSEA_all_configurations.tsv"),
  colClasses = c(Pathway_ID = "character"),
  check.names = FALSE
)

stopifnot(nrow(gsea) == 1383)

save_fig <- function(p, name, w, h) {

  ggsave(
    file.path(outdir, paste0(name, ".pdf")),
    p, width = w, height = h,
    bg = "white"
  )

  ggsave(
    file.path(outdir, paste0(name, ".png")),
    p, width = w, height = h,
    dpi = 600, bg = "white"
  )

  ggsave(
    file.path(outdir, paste0(name, ".tiff")),
    p, width = w, height = h,
    dpi = 600, compression = "lzw",
    bg = "white"
  )
}

save_table <- function(d, name) {
  write.table(
    d, file.path(outdir, name),
    sep = "\t", quote = TRUE,
    row.names = FALSE
  )
}

# ==================================================
# 1. Four-configuration robustness heatmap
# ==================================================

ids <- c(
  "00564", "04142", "00380",
  "04217", "04110", "03030",
  "04620", "04621", "04622",
  "04623", "04010", "04916"
)

labels <- c(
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

names(labels) <- ids

d <- gsea[gsea$Pathway_ID %in% ids, ]

stopifnot(
  nrow(d) == 144,
  !anyDuplicated(
    d[, c("Species", "Configuration", "Pathway_ID")]
  )
)

d$Host <- factor(
  d$Species,
  levels = c("AS7", "QS", "AC"),
  labels = c("AS", "QS", "AC")
)

d$Pathway <- factor(
  labels[d$Pathway_ID],
  levels = rev(unname(labels))
)

d$Config <- factor(
  d$Configuration,
  levels = c(
    "Primary",
    "Sensitivity_Rank",
    "Sensitivity_Support2",
    "Sensitivity_Intersection"
  ),
  labels = c(
    "Primary",
    "Log2FC",
    "Support2",
    "Intersection"
  )
)

d$Mark <- ifelse(
  d$FDR < 0.05, "**",
  ifelse(d$pval < 0.05, "*", "")
)

d$Label <- paste0(
  sprintf("%.2f", d$NES), d$Mark
)

d$TextColor <- ifelse(
  abs(d$NES) >= 1.5,
  "white", "black"
)

p1 <- ggplot(
  d,
  aes(Config, Pathway, fill = NES)
) +
  geom_tile(
    color = "white", linewidth = 0.6
  ) +
  geom_hline(
    yintercept = c(6.5, 9.5),
    color = "white", linewidth = 1.4
  ) +
  geom_text(
    aes(label = Label, color = TextColor),
    size = 3
  ) +
  scale_color_identity() +
  scale_fill_gradient2(
    low = "#376FA6",
    mid = "#F7F7F7",
    high = "#B64D45",
    midpoint = 0,
    limits = c(-2.2, 2.2),
    oob = scales::squish,
    name = "NES"
  ) +
  facet_grid(. ~ Host) +
  scale_x_discrete(position = "top") +
  labs(
    x = NULL, y = NULL,
    caption = "* Nominal P < 0.05; ** FDR < 0.05"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(
      angle = 45, hjust = 0,
      color = "black"
    ),
    axis.text.y = element_text(color = "black"),
    strip.text = element_text(
      face = "bold", size = 12
    ),
    panel.spacing = grid::unit(0.2, "cm"),
    legend.position = "right"
  )

save_fig(
  p1,
  "Supplementary_GSEA_Robustness",
  14, 6
)

save_table(
  d, "Supplementary_GSEA_Robustness_data.tsv"
)

# ==================================================
# 2. Necroptosis enrichment curves: AS and QS
# ==================================================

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

make_necroptosis <- function(species, label, colour) {

  rank <- read.delim(
    file.path(
      base, "Ranks",
      paste0(species, "_SignedLogP.rnk")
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

  r <- gsea[
    gsea$Species == species &
    gsea$Configuration == "Primary" &
    gsea$Pathway_ID == "04217",
  ]

  stopifnot(nrow(r) == 1)

  genes <- intersect(
    unique(pathways[["04217"]]),
    names(stats)
  )

  stopifnot(length(genes) == r$size)

  p <- plotEnrichment(
    genes, stats, gseaParam = 1
  ) +
    labs(
      title = paste0("Necroptosis in ", label),
      subtitle = sprintf(
        "NES = %.3f; P = %.3g; FDR = %.4f",
        r$NES, r$pval, r$FDR
      ),
      x = "Ranked orthogroups",
      y = "Enrichment score"
    ) +
    scale_x_continuous(
      breaks = c(0, 500, 1000, 1500, 2000, 2392),
      expand = expansion(mult = c(0.02, 0.02))
    ) +
    theme_classic(base_size = 11) +
    theme(
      plot.title = element_text(
        face = "bold", size = 11
      ),
      plot.subtitle = element_text(size = 9)
    )

  for (j in seq_along(p$layers)) {

    geom <- p$layers[[j]]$geom

    if (inherits(geom, "GeomLine") ||
        inherits(geom, "GeomPath")) {

      p$layers[[j]]$aes_params$colour <- colour
      p$layers[[j]]$aes_params$linewidth <- 0.85
    }

    if (inherits(geom, "GeomHline")) {

      p$layers[[j]]$aes_params$colour <- "grey65"
      p$layers[[j]]$aes_params$linewidth <- 0.35
    }
  }

  # Validate complete enrichment curve
  built <- ggplot_build(p)

  for (j in seq_along(p$layers)) {

    geom <- p$layers[[j]]$geom

    if (inherits(geom, "GeomLine") ||
        inherits(geom, "GeomPath")) {

      dd <- built$data[[j]]
      dd <- dd[order(dd$x), ]

      stopifnot(
        min(dd$x) == 0,
        max(dd$x) == length(stats) + 1,
        abs(dd$y[1]) < 1e-8,
        abs(tail(dd$y, 1)) < 1e-8
      )

      cat("\nCurve:", species, "\n")
      print(head(dd[, c("x", "y")], 1))
      print(tail(dd[, c("x", "y")], 1))
    }
  }

  return(p)
}

pAS <- make_necroptosis(
  "AS7", "AS", "#B64D45"
)

pQS <- make_necroptosis(
  "QS", "QS", "#376FA6"
)

p2 <- (pAS | pQS) +
  plot_annotation(tag_levels = "A")

save_fig(
  p2,
  "Supplementary_Necroptosis_AS_QS",
  11, 4.5
)

necro <- gsea[
  gsea$Species %in% c("AS7", "QS") &
  gsea$Pathway_ID == "04217",
]

stopifnot(nrow(necro) == 8)

save_table(
  necro,
  "Supplementary_Necroptosis_data.tsv"
)

# ==================================================
# 3. Copy validated AC tryptophan figure
# ==================================================

src <- file.path(base, "Figure4_Final_v3")

for (ext in c("pdf", "png", "tiff")) {

  f <- paste0("Supplementary_AC_Tryptophan.", ext)

  stopifnot(file.exists(file.path(src, f)))

  stopifnot(
    file.copy(
      file.path(src, f),
      file.path(outdir, f),
      overwrite = TRUE
    )
  )
}

# ==================================================
# 4. Final validation
# ==================================================

cat("\n===== Supplementary figure validation =====\n")
cat("Robustness heatmap cells:", nrow(d), "\n")
cat("Necroptosis configurations:", nrow(necro), "\n")

cat("\nNecroptosis statistics:\n")

print(
  necro[, c(
    "Species", "Configuration",
    "NES", "pval", "FDR"
  )],
  row.names = FALSE
)

cat("\nOutput files:\n")
print(list.files(outdir))

writeLines(
  capture.output(sessionInfo()),
  file.path(outdir, "sessionInfo.txt")
)

cat("\nOutput directory:", outdir, "\n")
cat("PASS: GSEA supplementary figures completed\n")

