
library(ggplot2)
library(readxl)

root <- Sys.getenv("ROOT")
audit <- Sys.getenv("AUDIT")
out <- Sys.getenv("OUTDIR")

# ==================================================
# 1. 读取最终标准化GO统计结果
# ==================================================

read_go <- function(sp) {

  d <- read.delim(
    file.path(
      out,
      paste0(sp, "_GO_standardized.tsv")
    ),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  stopifnot(!anyDuplicated(d$GO_ID))

  d
}

AS <- read_go("AS")
QS <- read_go("QS")
AC <- read_go("AC")

# ==================================================
# 2. 读取公司原始GO贡献基因文件
# ==================================================

ASdir <- file.path(
  root,
  "Summary-AS/8_differential_expression/COND1",
  "AS1_vs_AS2/GO_Enrichment"
)

QSdir <- file.path(
  root,
  "summary/8_differential_expression/COND1",
  "LC_shini_vs_LC1_shini/GO_Enrichment"
)

ACdir <- file.path(
  root,
  "Reanalysis_result/Reanalysis_result",
  "3.DiffExpression/RC_VS_RC1/1_GO_Enrichment"
)

ASgene <- as.data.frame(
  read_excel(
    file.path(
      ASdir,
      "AS1_vs_AS2_GO_enrichment_gene.xlsx"
    )
  )
)

QSgene <- as.data.frame(
  read_excel(
    file.path(
      QSdir,
      "LC_shini_vs_LC1_shini_GO_enrichment_gene.xlsx"
    )
  )
)

ACgene <- as.data.frame(
  read_excel(
    file.path(
      ACdir,
      "RC_VS_RC1.GO_Enrichment_gene.xlsx"
    )
  )
)

QSterm <- as.data.frame(
  read_excel(
    file.path(
      QSdir,
      "LC_shini_vs_LC1_shini_GO_enrichment.xlsx"
    )
  )
)

# 补齐QS的GO名称
QS$GO_Term <- QSterm$GO_Term[
  match(QS$GO_ID, QSterm$GO_ID)
]

# ==================================================
# 3. 确定最终展示条目
# ==================================================

AS_ids <- c(
  "GO:0005525",
  "GO:0016459",
  "GO:0002485",
  "GO:0045087",
  "GO:0006955",
  "GO:0006879",
  "GO:0051015",
  "GO:0007017"
)

QS_names <- c(
  "Structural molecule activity",
  "Apicolateral plasma membrane",
  "Serine-type endopeptidase activity",
  "Intermediate filament",
  "Bicellular tight junction",
  "Integral component of plasma membrane"
)

AC_ids <- c(
  "GO:0004222",
  "GO:0016175",
  "GO:0042554",
  "GO:0006508",
  "GO:0043020",
  "GO:0019221",
  "GO:0031012",
  "GO:0007169"
)

# AS和AC按GO ID匹配
ASplot <- AS[
  match(AS_ids, AS$GO_ID),
]

ACplot <- AC[
  match(AC_ids, AC$GO_ID),
]

# QS按公司原始GO名称匹配
QSplot <- QS[
  match(
    tolower(QS_names),
    tolower(trimws(QS$GO_Term))
  ),
]

stopifnot(
  nrow(ASplot) == 8,
  nrow(QSplot) == 6,
  nrow(ACplot) == 8,
  !anyNA(ASplot$GO_ID),
  !anyNA(QSplot$GO_ID),
  !anyNA(ACplot$GO_ID)
)

# ==================================================
# 4. 核对贡献基因及表达方向
# ==================================================

add_direction <- function(d, genes, id_col, fc_col) {

  stopifnot(
    all(c("GO_ID", id_col, fc_col) %in% names(genes))
  )

  d$Up <- 0L
  d$Down <- 0L
  d$Direction <- ""
  d$Gene_IDs <- ""

  for (i in seq_len(nrow(d))) {

    g <- genes[
      !is.na(genes$GO_ID) &
      genes$GO_ID == d$GO_ID[i],
    ]

    g <- g[
      !duplicated(g[[id_col]]),
    ]

    fc <- as.numeric(g[[fc_col]])

    if (nrow(g) != d$S[i]) {
      stop(
        "贡献基因数量不一致: ",
        d$Species[i], " ",
        d$GO_ID[i],
        " expected=", d$S[i],
        " observed=", nrow(g)
      )
    }

    stopifnot(
      all(is.finite(fc)),
      all(fc != 0)
    )

    d$Up[i] <- sum(fc > 0)
    d$Down[i] <- sum(fc < 0)

    d$Direction[i] <-
      if (all(fc > 0)) {
        "Up"
      } else if (all(fc < 0)) {
        "Down"
      } else {
        "Mixed"
      }

    d$Gene_IDs[i] <- paste(
      g[[id_col]],
      collapse = ";"
    )
  }

  d
}

ASplot <- add_direction(
  ASplot, ASgene,
  "Gene_ID", "log2FC"
)

QSplot <- add_direction(
  QSplot, QSgene,
  "Gene_ID", "log2FC"
)

ACplot <- add_direction(
  ACplot, ACgene,
  "gene_id", "log2(fc)"
)

# ==================================================
# 5. 合并三个物种
# ==================================================

plotdata <- rbind(
  ASplot,
  QSplot,
  ACplot
)

stopifnot(
  nrow(plotdata) == 22,
  all(plotdata$P < 0.05),
  all(plotdata$S >= 2),
  sum(plotdata$FDR < 0.05) == 5
)

plotdata$Species <- factor(
  plotdata$Species,
  levels = c("AS", "QS", "AC")
)

plotdata$Direction <- factor(
  plotdata$Direction,
  levels = c("Up", "Down", "Mixed")
)

plotdata$GeneRatio <-
  plotdata$S / plotdata$TS

plotdata$logP <-
  -log10(plotdata$P)

plotdata$Significance <- ifelse(
  plotdata$FDR < 0.05,
  "*",
  ""
)

# ==================================================
# 6. GO名称换行及排序
# ==================================================

wrap_text <- function(x, width = 48) {
  vapply(
    x,
    function(s) {
      paste(
        strwrap(s, width = width),
        collapse = "\n"
      )
    },
    character(1)
  )
}

plotdata$Label <- paste0(
  plotdata$GO_Term,
  plotdata$Significance
)

plotdata$Label <- wrap_text(
  plotdata$Label,
  width = 48
)

# 为每个物种建立独立的GO标签
plotdata$Plot_ID <- paste(
  plotdata$Species,
  plotdata$GO_ID,
  sep = "__"
)

plotdata <- plotdata[
  order(
    plotdata$Species,
    plotdata$P
  ),
]

plotdata$Plot_ID <- factor(
  plotdata$Plot_ID,
  levels = rev(plotdata$Plot_ID)
)

labels <- setNames(
  plotdata$Label,
  as.character(plotdata$Plot_ID)
)

# ==================================================
# 7. 绘制补充图
# ==================================================

p <- ggplot(
  plotdata,
  aes(
    x = GeneRatio,
    y = Plot_ID
  )
) +

  geom_point(
    aes(
      size = S,
      fill = logP,
      shape = Direction
    ),
    colour = "grey25",
    stroke = 0.35,
    alpha = 0.95
  ) +

  facet_grid(
    Species ~ .,
    scales = "free_y",
    space = "free_y",
    switch = "y"
  ) +

  scale_y_discrete(
    labels = labels
  ) +

  scale_shape_manual(
    name = "Direction",
    values = c(
      Up = 24,
      Down = 25,
      Mixed = 21
    ),
    drop = FALSE
  ) +

  scale_fill_gradientn(
    name = expression(-log[10](italic(P))),
    colours = c(
      "#4575B4",
      "#91BFDB",
      "#FFFFBF",
      "#FDAE61",
      "#D73027"
    )
  ) +

  scale_size_area(
    name = "Gene count",
    max_size = 7.5,
    breaks = c(2, 3, 4, 6, 9)
  ) +

  scale_x_continuous(
    breaks = seq(0, 0.16, 0.04),
    limits = c(0, 0.165),
    expand = expansion(
      mult = c(0, 0.02)
    )
  ) +

  labs(
    x = "Gene ratio",
    y = NULL
  ) +

  guides(
    fill = guide_colourbar(
      order = 1,
      barheight = grid::unit(32, "mm")
    ),
    size = guide_legend(
      order = 2,
      override.aes = list(
        shape = 21,
        fill = "grey70"
      )
    ),
    shape = guide_legend(
      order = 3,
      override.aes = list(
        size = 4,
        fill = "grey70"
      )
    )
  ) +

  theme_bw(
    base_size = 11
  ) +

  theme(
    text = element_text(
      family = "sans",
      colour = "black"
    ),

    axis.text.y = element_text(
      size = 10,
      colour = "black",
      lineheight = 0.95
    ),

    axis.text.x = element_text(
      size = 10,
      colour = "black"
    ),

    axis.title.x = element_text(
      size = 12
    ),

    panel.grid.major.x = element_line(
      colour = "grey90",
      linewidth = 0.35
    ),

    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),

    panel.border = element_rect(
      colour = "black",
      fill = NA,
      linewidth = 0.5
    ),

    strip.background = element_rect(
      fill = "grey95",
      colour = "black",
      linewidth = 0.5
    ),

    strip.text.y.left = element_text(
      angle = 0,
      face = "bold",
      size = 12
    ),

    strip.placement = "outside",

    panel.spacing = grid::unit(
      3, "mm"
    ),

    legend.position = "right",

    legend.title = element_text(
      size = 10
    ),

    legend.text = element_text(
      size = 9
    ),

    plot.margin = margin(
      10, 12, 10, 10
    )
  )

# ==================================================
# 8. 保存图片及绘图数据
# ==================================================

ggsave(
  file.path(
    out,
    "Supplementary_GO_three_species_final.pdf"
  ),
  plot = p,
  width = 11,
  height = 12,
  units = "in"
)

ggsave(
  file.path(
    out,
    "Supplementary_GO_three_species_final.png"
  ),
  plot = p,
  width = 11,
  height = 12,
  units = "in",
  dpi = 600,
  bg = "white"
)

ggsave(
  file.path(
    out,
    "Supplementary_GO_three_species_final.tiff"
  ),
  plot = p,
  width = 11,
  height = 12,
  units = "in",
  dpi = 600,
  compression = "lzw",
  bg = "white"
)

write.table(
  plotdata,
  file.path(
    out,
    "Supplementary_GO_three_species_plot_data.tsv"
  ),
  sep = "\t",
  quote = TRUE,
  row.names = FALSE
)

# ==================================================
# 9. 输出最终核对结果
# ==================================================

cat("\n===== 最终绘图条目 =====\n")

print(
  plotdata[, c(
    "Species",
    "GO_ID",
    "GO_Term",
    "S",
    "TS",
    "P",
    "FDR",
    "Up",
    "Down",
    "Direction"
  )],
  row.names = FALSE
)

cat("\n===== 各物种展示数量 =====\n")

print(table(plotdata$Species))

cat("\n===== 各物种FDR显著数量 =====\n")

print(
  table(
    plotdata$Species,
    plotdata$FDR < 0.05
  )
)

cat("\nPASS: 三物种GO补充图绘制完成\n")

