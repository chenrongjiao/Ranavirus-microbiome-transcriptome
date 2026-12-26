#!/usr/bin/env Rscript
# New reproducibility entry point, transcribed from the settings in final S10.
# NOT the original execution script. Requires the historical result tables to
# check stochastic results and leading edges; never overwrites Results_v1.
# Usage: Rscript 01_replay_GSEA_from_final_inputs.R <RNAseq-root> <new-output-dir>
# Exact RNG reset/run order was not recovered; this entry point resets the
# documented seed for each configuration/host and uses serial evaluation.
suppressPackageStartupMessages({
  library(fgsea)
  library(BiocParallel)
})
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
root <- normalizePath(args[1], mustWork = TRUE)
out <- args[2]
if (dir.exists(out) || file.exists(out)) stop("Choose a new output directory.")
stopifnot(as.character(packageVersion("fgsea")) == "1.34.0")
audit <- file.path(root, "00_Revision_Audit")
base <- file.path(audit, "GSEA_Final_Historical_Analysis")
kegg <- file.path(audit, "KEGG_Final_Historical_Mapping")
read_tsv <- function(f) {
  stopifnot(file.exists(f))
  read.delim(f, colClasses = "character", check.names = FALSE,
             stringsAsFactors = FALSE)
}
write_tsv <- function(x, name) {
  write.table(x, file.path(out, name), sep = "\t", quote = FALSE,
              row.names = FALSE, na = "NA")
}
mapping <- read_tsv(file.path(audit, "Orthology_Final_Historical_Mapping",
                             "Final_candidate_single_copy_OG_mapping.tsv"))
support <- read_tsv(file.path(kegg, "OG_pathway_species_support.tsv"))
union <- read_tsv(file.path(kegg, "TERM2GENE_Union.tsv"))
historical <- read_tsv(file.path(base, "Results_v1", "GSEA_all_configurations.tsv"))
old_le <- read_tsv(file.path(base, "Results_v1", "GSEA_all_leading_edge.tsv"))
stopifnot(nrow(mapping) == 2392L, !anyDuplicated(mapping$Orthogroup),
          !anyNA(mapping$Orthogroup),
          nrow(support) == 2070L, nrow(historical) == 1383L)
pair <- function(x) paste(x$Pathway_ID, x$Orthogroup, sep = "|")
key <- function(x) paste(x$Species, x$Configuration, x$Pathway_ID, sep = "|")
stopifnot(!anyDuplicated(pair(support)), !anyDuplicated(pair(union)),
          !anyDuplicated(key(historical)),
          !anyDuplicated(paste(key(old_le), old_le$Orthogroup, sep = "|")),
          setequal(pair(support), pair(union)),
          all(support$Orthogroup %in% mapping$Orthogroup),
          all(grepl("^[0-9]{5}$", support$Pathway_ID)))
support_n <- as.integer(support$Support_count)
stopifnot(all(support_n %in% 1:3))
configs <- data.frame(
  Configuration = c("Primary", "Sensitivity_Rank", "Sensitivity_Support2",
                    "Sensitivity_Intersection"),
  Rank_method = c("SignedLogP", "Log2FC", "SignedLogP", "SignedLogP"),
  Min_support = c(1L, 1L, 2L, 3L)
)
get_ranks <- function(sp, method) {
  x <- read.delim(file.path(base, "Ranks", paste0(sp, "_", method, ".rnk")),
                  header = FALSE, colClasses = c("character", "numeric"))
  stopifnot(nrow(x) == 2392L, !anyDuplicated(x[[1]]),
            setequal(x[[1]], mapping$Orthogroup), all(is.finite(x[[2]])),
            all(diff(x[[2]]) <= 0))
  setNames(x[[2]], x[[1]])
}
dir.create(out, recursive = TRUE)
all <- list()
all_le <- list()
for (sp in c("AS7", "QS", "AC")) {
  for (i in seq_len(nrow(configs))) {
    cf <- configs[i, ]
    message(sp, " / ", cf$Configuration)
    stats <- get_ranks(sp, cf$Rank_method)
    # Preserve the original union-table pathway and orthogroup order.
    pairs <- union[pair(union) %in% pair(support[support_n >= cf$Min_support, ]), ]
    pathways <- split(pairs$Orthogroup, pairs$Pathway_ID)
    set.seed(20261221)
    r <- fgseaMultilevel(pathways = pathways, stats = stats,
                         minSize = 5, maxSize = 500, gseaParam = 1,
                         scoreType = "std", eps = 0, sampleSize = 101,
                         nPermSimple = 10000, BPPARAM = SerialParam())
    d <- as.data.frame(r)
    tab <- data.frame(Species = sp, Configuration = cf$Configuration,
                      Pathway_ID = d$pathway, Rank_method = cf$Rank_method,
                      size = d$size, ES = d$ES, NES = d$NES,
                      pval = d$pval, FDR = p.adjust(d$pval, "BH"))
    stopifnot(all(is.finite(tab$NES)), all(is.finite(tab$pval)),
              all(is.finite(tab$FDR)))
    all[[length(all) + 1L]] <- tab
    all_le[[length(all_le) + 1L]] <- do.call(rbind, lapply(seq_len(nrow(d)), function(j) {
      le <- as.character(d$leadingEdge[[j]])
      data.frame(Species = rep(sp, length(le)),
                 Configuration = rep(cf$Configuration, length(le)),
                 Pathway_ID = rep(d$pathway[j], length(le)),
                 Orthogroup = le, Rank_score = unname(stats[le]))
    }))
  }
}
new <- do.call(rbind, all)
le <- do.call(rbind, all_le)
m <- match(key(new), key(historical))
new$Pathway_Name <- historical$Pathway_Name[m]
write_tsv(new, "GSEA_replayed.tsv")
write_tsv(le, "Leading_edge_replayed.tsv")
capture.output(sessionInfo(), file = file.path(out, "sessionInfo.txt"))
same_keys <- nrow(new) == 1383L && !anyDuplicated(key(new)) &&
             setequal(key(new), key(historical))
if (!same_keys) stop("Replay differs in pathway-test membership; outputs saved, not verified.")
old <- historical[m, ]
# A strict numerical tolerance is deliberate; significance agreement alone
# does not establish equivalence to the original result.
cmp <- data.frame(Species = new$Species, Configuration = new$Configuration,
                  Pathway_ID = new$Pathway_ID)
for (field in c("size", "ES", "NES", "pval", "FDR")) {
  cmp[[paste0(field, "_difference")]] <- new[[field]] - as.numeric(old[[field]])
}
cmp$FDR_class_agrees <- (new$FDR < 0.05) == (as.numeric(old$FDR) < 0.05)
write_tsv(cmp, "Replay_comparison.tsv")
primary <- new[new$Configuration == "Primary" & new$FDR < 0.05, ]
stopifnot(sum(new$Configuration == "Primary") == 357L)
expected <- setequal(paste(primary$Species, primary$Pathway_ID, sep = "|"),
                     c("AC|00564", "AC|04142", "AC|00380"))
lek <- function(x) paste(key(x), x$Orthogroup, sep = "|")
same_le <- !anyDuplicated(lek(le)) && setequal(lek(le), lek(old_le))
if (same_le) {
  old_rank <- as.numeric(old_le$Rank_score[match(lek(le), lek(old_le))])
  same_le <- all(is.finite(old_rank)) &&
             all(abs(le$Rank_score - old_rank) <= 1e-10 * pmax(1, abs(old_rank)))
}
numeric_ok <- all(vapply(c("size", "ES", "NES", "pval", "FDR"), function(field) {
  a <- new[[field]]
  b <- as.numeric(old[[field]])
  all(is.finite(b)) && all(abs(a - b) <= 1e-10 * pmax(1, abs(b)))
}, logical(1)))
passed <- numeric_ok && all(cmp$FDR_class_agrees) && expected && same_le
write_tsv(data.frame(Identical_test_membership = same_keys,
                     Numerical_agreement = numeric_ok,
                     FDR_class_agreement = all(cmp$FDR_class_agrees),
                     Primary_significant_pathways_agree = expected,
                     Leading_edges_agree = same_le,
                     Validated = passed), "Replay_status.tsv")
if (!passed) stop("Replay not verified. Do not substitute for the historical results.")
message("PASS: final-input GSEA replay agrees with historical tables within specified tolerance.")
