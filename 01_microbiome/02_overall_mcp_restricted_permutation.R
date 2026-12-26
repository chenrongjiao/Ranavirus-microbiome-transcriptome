# 16S review add-on: test the overall MCP-PCR status effect with permutations
# restricted within host/sampling-context blocks (no change to ASV processing).
# Run from 01_run_files containing Three_species_unified_ASV_matrix_with_metadata.xlsx
suppressPackageStartupMessages({
  library(readxl)
  library(vegan)
  library(permute)
})
input_file <- "Three_species_unified_ASV_matrix_with_metadata.xlsx"
output_dir <- "16S_vegan_results"
if (!file.exists(input_file)) stop("Missing input workbook in working directory")
dir.create(output_dir, showWarnings=FALSE)
features <- as.data.frame(read_excel(input_file, sheet="ASV_Counts"))
stopifnot("Unified_ASV_ID" %in% colnames(features))
rownames(features) <- features$Unified_ASV_ID
features$Unified_ASV_ID <- NULL
counts <- t(as.matrix(features))
storage.mode(counts) <- "numeric"
meta <- as.data.frame(read_excel(input_file, sheet="Analysis_Metadata"))
stopifnot(!anyDuplicated(meta$Sample_ID), setequal(rownames(counts), meta$Sample_ID))
rownames(meta) <- meta$Sample_ID
meta <- meta[rownames(counts), , drop=FALSE]
meta$Host_sampling_context <- factor(meta$Host_sampling_context)
meta$MCP_status <- factor(meta$MCP_status, levels=c("Negative","Positive"))
stopifnot(!anyNA(meta$MCP_status), !anyNA(meta$Host_sampling_context))
bray <- vegdist(decostand(counts, method="total"), method="bray")

# The host-context association was already tested with unrestricted permutations.
# Here the null for MCP is assessed by shuffling only within host contexts.
perm_within_host <- permute::how(
  nperm=9999,
  within=permute::Within(type="free"),
  blocks=meta$Host_sampling_context
)
set.seed(20261212)
fit <- vegan::adonis2(
  bray ~ Host_sampling_context + MCP_status,
  data=meta,
  permutations=perm_within_host,
  by="margin"
)
row_mcp <- as.data.frame(fit)["MCP_status", , drop=FALSE]
row_mcp <- data.frame(Term="MCP_status", row_mcp, row.names=NULL, check.names=FALSE)
write.csv(row_mcp,
          file.path(output_dir,"Overall_MCP_PERMANOVA_within_host_permutations.csv"),
          row.names=FALSE)
notes <- c(
 "Overall MCP-status effect assessed with permutations restricted within Host_sampling_context.",
 "Use only the MCP_status row from the restricted-permutation model.",
 "Do NOT use the Host_sampling_context P value from this restricted model, since host context was not permuted.",
 "Host context retains its original unrestricted-permutation test in Overall_PERMANOVA.csv.",
 capture.output(fit),
 "",
 capture.output(sessionInfo())
)
writeLines(notes,
           con=file.path(output_dir,"Overall_MCP_PERMANOVA_within_host_permutations.txt"))
cat("Completed restricted-permutation MCP test.\n")
print(row_mcp)
