# Required inputs

This code repository requires the processed inputs listed below.

## 01 Microbiome

Place the following in the 16S analysis working directory:

- `Three_species_unified_ASV_matrix_with_metadata.xlsx`: 13,496 ASVs × 28 samples, 1,932,926 total reads; ASV_Counts, ASV_ID_Crosswalk and Analysis_Metadata sheets.
- `ANCOMBC2_28samples_Unrarefied_Genus_Counts_FINAL.xlsx`: Genus_counts sheet with 28 samples; use only a CSV export of this exact sheet if providing the optional CSV.
- `ASV_table_with_taxonomy(1).xlsx` (AS; 609,060 reads), `ASV_table_with_taxonomy(2).xlsx` (QS; 695,586 reads), and `ASV_table_with_taxonomy.xlsx` (AC; 628,280 reads). The full, unrarefied AC workbook is required, not the similarly named rarefied file.
- The unified ASV and genus tables are processed inputs. Figure 2 aggregates taxa and checks counts against the crosswalk; the original ASV sequence integration is an upstream step.

## 02 Transcriptome

The original PCA computation requires:

- `00_Revision_Audit/Stage01C_20261206_205730/Extracted_matrices/{AS_Source_TPM_candidate,QS_Source_TPM_candidate,AC_Source_FPKM}.tsv`.
- `00_Revision_Audit/Stage01F_AS_8_vs_7_20261206_215816/Extracted_matrices/AS8_Source_TPM.tsv` and `AS8ref_7samples_TPM.tsv` in the Stage01F directory.
- The directory containing `B18_correlation_sensitivity.tsv` (the third positional argument to the PCA script; verify its exact server location).
- Six frozen PCA score/variance tables for AS7_original_reference, QS and AC (from the final Figure 3 package, PCA_reference directory).
- Final historical DE workbook names: `AS1_vs_AS2_diff_exp(4).xlsx`, `LC_shini_vs_LC1_shini_diff_exp.xlsx`, `RC_VS_RC1_Gene_differential_expression.xlsx`. In particular, do not substitute `QS_chayifenxi.xlsx` for the verified 64,352-gene QS result. The extractor intentionally stops on different gene/DEG totals.

For model sensitivity:

- `RNAseq_DEG_reanalysis_package_v2/input/`: `sample_metadata.csv`, `AS7_Salmon_estimated_counts.csv`, `QS6_Salmon_estimated_counts.csv`, and `AC7_integer_gene_counts.csv`.
- `00_Revision_Audit/Stage03B_DESeq2_Concordance_20261206_233847/Tables/{AS7,QS,AC}_Historical_all_statistics.tsv`.
- For B18, exact eight-sample quantifications: `AS8_salmon112_quant/` (56,546 feature reference), `AS8_AS8ref_final_quant/` (89,562 feature reference). Each sample directory needs quant.sf and aux_info/meta_info.json; retain cmd_info.json and reference identity/index logs for provenance. Use the original Salmon indexing and quantification settings.
- Primary annotation coverage and complete DEG identities require the original gene-to-annotation and DE data. The historical provider assembly and primary DE fitting code is not in this archive; report the actual provider methods and give access to the appropriate count/DE tables, rather than claiming that the sensitivity tests generated the primary DEG lists.

## 03 GO

- `AS7_GO_diagnostic_v2_comparison.tsv` at the RNAseq root (AS final term counts).
- `00_Revision_Audit/AC_GO_Final_Reconstruction/AC_GO_all_9157.tsv` and `AC_GO_FDR005.tsv` (AC final term counts and five significant terms, the latter used by Figure 4A).
- QS: original `summary/8_differential_expression/COND1/LC_shini_vs_LC1_shini/` DE workbook, `GO_Enrichment/LC_shini_vs_LC1_shini_GO_enrichment.xlsx`, `GO_Enrichment/LC_shini_vs_LC1_shini_GO_enrichment_gene.xlsx`, `summary/4_annotation/gene_annotation.xlsx`, `summary/4_annotation/GO/GO_annotation.xlsx`.
- AS contribution file: `Summary-AS/8_differential_expression/COND1/AS1_vs_AS2/GO_Enrichment/AS1_vs_AS2_GO_enrichment_gene.xlsx`.
- AC contribution file: `Reanalysis_result/Reanalysis_result/3.DiffExpression/RC_VS_RC1/1_GO_Enrichment/RC_VS_RC1.GO_Enrichment_gene.xlsx`.
- `00_reconstruct_AS_AC_GO.py` reconstructs AS/AC counts, hypergeometric probabilities and BH values from the primary workbooks (AS1_vs_AS2_diff_exp(4).xlsx and RC_VS_RC1_Gene_differential_expression.xlsx) and was verified against the final tables. The QS code can exit early when counts are inconsistent; verify both result files and expected counts.

## 04 Final orthology and KEGG-GSEA

Paths below are relative to the RNAseq root:

| Directory | Exact files |
|---|---|
| `00_Revision_Audit/Orthology_Final_Historical_Mapping/` | `Final_candidate_single_copy_OG_mapping.tsv`, `Excluded_single_copy_OGs.tsv` |
| `00_Revision_Audit/KEGG_Final_Historical_Mapping/` | `KEGG_OG_coverage.tsv`, `OG_pathway_species_support.tsv`, `KEGG_gene_set_summary.tsv`, `TERM2GENE_Union.tsv` |
| `00_Revision_Audit/GSEA_Final_Historical_Analysis/Ranks/` | `{AS7,QS,AC}_{SignedLogP,Log2FC}.rnk` |
| `00_Revision_Audit/GSEA_Final_Historical_Analysis/Results_v1/` | `GSEA_all_configurations.tsv`, `GSEA_all_leading_edge.tsv`, `KO_Function_Audit/AC_core_genes_verified_KO.tsv` |

Filtering, rank generation and KEGG mapping are now independently reproduced from the frozen All_2620_single_copy_OG_mapping.tsv candidate table and All_species_gene_pathway_raw.tsv. The original initial candidate-table construction, exact original fgsea RNG scheduling and initial KO mapping script were not recovered. The final GSEA replay passed the original-server equivalence check. Do **not** publish the December 7 orthology/GSEA scripts as those final scripts: they have different analytical inputs/settings.

The S10 exporter records the inference parameters used by the replay entry point. The replay verifies its results against Results_v1. A failed replay must not replace the paper's result without a deliberate validated re-analysis.

## 05 Joint analysis

- Final orthogroup mapping and final GSEA leading-edge table listed above.
- Three AS7/QS/AC expression matrices from Stage01C listed above.
- Final `ANCOMBC2_28samples_Unrarefied_Genus_Counts_FINAL.xlsx` (the same unrarefied genus count workbook used in module 01).
- In the `--old-pcoa-dir` directory (originally `00_Revision_Audit/Stage08B_Integration_Reconstruction_20261207_181457/Tables/`), provide the exact frozen `Genus_PCoA_coordinates_28samples.tsv` and `Integration_PCoA_Historical20.tsv`, used solely for sample metadata, crosswalk, and eigenvector sign orientation. The final S1 confirms the 20 pairings, including AC_C_1/AC1_12; the earlier workbook's matched=no flag for AC1_12 is superseded.
- The final Python script generates the new PCoA tables from the unrarefied genus counts; pass its output directory to the R script via JOINT_PCOA_DIR. The R analysis then generates the new S8 and heatmap. No earlier ordination result is used as a correlation input.

## Data access and reproducibility scope

This repository contains code for the manuscript’s processed-data analyses. The provider's original ASV integration, transcriptome assembly and primary DE fitting scripts were not recovered; nor were the initial OrthoFinder candidate construction and KO assignment commands. Their outputs are required inputs, not independently regenerated by this archive. The archive does not contain raw sequence reads or the actual processed input files. The primary input paths and the available checksums identify what is needed.

Data accessions, software versions and licensing should accompany the repository release. A separate host phylogeny requires the corresponding reference sequences, alignment and tree commands.

## 06 MCP phylogeny

The 12-tip, 469-column alignment used for the compact IQ-TREE 3.1.4 run is required and is not included. The original logged command was reconstructed into a wrapper; see 06_MCP_phylogeny/README.md. The upstream Sanger trimming, reference selection, alignment and haplotype derivation were not supplied and are not reproduced by this module.
