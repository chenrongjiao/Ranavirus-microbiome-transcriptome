# Ranavirus-associated skin microbiome and transcriptome analysis

Analysis scripts for *Amolops sinensis* (AS), *Quasipaa shini* (QS), and *Aquarana catesbeiana* (AC). Groups are defined by MCP-PCR detection status.

## Contents

| Directory | Analysis |
|---|---|
| `01_microbiome/` | 16S diversity, community structure, differential abundance and Figures 1–2. |
| `02_transcriptome/` | Expression quality control, primary result extraction, sensitivity analyses and Figure 3. |
| `03_GO/` | GO enrichment and supplementary outputs. |
| `04_KEGG_GSEA/` | Orthogroup-based KEGG-GSEA replay and Figure 4. |
| `05_joint/` | Microbiome–transcriptome associations. |
| `06_MCP_phylogeny/` | MCP phylogeny and Supplementary Figure S1. |

The workflows use processed data listed in [INPUTS.md](INPUTS.md); data are not included. Provider-generated upstream processing and primary differential-expression fitting are outside this repository. Some scripts reconstruct or replay analyses from processed inputs; their provenance is recorded in [SCRIPT_MANIFEST.tsv](SCRIPT_MANIFEST.tsv).

## Software and setup

R dependencies are listed in `R_packages.txt` and Python dependencies in `requirements.txt`; these lists are not environment locks. The GSEA replay used R 4.5.0 and fgsea 1.34.0. The MCP tree uses IQ-TREE 3.1.4. Other tools and inputs are described in [INPUTS.md](INPUTS.md).

Set `CODE` to this repository and `ROOT` to a working copy of the RNA-seq input directory. Some scripts use the original relative directory structure and write output alongside inputs.

```sh
export CODE=/path/to/Ranavirus_Manuscript_Code
export ROOT=/path/to/RNAseq_working_copy
export AUDIT="$ROOT/00_Revision_Audit"
```

## Run analyses

### 1. Microbiome

Run in the directory containing the final 16S workbooks specified in [INPUTS.md](INPUTS.md). For ANCOM-BC2, `neg_lb=FALSE` is the primary analysis and `neg_lb=TRUE` is the sensitivity analysis.

```sh
cd /path/to/final_16S_input_working_copy
Rscript "$CODE/01_microbiome/01_beta_overall_within_permanova_permdisp_loo.R"
Rscript "$CODE/01_microbiome/02_overall_mcp_restricted_permutation.R"
Rscript "$CODE/01_microbiome/03_figure1_alpha_beta_and_plot.R"
Rscript "$CODE/01_microbiome/04_ANCOMBC_neg_lb_FALSE_current_paper_primary.R"
Rscript "$CODE/01_microbiome/05_ANCOMBC_neg_lb_TRUE_secondary_analysis.R"
python "$CODE/01_microbiome/plot_Figure2.py" \
  --as-tax 'ASV_table_with_taxonomy(1).xlsx' \
  --qs-tax 'ASV_table_with_taxonomy(2).xlsx' \
  --ac-tax ASV_table_with_taxonomy.xlsx \
  --unified Three_species_unified_ASV_matrix_with_metadata.xlsx \
  --genus ANCOMBC2_28samples_Unrarefied_Genus_Counts_FINAL.xlsx \
  --out Figure2_Reproduced
```

### 2. Transcriptome

Primary differential-expression statistics are extracted from the original results; the alternative models and B18 analysis are sensitivity analyses. Supply the exact inputs in [INPUTS.md](INPUTS.md).

```sh
cd "$ROOT"
PCA="$AUDIT/Stage02A_PCA_QC_reproduced"
mkdir -p "$PCA"/{Tables,Figures}
Rscript "$CODE/02_transcriptome/01_build_RNA_PCA_QC.R" \
  "$AUDIT/Stage01C_20261206_205730" \
  "$AUDIT/Stage01F_AS_8_vs_7_20261206_215816" \
  "$AUDIT/Stage01G_B18_Annotation_20261206_220638" "$PCA"
# Substitute locations of the exact source workbooks and the frozen Figure 3 PCA reference:
python "$CODE/02_transcriptome/02_extract_primary_DE.py" \
  --as '/path/to/AS1_vs_AS2_diff_exp(4).xlsx' \
  --qs /path/to/LC_shini_vs_LC1_shini_diff_exp.xlsx \
  --ac /path/to/RC_VS_RC1_Gene_differential_expression.xlsx \
  --out Figure3_inputs
python "$CODE/02_transcriptome/03_plot_Figure3.py" \
  --pca-dir "$PCA/Tables" \
  --reference-pca-dir /path/to/frozen/PCA_reference \
  --de-dir Figure3_inputs --out Figure3_Reproduced
mkdir -p "$AUDIT/DE_Final_Historical_Sensitivity_20261221"/{Tables,QC,Figures,Logs}
mkdir -p "$AUDIT/B18_Final_Sensitivity_20261221"/{Tables,QC,Figures,Logs,Models}
Rscript "$CODE/02_transcriptome/04_run_DE_sensitivity.R"
Rscript "$CODE/02_transcriptome/05_run_B18_sensitivity.R"
python "$CODE/02_transcriptome/06_combine_B18_figure.py"
```

### 3. GO enrichment

The AS/AC reconstruction can be run with `python "$CODE/03_GO/00_reconstruct_AS_AC_GO.py" --help` for its input options. The following commands prepare the GO supplementary outputs.

```sh
cd "$ROOT"
export OUTDIR="$AUDIT/GO_Supplementary_Final"
mkdir -p "$OUTDIR" "$AUDIT/QS_GO_Final_Audit" "$AUDIT/AC_GO_Final_Reconstruction"
Rscript "$CODE/03_GO/01_rebuild_QS_GO.R"
Rscript "$CODE/03_GO/02_prepare_three_species_GO.R"
Rscript "$CODE/03_GO/03_extract_AC_12_GO_genes.R"
Rscript "$CODE/03_GO/04_select_QS_GO.R"
Rscript "$CODE/03_GO/05_plot_three_species_GO_final.R"
Rscript "$CODE/03_GO/06_export_GO_S9.R"
```

### 4. Orthology-restricted KEGG-GSEA

The GSEA replay uses the final ranked lists and pathway memberships. It does not run OrthoFinder; the input requirements are listed in [INPUTS.md](INPUTS.md). For orthogroup filtering and rank reconstruction, use `python "$CODE/04_KEGG_GSEA/00_rebuild_OG_mapping_and_ranks.py" --help`.

```sh
export BASE="$AUDIT/GSEA_Final_Historical_Analysis"
# Replay only, not the recovered original inference engine; requires fgsea 1.34.0.
Rscript "$CODE/04_KEGG_GSEA/01_replay_GSEA_from_final_inputs.R" \
  "$ROOT" "$BASE/Results_replay"
# The following original scripts read verified Results_v1, not the replay.
Rscript "$CODE/04_KEGG_GSEA/02_plot_Figure4_Final_v3.R"
Rscript "$CODE/04_KEGG_GSEA/03_plot_GSEA_supplementary_final.R"
Rscript "$CODE/04_KEGG_GSEA/04_export_GSEA_S10.R"
```

### 5. Microbiome–transcriptome associations

The final genus count workbook supplies the PCoA input; the reference tables supply sample matching and axis orientation.

```sh
cd "$ROOT"
GENUS=/path/to/ANCOMBC2_28samples_Unrarefied_Genus_Counts_FINAL.xlsx
REF="$AUDIT/Stage08B_Integration_Reconstruction_20261207_181457/Tables"
RUN="$ROOT/joint_reproduced"
# Choose a fresh RUN directory.
mkdir "$RUN"
python "$CODE/05_joint/01_rebuild_PCoA_final_genus.py" \
  --genus "$GENUS" --old-pcoa-dir "$REF" --out "$RUN/Final_genus_PCoA"
export JOINT_PCOA_DIR="$RUN/Final_genus_PCoA"
export JOINT_OUT="$RUN/Joint_final_genus"
mkdir -p "$JOINT_OUT"/{Input,QC,Pathway_Scores,Results,Figures,Supplementary_Table,Logs}
Rscript "$CODE/05_joint/02_run_joint_analysis.R"
```

### 6. MCP phylogeny

See [06_MCP_phylogeny/README.md](06_MCP_phylogeny/README.md) for the 469-bp alignment input and commands for tree inference and plotting.
