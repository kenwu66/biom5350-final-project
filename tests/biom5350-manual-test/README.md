# Human DCM and mouse TAC cardiac remodeling

## Project overview and research question

This project compares transcriptional changes in human dilated cardiomyopathy (DCM) with mouse transverse aortic constriction (TAC)-induced cardiac remodeling. It identifies differentially expressed genes (DEGs) within each species, tests for shared human–mouse one-to-one ortholog DEGs, and compares their signed expression differences.

The research question is: **Which genes change in the same direction in human DCM and mouse TAC remodeling, and how similar are their signed expression differences across species?** Expression values are modeled separately within each species; raw expression values are not compared across species.

## Datasets and comparisons

- **Human, GSE116250:** processed left-ventricle RNA-seq RPKM matrix (Sweet et al., *BMC Genomics*, 2018). Compare 37 DCM samples with 14 non-failing (NF) controls. Exclude the 13 ischemic cardiomyopathy (ICM) samples. Age and sex are not model covariates and are limitations of the comparison.
- **Mouse, GSE101977:** processed heart RNA-seq RPKM matrix after TAC. Combine Day 7 and Day 21 samples within condition: TAC is the experimental group and Sham is the control, with six biological replicates per group (three per group at each day). Days 2 and 4 are excluded.

GEO sample metadata, sample accessions, matrix columns, group labels, and biological replicate counts are reconciled in the sample manifest and verification outputs. The active mouse comparison fits a group-only model with **no time-point covariate**. Its estimate is for the combined Day 7/Day 21 groups, not a Day 21-specific effect; unadjusted time-related variability may contribute. Historical Day 21-only outputs are preserved separately and must not be confused with the active combined-time-point results.

## Analysis workflow

1. **Acquire and verify GEO sources (scripts 00–01).** Download the two RPKM matrices and GEO SOFT metadata files when they are not already present; verify their SHA-256 checksums and reconcile samples against GEO metadata. The downloader leaves existing raw files unchanged and stops on a checksum mismatch.
2. **Prepare human source matrix (scripts 02–03).** Audit and exclude duplicate human feature IDs and rows containing the sentinel value; save derived matrices and exclusion audits. Script 03 also regenerates the high-value audit (`GSE116250_extreme_value_audit_gt_1e6.csv` and its summary) for the planned DCM and NF samples. This is diagnostic only and does not alter the input matrix or exclusions. Original GEO files are not modified.
3. **Preprocess and check sample QC (script 04).** Use the supplied RPKM values without additional between-sample normalization. Retain features with RPKM $\geq 1$ in at least two biological samples in either comparison group; record pre-filter, retained, and removed counts. Inspect distributions before and after the $\log_2(\mathrm{RPKM}+1)$ transformation, plus PCA and sample correlations. No unusual sample is automatically removed.
4. **Differential expression (script 05).** Fit separate group-only limma models for human DCM minus NF and combined mouse TAC minus Sham. Apply `eBayes(trend = TRUE)` and Benjamini–Hochberg (BH) adjustment. Define DEGs as adjusted $p<0.05$, with no effect-size cutoff. The reported estimate is the difference in mean $\log_2(\mathrm{RPKM}+1)$ expression, denoted $\Delta\log_2(\mathrm{RPKM}+1)$; it is not conventional log2 fold change. Results label this estimate `delta_log2_rpkm_plus1`.
5. **Ortholog and shared-DEG analysis (script 06).** Preserve GEO feature IDs, map unambiguously to stable Ensembl gene IDs, and use symbols for display. Compare one-to-one human–mouse orthologs from Ensembl Compara release 116. Mapping audits report mapped, unmatched, ambiguous, and non-qualifying orthologs. Primary shared DEGs are pairs significant in both species with the same sign; pairs significant in both with opposite signs are reported separately as direction-discordant. The effect plot includes all eligible tested one-to-one pairs and highlights both classes.
6. **Exploratory GO BP over-representation analysis (script 07).** Test the concordant shared-DEG set with human Ensembl IDs and `org.Hs.eg.db`. The background is the GO-annotated eligible one-to-one ortholog pairs tested in both datasets; pathway terms are significant at BH-adjusted $p<0.05$. This is exploratory, without pre-specified pathways. Annotation coverage and eligible pairs without GO BP annotations are reported.

The analysis plan and decision log are in [`plan/`](plan/). Run an analysis only under the approved plan; acquisition and analysis are not prerequisites for reading this documentation.

## Script-by-script inputs and outputs

Run the scripts in numerical order from the project root. Each row lists the
files consumed and written by that script. `scripts/00_download_geo_sources.R`
has no required local input; it checks any existing GEO source files and only
downloads missing files. The two release-pinned Ensembl Compara files used by
script 06 are prepared inputs in `results/tables/`; they are not generated by
scripts 00–05.


## Scripts: Purpose, Inputs, and Outputs

This section describes the eight R scripts used in the analysis pipeline. Scripts should be executed in numerical order (`00`–`07`) from the project root directory.

All file paths are relative to the project root.

### 00 — GEO Data Acquisition

**Script:** `scripts/00_download_geo_sources.R`

**Purpose**

Acquire and verify the GEO source files. If the files already exist in `data/raw/`, the script verifies them rather than downloading them again.

**Inputs**

- None required; verifies existing files in `data/raw/`.

**Outputs**

- `data/raw/GSE116250_rpkm.txt.gz`
- `data/raw/GSE116250_family.soft.gz`
- `data/raw/GSE101977_RNA-seq_RPKM.txt.gz`
- `data/raw/GSE101977_family.soft.gz`

### 01 — Sample Metadata Verification

**Script:** `scripts/01_verify_geo_samples.R`

**Purpose**

Verify GEO sample metadata against expression matrix columns and define the planned experimental groups.

**Inputs**

- `data/raw/GSE116250_rpkm.txt.gz`
- `data/raw/GSE116250_family.soft.gz`
- `data/raw/GSE101977_RNA-seq_RPKM.txt.gz`
- `data/raw/GSE101977_family.soft.gz`

**Outputs**

- `results/tables/sample_manifest.csv`

### 02 — Human Duplicate Gene ID Exclusion

**Script:** `scripts/02_exclude_human_duplicate_ids.R`

**Purpose**

Identify and audit repeated human feature IDs, then generate a derived expression matrix excluding those IDs.

**Inputs**

- `data/raw/GSE116250_rpkm.txt.gz`

**Outputs**

- `data/processed/GSE116250_rpkm_unique_gene_ids.txt.gz`
- `results/tables/GSE116250_duplicate_feature_id_audit.csv`
- `results/tables/GSE116250_excluded_duplicate_gene_ids.txt`

### 03 — Human Sentinel and Extreme Value Audit

**Script:** `scripts/03_exclude_human_sentinel_rows.R`

**Purpose**

Audit sentinel and extreme expression values and remove feature rows containing sentinel values.

**Inputs**

- `data/processed/GSE116250_rpkm_unique_gene_ids.txt.gz`
- `results/tables/sample_manifest.csv`

**Outputs**

- `data/processed/GSE116250_rpkm_unique_no_sentinel.txt.gz`
- `results/tables/GSE116250_excluded_999999999_genes.csv`
- `results/tables/GSE116250_999999999_cell_audit.csv`
- `results/tables/GSE116250_extreme_value_audit_gt_1e6.csv`
- `results/tables/GSE116250_extreme_value_summary.csv`

### 04 — Expression Preprocessing and Quality Control

**Script:** `scripts/04_expression_preprocessing_qc.R`

**Purpose**

Filter and transform expression data, perform quality control, and generate QC outputs for both planned comparisons.

**Inputs**

- `results/tables/sample_manifest.csv`
- `data/processed/GSE116250_rpkm_unique_gene_ids.txt.gz`
- `data/processed/GSE116250_rpkm_unique_no_sentinel.txt.gz`
- `data/raw/GSE101977_RNA-seq_RPKM.txt.gz`
- `results/tables/GSE116250_excluded_999999999_genes.csv`
- `results/tables/GSE116250_999999999_cell_audit.csv`

**Outputs — Processed Expression Matrices**

- `data/processed/GSE116250_filtered_log2_rpkm_plus1.tsv.gz`
- `data/processed/GSE101977_combined_day7_day21_filtered_log2_rpkm_plus1.tsv.gz`

**Outputs — General QC and Validation Tables**

- `results/tables/expression_filter_summary.csv`
- `results/tables/expression_qc_selected_samples.csv`
- `results/tables/expression_scale_summary.csv`
- `results/tables/expression_preprocessing_qc_validation.md`
- `results/tables/GSE101977_combined_day7_day21_validation_checks.csv`

**Outputs — Dataset-Specific QC Tables**

The following files are generated for both datasets, using these two filename prefixes:

- `GSE116250`
- `GSE101977_combined_day7_day21`

For each prefix (`<stem>`), the script generates:

- `results/tables/<stem>_pca_scores.csv`
- `results/tables/<stem>_sample_correlation_summary.csv`
- `results/tables/<stem>_sample_correlations.csv`

**Outputs — Dataset-Specific QC Figures**

For each of the same two prefixes (`<stem>`), the script generates:

- `results/figures/<stem>_rpkm_distribution_before_transform.png`
- `results/figures/<stem>_log2_distribution_after_transform.png`
- `results/figures/<stem>_pca.png`
- `results/figures/<stem>_sample_correlation.png`

### 05 — Differential Gene Expression Analysis

**Script:** `scripts/05_limma_differential_expression.R`

**Purpose**

Fit the two planned group-only limma models and save differential gene expression results.

**Inputs**

- `results/tables/sample_manifest.csv`
- `results/tables/expression_filter_summary.csv`
- `data/processed/GSE116250_filtered_log2_rpkm_plus1.tsv.gz`
- `data/processed/GSE101977_combined_day7_day21_filtered_log2_rpkm_plus1.tsv.gz`

**Outputs — Human DEG Tables**

- `results/tables/GSE116250_limma_all_tested.csv`
- `results/tables/GSE116250_limma_DEGs_BH_lt_0.05.csv`

**Outputs — Mouse DEG Tables**

- `results/tables/GSE101977_combined_day7_day21_limma_all_tested.csv`
- `results/tables/GSE101977_combined_day7_day21_limma_DEGs_BH_lt_0.05.csv`

**Outputs — Analysis Summaries and Validation**

- `results/tables/limma_analysis_summary.csv`
- `results/tables/limma_samples_used.csv`
- `results/tables/limma_session_info.txt`
- `results/tables/GSE116250_limma_validation_checks.csv`
- `results/tables/GSE101977_combined_day7_day21_limma_validation_checks.csv`

**Outputs — Figures**

Human:

- `results/figures/GSE116250_limma_volcano.png`
- `results/figures/GSE116250_limma_mean_variance.png`

Mouse:

- `results/figures/GSE101977_combined_day7_day21_limma_volcano.png`
- `results/figures/GSE101977_combined_day7_day21_limma_mean_variance.png`

### 06 — Human–Mouse Ortholog Mapping and Shared DEG Analysis

**Script:** `scripts/06_ortholog_shared_deg.R`

**Purpose**

Map tested human and mouse genes to one-to-one orthologs and classify shared DEGs according to the direction of expression changes.

**Inputs — Differential Expression Results**

- `results/tables/GSE116250_limma_all_tested.csv`
- `results/tables/GSE101977_combined_day7_day21_limma_all_tested.csv`

**Inputs — Ensembl Compara Reference Files**

- `results/tables/ensembl_compara_release116_human_mouse_records.csv`
- `results/tables/ensembl_compara_source_provenance.csv`

These two Ensembl Compara source files are prepared inputs rather than outputs of scripts `00`–`05`.

**Outputs — Ortholog Mapping and Provenance**

- `results/tables/ensembl_compara_release116_human_mouse_records_combined_day7_day21.csv`
- `results/tables/ensembl_compara_source_provenance_combined_day7_day21.csv`
- `results/tables/ortholog_feature_mapping_audit_combined_day7_day21.csv`
- `results/tables/human_mouse_one_to_one_ortholog_tested_pairs_combined_day7_day21.csv`
- `results/tables/mouse_DEG_ortholog_status_combined_day7_day21.csv`

**Outputs — Shared DEG Classification**

- `results/tables/shared_DEGs_direction_concordant_combined_day7_day21.csv`
- `results/tables/shared_DEGs_direction_discordant_combined_day7_day21.csv`
- `results/tables/shared_DEGs_sign_indeterminate_combined_day7_day21.csv`

**Outputs — Analysis Summaries and Validation**

- `results/tables/ortholog_mapping_summary_combined_day7_day21.csv`
- `results/tables/shared_deg_analysis_summary_combined_day7_day21.csv`
- `results/tables/ortholog_validation_checks_combined_day7_day21.csv`
- `results/tables/ortholog_analysis_session_info_combined_day7_day21.txt`

**Outputs — Figure**

- `results/figures/human_mouse_one_to_one_ortholog_effects_combined_day7_day21.png`

### 07 — GO Biological Process Enrichment

**Script:** `scripts/07_go_bp_enrichment.R`

**Purpose**

Perform exploratory Gene Ontology Biological Process (GO BP) over-representation analysis using concordant shared DEGs and the eligible ortholog background.

**Inputs**

- `results/tables/shared_DEGs_direction_concordant_combined_day7_day21.csv`
- `results/tables/human_mouse_one_to_one_ortholog_tested_pairs_combined_day7_day21.csv`

**Outputs — GO BP Enrichment and Annotation**

- `results/tables/GO_BP_unmapped_primary_genes_combined_day7_day21.csv`
- `results/tables/GO_BP_unmapped_background_pairs_combined_day7_day21.csv`
- `results/tables/GO_BP_enrichment_combined_day7_day21.csv`
- `results/tables/GO_BP_annotation_mapping_summary_combined_day7_day21.csv`

**Outputs — Parameters, Validation, and Environment**

- `results/tables/GO_BP_analysis_parameters_combined_day7_day21.csv`
- `results/tables/GO_BP_validation_checks_combined_day7_day21.csv`
- `results/tables/GO_BP_package_versions_combined_day7_day21.csv`
- `results/tables/GO_BP_session_info_combined_day7_day21.txt`

**Outputs — Figure**

- `results/figures/GO_BP_dotplot_combined_day7_day21.png`


## Running the R scripts

Run commands from the project root and in order. If the verified GEO sources are already in `data/raw/`, start at script 01; script 00 checks matching existing files without replacing them.

```sh
Rscript scripts/00_download_geo_sources.R
Rscript scripts/01_verify_geo_samples.R
Rscript scripts/02_exclude_human_duplicate_ids.R
Rscript scripts/03_exclude_human_sentinel_rows.R
Rscript scripts/04_expression_preprocessing_qc.R
Rscript scripts/05_limma_differential_expression.R
Rscript scripts/06_ortholog_shared_deg.R
Rscript scripts/07_go_bp_enrichment.R
```

Scripts 04–07 are the unified active analysis. Script 07 reuses saved script-06 results and does not rerun upstream processing or modeling. Older split combined-mouse scripts are retained in [`scripts/archive/`](scripts/archive/). Run the workflow from the root directory so relative paths resolve as expected. Check each script's validation summaries before interpreting downstream outputs.

## Dependencies

- R and `Rscript` (the recorded run used R 4.5.2).
- R/Bioconductor packages: `limma`, `ggplot2`, `scales`, `AnnotationDbi`, `org.Mm.eg.db`, `org.Hs.eg.db`, and `clusterProfiler`. The GO analysis also records package versions in its output. Base R packages used include `stats`, `utils`, and `tools`.
- `sha256sum` for source and provenance checksums; network access to NCBI GEO is needed only when script 00 must download missing source files.

The scripts use `ggplot2` for figures; tidyverse is not required by the current scripts. Install R packages through CRAN/Bioconductor as appropriate before running the workflow. Package and session details are written to the results tables directory.

## Current results and expected outputs

The active results report 21,910 human features tested (8,497 DEGs) and 12,905 combined mouse features tested (2,438 DEGs). The input feature counts were 57,730 human rows before sentinel exclusions and expression filtering, and 23,951 mouse rows before filtering. The tested one-to-one ortholog comparison contains 9,995 eligible pairs: 503 primary direction-concordant shared DEGs and 298 significant direction-discordant pairs. These are the combined Day 7/Day 21 mouse results.

The GO BP annotation audit reports 472 of 503 primary genes and 9,352 of 9,995 background pairs with at least one GO BP annotation; the remaining eligible pairs are explicitly listed without such annotations. ORA tables, parameters, package versions, validation checks, and the dot plot are saved with the active combined-time-point suffix.

Expected output locations:

- `data/raw/`: original GEO RPKM matrices and SOFT metadata; never modify these source files.
- `data/processed/`: derived human matrices and filtered/log-transformed expression matrices.
- `results/tables/`: `sample_manifest.csv`; preprocessing and QC outputs (`expression_*`); the human duplicate-ID, sentinel, high-value, and limma outputs (`GSE116250_*`); combined-mouse preprocessing and limma outputs (`GSE101977_combined_day7_day21_*`); limma summaries (`limma_*`); ortholog mapping/shared-DEG outputs (`*_combined_day7_day21`); and GO BP outputs (`GO_BP_*_combined_day7_day21`). Script 04 writes `expression_preprocessing_qc_validation.md`; scripts 05–07 write their listed session information files. The generic Ensembl Compara source and provenance tables are pinned inputs to script 06, not outputs. The exact script outputs are listed above.
- `results/figures/`: human figures (`GSE116250_*`), combined mouse figures (`GSE101977_combined_day7_day21_*`), the cross-species effect plot (`human_mouse_one_to_one_ortholog_effects_combined_day7_day21.png`), and the GO BP dot plot (`GO_BP_dotplot_combined_day7_day21.png`).
- `results/archive/day21_only/figures/` and `results/archive/day21_only/tables/`: preserved figures and tables from the superseded mouse Day 21-only comparison. Their original filenames are retained. [`ARCHIVE_MANIFEST.tsv`](results/archive/day21_only/ARCHIVE_MANIFEST.tsv) records each original path, archive path, and SHA-256 checksum. These files are historical and are not inputs to the active scripts.
- `results/archive/legacy_split_mouse_outputs/`: preserved combined Day 7/Day 21 mouse tables produced by the superseded separate preprocessing and limma scripts in `scripts/archive/`. The unified current workflow replaces these with joint human/mouse summaries or current combined-mouse outputs. [`ARCHIVE_MANIFEST.tsv`](results/archive/legacy_split_mouse_outputs/ARCHIVE_MANIFEST.tsv) records each original path, producing historical script, and SHA-256 checksum. These files are historical and are not inputs to the active scripts.
- `report/`: written summaries, including [`ortholog_mapping_shared_deg_summary.md`](report/ortholog_mapping_shared_deg_summary.md).

A clean run of scripts 00–07 regenerates 61 active analysis outputs: 14 figures and 47 tables. The two generic Ensembl Compara source/provenance tables listed above are pinned inputs to script 06, not outputs. The `.gitkeep` files in the result folders are directory placeholders and are not analysis outputs.

The active mouse model, DEG tables, ortholog pairs, shared-DEG comparisons, and GO BP results use the combined Day 7 + Day 21 groups without a time-point covariate. Do not interpret their estimates as Day 21-specific. Day 21-only outputs are preserved under `results/archive/day21_only/` and are not active results. The unified root scripts `01`–`07` generate the active workflow; scripts in `scripts/archive/` are superseded and retained only as historical code.

## Project layout

```text
data/raw/          Downloaded GEO source files (preserve unchanged)
data/processed/    Derived and analysis-ready expression matrices
scripts/           Acquisition, preprocessing, modeling, mapping, and ORA scripts
scripts/archive/   Superseded split combined-mouse scripts
notebooks/         Exploratory and validation notes
worksheets/        Work_Process.jpynb only
plan/              Approved analysis plan and decision log
chat/              AI chat history
tests/             Code and data verification materials
results/tables/    Current human and combined mouse tables
results/figures/   Current human and combined mouse figures
results/archive/   Preserved Day 21-only results and legacy split-mouse tables with hash manifests
report/            Project result summaries
```
