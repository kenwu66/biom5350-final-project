# Human DCM and mouse TAC cardiac remodeling

## Project and research question

This project compares transcriptional changes in human dilated cardiomyopathy (DCM) with mouse transverse aortic constriction (TAC)-induced cardiac remodeling. It identifies within-species differentially expressed genes (DEGs), maps human–mouse one-to-one orthologs, and compares signed expression differences across species.

**Research question:** Which genes change in the same direction in human DCM and mouse TAC remodeling, and how similar are their signed expression differences? Expression is modeled separately within each species; raw expression values are not compared across species.

## Datasets and approved comparisons

- **Human, GSE116250:** processed left-ventricle RNA-seq RPKM matrix. Compare DCM (37 samples) with non-failing (NF) controls (14 samples); exclude 13 ischemic cardiomyopathy (ICM) samples. Age and sex are limitations and are not model covariates.
- **Mouse, GSE101977:** processed heart RNA-seq RPKM matrix. Combine Day 7 and Day 21 TAC samples into TAC and Day 7 and Day 21 Sham samples into Sham, with six biological replicates per group. Days 2 and 4 are outside the comparison.

Use the supplied RPKM matrices without between-sample normalization. Filter genes to RPKM ≥ 1 in at least two biological samples within either group, then model log2(RPKM + 1). Script 05 fits group-only limma models with eBayes trend moderation. The mouse model has no time-point covariate: its estimate is a combined Day 7 + Day 21 comparison, not a Day 21-specific effect. DEGs have BH-adjusted p < 0.05, with no effect-size cutoff. The estimate is the difference in mean log2(RPKM + 1), called `delta_log2_rpkm_plus1`.

## Software Environment and Package Dependencies

The saved analysis records report **R 4.5.2** on **x86_64 Ubuntu 26.04 LTS**. Package versions below are the versions recorded in the original run records, not a promise that current repositories will install the same versions.

**CRAN packages used directly**

- `data.table` — 1.18.6.1 (standalone Ensembl retrieval and Script 06)
- `digest` — 0.6.39 (standalone Ensembl retrieval and Script 06)
- `ggplot2` — 4.0.3 (Scripts 04–07)
- `scales` — 1.4.0 (Script 04)

**Bioconductor packages used directly**

- `limma` — 3.66.0 (Script 05)
- `AnnotationDbi` — 1.72.0 (Script 07)
- `org.Hs.eg.db` — 3.22.0 (Script 07)
- `clusterProfiler` — 4.18.4 (Script 07)

Scripts 00–03 otherwise use base and recommended packages supplied with R. The saved session records do not state the Bioconductor release explicitly, so it is not specified here. The recorded versions are supported by `results/tables/limma_session_info.txt`, `results/tables/GSE116250_GSE101977_release116_session_info.txt`, `results/tables/GO_BP_session_info_release116.txt`, and `results/tables/GO_BP_package_versions_release116.csv`.

To install repository-compatible packages in a new R environment:

```r
install.packages(c("data.table", "digest", "ggplot2", "scales", "BiocManager"))
BiocManager::install(c("limma", "AnnotationDbi", "org.Hs.eg.db", "clusterProfiler"))
```

These standard commands resolve versions available from the current CRAN and Bioconductor repositories for your R installation. They do **not** pin the versions recorded above. The project has no package lockfile, and exact restoration may require obtaining the corresponding archived package versions and compatible dependencies. Do not assume that a current default install reproduces the original environment exactly.

Check the environment before running the workflow:

```r
R.version.string
sessionInfo()
packageVersion("data.table")
packageVersion("digest")
packageVersion("ggplot2")
packageVersion("scales")
packageVersion("limma")
packageVersion("AnnotationDbi")
packageVersion("org.Hs.eg.db")
packageVersion("clusterProfiler")
```

Package and annotation releases can affect gene identifiers, ortholog mapping, GO annotations and enrichment, as well as statistical results. The download scripts call the `libcurl` download method, so R must have libcurl support; the workflow also requires network access to NCBI GEO and the Ensembl archive. System `sha256sum` must be available for source integrity checks, but its version is not recorded. The saved session records identify BLAS `libblas.so.3.12.1` and LAPACK `liblapack.so.3.12.1` (LAPACK version 3.12.0).

## Workflow and script inputs/outputs

Run each command from the project root in the order below. All paths are relative to the project root. Each output listed is written by that script.

### Step 00 — 00_download_geo_sources.R

**Purpose:** Acquire the four GEO source files when missing; verify their pinned SHA-256 checksums and gzip readability. Existing valid files are left unchanged.

**Input:**
- No required local input.
- Existing copies are checked against pinned checksums when present: `data/raw/GSE116250_rpkm.txt.gz`, `data/raw/GSE116250_family.soft.gz`, `data/raw/GSE101977_RNA-seq_RPKM.txt.gz`, `data/raw/GSE101977_family.soft.gz`

**Output:**
- `data/raw/GSE116250_rpkm.txt.gz`
- `data/raw/GSE116250_family.soft.gz`
- `data/raw/GSE101977_RNA-seq_RPKM.txt.gz`
- `data/raw/GSE101977_family.soft.gz`

**Packages / External Sources:** Base R (`utils`); system `sha256sum`; NCBI GEO FTP (source URLs below).

**Execution:**
```sh
Rscript scripts/00_download_geo_sources.R
```

### Step 01 — 01_verify_geo_samples.R

**Purpose:** Reconcile SOFT sample metadata, matrix columns, GEO accessions, planned groups, and biological replicate counts; write the sample manifest.

**Input:**
- `data/raw/GSE116250_rpkm.txt.gz`
- `data/raw/GSE116250_family.soft.gz`
- `data/raw/GSE101977_RNA-seq_RPKM.txt.gz`
- `data/raw/GSE101977_family.soft.gz`

**Output:**
- `results/tables/sample_manifest.csv`

**Packages / External Sources:** Base R. GEO source files from NCBI GEO.

**Execution:**
```sh
Rscript scripts/01_verify_geo_samples.R
```

### Step 02 — 02_exclude_human_duplicate_ids.R

**Purpose:** Audit repeated human feature IDs and remove every row carrying a repeated ID from a derived matrix; preserve the GEO source.

**Input:**
- `data/raw/GSE116250_rpkm.txt.gz`

**Output:**
- `data/processed/GSE116250_rpkm_unique_gene_ids.txt.gz`
- `results/tables/GSE116250_duplicate_feature_id_audit.csv`
- `results/tables/GSE116250_excluded_duplicate_gene_ids.txt`

**Packages / External Sources:** Base R.

**Execution:**
```sh
Rscript scripts/02_exclude_human_duplicate_ids.R
```

### Step 03 — 03_exclude_human_sentinel_rows.R

**Purpose:** Audit exact sentinel and extreme values, then remove whole rows containing the sentinel value. The extreme-value audit is diagnostic and does not change the matrix.

**Input:**
- `data/processed/GSE116250_rpkm_unique_gene_ids.txt.gz`
- `results/tables/sample_manifest.csv`

**Output:**
- `data/processed/GSE116250_rpkm_unique_no_sentinel.txt.gz`
- `results/tables/GSE116250_excluded_999999999_genes.csv`
- `results/tables/GSE116250_999999999_cell_audit.csv`
- `results/tables/GSE116250_extreme_value_audit_gt_1e6.csv`
- `results/tables/GSE116250_extreme_value_summary.csv`

**Packages / External Sources:** Base R.

**Execution:**
```sh
Rscript scripts/03_exclude_human_sentinel_rows.R
```

### Step 04 — 04_expression_preprocessing_qc.R

**Purpose:** Apply the approved expression filter; inspect distributions, PCA, and sample correlations; combine mouse Day 7 and Day 21 groups; save log2(RPKM + 1) matrices without between-sample normalization or automatic sample removal.

**Input:**
- `results/tables/sample_manifest.csv`
- `data/processed/GSE116250_rpkm_unique_gene_ids.txt.gz`
- `data/processed/GSE116250_rpkm_unique_no_sentinel.txt.gz`
- `data/raw/GSE101977_RNA-seq_RPKM.txt.gz`
- `results/tables/GSE116250_excluded_999999999_genes.csv`
- `results/tables/GSE116250_999999999_cell_audit.csv`

**Output:**
- `data/processed/GSE116250_filtered_log2_rpkm_plus1.tsv.gz`
- `data/processed/GSE101977_combined_day7_day21_filtered_log2_rpkm_plus1.tsv.gz`
- `results/tables/expression_filter_summary.csv`
- `results/tables/expression_qc_selected_samples.csv`
- `results/tables/expression_scale_summary.csv`
- `results/tables/expression_preprocessing_qc_validation.md`
- `results/tables/GSE101977_combined_day7_day21_validation_checks.csv`
- `results/tables/GSE116250_pca_scores.csv`
- `results/tables/GSE116250_sample_correlation_summary.csv`
- `results/tables/GSE116250_sample_correlations.csv`
- `results/tables/GSE101977_combined_day7_day21_pca_scores.csv`
- `results/tables/GSE101977_combined_day7_day21_sample_correlation_summary.csv`
- `results/tables/GSE101977_combined_day7_day21_sample_correlations.csv`
- `results/figures/GSE116250_rpkm_distribution_before_transform.png`
- `results/figures/GSE116250_log2_distribution_after_transform.png`
- `results/figures/GSE116250_pca.png`
- `results/figures/GSE116250_sample_correlation.png`
- `results/figures/GSE101977_combined_day7_day21_rpkm_distribution_before_transform.png`
- `results/figures/GSE101977_combined_day7_day21_log2_distribution_after_transform.png`
- `results/figures/GSE101977_combined_day7_day21_pca.png`
- `results/figures/GSE101977_combined_day7_day21_sample_correlation.png`

**Packages / External Sources:** R package `ggplot2`; system `sha256sum` for source integrity checks.

**Execution:**
```sh
Rscript scripts/04_expression_preprocessing_qc.R
```

### Step 05 — 05_limma_differential_expression.R

**Purpose:** Fit the human DCM − NF and combined mouse TAC − Sham group-only limma models; apply eBayes trend moderation and BH adjustment; save full tested-gene results, DEG subsets, diagnostics, and validation summaries.

**Input:**
- `results/tables/sample_manifest.csv`
- `results/tables/expression_filter_summary.csv`
- `data/processed/GSE116250_filtered_log2_rpkm_plus1.tsv.gz`
- `data/processed/GSE101977_combined_day7_day21_filtered_log2_rpkm_plus1.tsv.gz`

**Output:**
- `results/tables/GSE116250_limma_all_tested.csv`
- `results/tables/GSE116250_limma_DEGs_BH_lt_0.05.csv`
- `results/tables/GSE101977_combined_day7_day21_limma_all_tested.csv`
- `results/tables/GSE101977_combined_day7_day21_limma_DEGs_BH_lt_0.05.csv`
- `results/tables/limma_analysis_summary.csv`
- `results/tables/limma_samples_used.csv`
- `results/tables/limma_session_info.txt`
- `results/tables/GSE116250_limma_validation_checks.csv`
- `results/tables/GSE101977_combined_day7_day21_limma_validation_checks.csv`
- `results/figures/GSE116250_limma_volcano.png`
- `results/figures/GSE116250_limma_mean_variance.png`
- `results/figures/GSE101977_combined_day7_day21_limma_volcano.png`
- `results/figures/GSE101977_combined_day7_day21_limma_mean_variance.png`

**Packages / External Sources:** R packages `limma`, `ggplot2`.

**Execution:**
```sh
Rscript scripts/05_limma_differential_expression.R
```

### Step 06a - Ensembl_release116_reference.R

**Purpose:** Retrieve the official Ensembl Compara Release 116 human–mouse reference; verify the archive and requested fields; preserve all reported orthology classes and unmatched genes; validate records and write source provenance. See the section below for retrieval details.

**Input:**
- No project file input. Retrieves registry, dataset-attribute metadata, human–mouse homology records, and a mouse gene catalog from the release-pinned Ensembl BioMart service.

**Output:**
- `results/tables/ensembl_compara_release116_human_mouse_records.csv`
- `results/tables/ensembl_compara_source_provenance.csv`

**Packages / External Sources:** R packages `data.table`, `digest`; internet access to the Ensembl archive URL below.

**Execution:**
```sh
Rscript scripts/ensembl_release116_reference.R
```

### Step 06 — 06_ortholog_shared_deg.R

**Purpose:** Map GEO feature IDs to stable Ensembl IDs; use the Release 116 reference to retain qualifying one-to-one pairs tested in both datasets; classify concordant and discordant shared DEGs; save mapping audits, checks, and the signed-effect scatter plot.

**Input:**
- `results/tables/ensembl_compara_release116_human_mouse_records.csv`
- `results/tables/ensembl_compara_source_provenance.csv`
- `results/tables/GSE116250_limma_all_tested.csv`
- `results/tables/GSE116250_limma_DEGs_BH_lt_0.05.csv`
- `results/tables/GSE101977_combined_day7_day21_limma_all_tested.csv`
- `results/tables/GSE101977_combined_day7_day21_limma_DEGs_BH_lt_0.05.csv`

**Output:**
- `results/tables/GSE116250_GSE101977_release116_feature_mapping_audit.csv`
- `results/tables/GSE116250_GSE101977_release116_feature_mapping_summary.csv`
- `results/tables/GSE116250_GSE101977_release116_unmatched_ambiguous_mappings.csv`
- `results/tables/GSE116250_GSE101977_release116_eligible_one2one_tested_pairs.csv`
- `results/tables/GSE116250_GSE101977_release116_shared_DEGs.csv`
- `results/tables/GSE116250_GSE101977_release116_shared_DEG_summary.csv`
- `results/tables/GSE116250_GSE101977_release116_validation_checks.csv`
- `results/tables/GSE116250_GSE101977_release116_session_info.txt`
- `results/figures/GSE116250_GSE101977_release116_ortholog_effect_scatter.png`

**Packages / External Sources:** R packages `data.table`, `ggplot2`, `digest`. Ensembl reference inputs are generated by the standalone retrieval step above.

**Execution:**
```sh
Rscript scripts/06_ortholog_shared_deg.R
```

### Step 07 — 07_go_bp_enrichment.R

**Purpose:** Perform exploratory GO Biological Process over-representation analysis (ORA) using concordant shared DEGs and the GO-annotated tested one-to-one ortholog background; save annotation audits, results, parameters, checks, and plot.

**Input:**
- `results/tables/GSE116250_GSE101977_release116_shared_DEGs.csv`
- `results/tables/GSE116250_GSE101977_release116_eligible_one2one_tested_pairs.csv`

**Output:**
- `results/tables/GO_BP_identifier_mapping_audit_release116.csv`
- `results/tables/GO_BP_unmapped_primary_genes_release116.csv`
- `results/tables/GO_BP_unmapped_background_pairs_release116.csv`
- `results/tables/GO_BP_enrichment_release116.csv`
- `results/tables/GO_BP_annotation_mapping_summary_release116.csv`
- `results/tables/GO_BP_analysis_parameters_release116.csv`
- `results/tables/GO_BP_input_provenance_release116.csv`
- `results/tables/GO_BP_validation_checks_release116.csv`
- `results/tables/GO_BP_analysis_summary_release116.csv`
- `results/tables/GO_BP_package_versions_release116.csv`
- `results/tables/GO_BP_session_info_release116.txt`
- `results/figures/GO_BP_dotplot_release116.png`

**Packages / External Sources:** R packages `AnnotationDbi`, `org.Hs.eg.db`, `clusterProfiler`, `ggplot2`. GO annotations are supplied by the installed Bioconductor `org.Hs.eg.db` package.

**Execution:**
```sh
Rscript scripts/07_go_bp_enrichment.R
```

### Ensembl Compara Release 116 reference retrieval

The standalone reference script uses the public, release-pinned Ensembl BioMart service at `https://jun2026.archive.ensembl.org/biomart/martservice`. It checks the registry endpoint `?type=registry` for database `ensembl_mart_116`, display name `Ensembl Genes 116`, and the expected archive host. It then checks the Release 116 human dataset attributes and directly queries BioMart TSV records from `hsapiens_gene_ensembl` and `mmusculus_gene_ensembl`. This is a programmatic BioMart/API retrieval, not a manually downloaded table or data generated from the project’s prior analysis.

The human query requests Ensembl gene ID, symbol, mouse homolog Ensembl ID, mouse homolog symbol, and orthology type. The mouse query retrieves the mouse Ensembl gene ID and symbol catalog so mouse genes without human homologs can be retained explicitly. The script trims text fields, converts empty fields to missing values, validates stable ID formats and official orthology classes, removes exact duplicate records only, and adds explicit unmatched-human and unmatched-mouse records. It validates uniqueness, one-to-one cardinality, and complete coverage of the retrieved gene catalogs; it does not filter the reference to one-to-one pairs at retrieval time.

Raw HTTP response bytes for the registry, attribute list, homology query, and mouse catalog are held temporarily. Their byte sizes and locally computed SHA-256 fingerprints, exact request URLs, release evidence, dependency versions, and validation details are written to `results/tables/ensembl_compara_source_provenance.csv`. BioMart does not provide official per-response checksums; these SHA-256 values are local integrity fingerprints, not publisher checksums. The generated records table is also read back and hashed into the provenance file. No previous local reference table is used as input.

Script 00 retrieves the GEO inputs from these exact NCBI GEO FTP URLs and checks each download against the SHA-256 value pinned in that script:

- `https://ftp.ncbi.nlm.nih.gov/geo/series/GSE116nnn/GSE116250/suppl/GSE116250_rpkm.txt.gz`
- `https://ftp.ncbi.nlm.nih.gov/geo/series/GSE116nnn/GSE116250/soft/GSE116250_family.soft.gz`
- `https://ftp.ncbi.nlm.nih.gov/geo/series/GSE101nnn/GSE101977/suppl/GSE101977_RNA-seq_RPKM.txt.gz`
- `https://ftp.ncbi.nlm.nih.gov/geo/series/GSE101nnn/GSE101977/soft/GSE101977_family.soft.gz`

## Data Setup

Before running the analysis scripts, manually move the data in `P00_Final_Project_Data` folder into the `results/` directory under the project root.
~//home/user/P00_Final_Project/biom5350-final-project/data
Expected location:

```text
P00_Final_Project/
└── biom5350-final-project/
    └── data/
        └── raw
        └── processed
        └── annotation
```

After placing the folder in the correct location, run the analysis scripts in the order specified above, starting from Script 00.

## Run commands

From the project root, execute in this order:

~~~sh
Rscript scripts/00_download_geo_sources.R
Rscript scripts/01_verify_geo_samples.R
Rscript scripts/02_exclude_human_duplicate_ids.R
Rscript scripts/03_exclude_human_sentinel_rows.R
Rscript scripts/04_expression_preprocessing_qc.R
Rscript scripts/05_limma_differential_expression.R
Rscript scripts/ensembl_release116_reference.R
Rscript scripts/06_ortholog_shared_deg.R
Rscript scripts/07_go_bp_enrichment.R
~~~

If the verified GEO files are already in `data/raw/`, script 00 verifies them without replacing them; scripts may begin at 01 if the source files and their integrity have already been checked. The Ensembl retrieval requires network access. Scripts 00, 04, and 05–07 write validation or session records with their active outputs. Review validation outputs before interpreting downstream results.

## Results and historical files

Current active outputs are written to `data/processed/`, `results/tables/`, and `results/figures/` as listed in the workflow table. The current cross-species and GO outputs use the `release116` filenames listed above. Historical Day 21-only outputs are kept under `results/archive/day21_only/`; archived files are not read by the current scripts. Other historical result and validation records are retained for provenance and should not be treated as active outputs.

The combined mouse model, DEG tables, ortholog comparison, and GO BP analysis all use Day 7 + Day 21 TAC and Sham groups without a time-point covariate. Time-related variability may contribute to the estimate; it must not be interpreted as a Day 21-specific effect. GO BP ORA is exploratory and uses human identifiers with `org.Hs.eg.db`; the background consists of GO-annotated eligible one-to-one ortholog pairs tested in both datasets, and pathway terms use BH-adjusted p < 0.05. Eligible pairs without GO BP annotations are retained in the annotation audit.

## Project layout

```text
data/raw/          Original GEO source files (preserve unchanged)
data/processed/    Derived and analysis-ready expression matrices
scripts/           Active R workflow, including standalone Ensembl retrieval
scripts/archive/   Superseded scripts retained for historical reference
notebooks/         Exploratory notes and historical validation records
worksheets/        Work_Process.jpynb only
plan/              Analysis plan and decision log
chat/              Project chat history
tests/             Verification materials and manual verification notebook
results/tables/    Active tables, audits, validation, and provenance
results/figures/   Active QC, limma, ortholog, and GO figures
results/archive/   Historical outputs; not inputs to the current workflow
report/            Final Project Write-Up
```
