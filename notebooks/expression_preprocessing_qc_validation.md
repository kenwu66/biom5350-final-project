# Expression preprocessing and QC validation

## Current finalized workflow status

The active preprocessing and QC results use human GSE116250 DCM vs NF (37 vs 14 samples) and combined mouse GSE101977 Day 7 + Day 21 TAC vs Sham (6 vs 6 samples), with no time-point covariate. The active expression-filter summary records 65 human sentinel-bearing feature rows removed, 21,910 retained human genes, and 12,905 retained mouse genes.

The saved current QC report records human PCA PC1/PC2 variance of 12.94%/6.32% and mean sample-correlation range 0.8969–0.9463; mouse values are 28.24%/10.31% and 0.9295–0.9556, with no mouse samples removed. See the current expression filter summary, QC report, and active validation records listed in the root README.

## Historical validation record (2026-11-30)

The dated record below preserves the earlier preprocessing/QC snapshot. Its Day 21-only mouse filter counts, sample selection, PCA values, and statements that limma was pending are historical and superseded by the current saved analysis records. Acquisition-time hashes in that record remain historical evidence and were not rechecked during this documentation update.


Run date: 2026-11-30

## Scope and input scale

The supplied GEO files are identified as processed RPKM matrices in the GEO acquisition record. Values were finite and non-negative, with zeros and decimals. Human preprocessing used the 57,730-row derived matrix after duplicate-ID exclusion. The original human and mouse GEO files were read only; no between-sample normalization was applied.

### Human sentinel-bearing feature exclusion

At the user's direction, every human feature row containing the exact value 999999999 in any human matrix sample column was excluded before expression filtering. The scan included all human sample columns, including ICM samples; no cell was replaced with zero. This removed 65 feature rows and 656 sentinel-valued cells across 64 samples. The excluded feature list is `GSE116250_excluded_999999999_genes.csv`; the cell-level audit is `GSE116250_999999999_cell_audit.csv`.

## Filter counts and selected samples

   dataset input_feature_rows sentinel_value_gene_rows_removed
 GSE116250              57730                               65
 GSE101977              23951                                0
 features_entering_expression_filter retained_features
                               57665             21910
                               23951             12310
 expression_filter_removed_features removed_features_total selected_samples
                              35755                  35820               51
                              11641                  11641                6
 experimental_group experimental_replicates control_group control_replicates
                DCM                      37            NF                 14
         TAC Day 21                       3   Sham Day 21                  3
                                             filter_rule
 RPKM >= 1 in at least 2 samples in either planned group
 RPKM >= 1 in at least 2 samples in either planned group

For human, `input_feature_rows` is the duplicate-ID-excluded starting count; sentinel-bearing rows were removed first; the expression filter was then applied to the remaining features. `removed_features_total` includes both sentinel exclusions and expression-filter removals. For mouse, sentinel exclusions are zero. Selected groups are human DCM (37) versus NF (14), and mouse TAC Day 21 (3) versus Sham Day 21 (3). Every selected matrix column matched one included manifest row, with unique GSM IDs. Human ICM samples and mouse non-Day-21 samples were excluded from the planned comparisons.

## Scale diagnostics

   dataset                      input_scale input_rows selected_samples
 GSE116250 GEO-supplied, untransformed RPKM      57665               51
 GSE101977 GEO-supplied, untransformed RPKM      23951                6
 input_min input_median input_max input_zero_fraction retained_transformed_min
         0     0.000000  687869.0           0.5337839                        0
         0     1.031595   15660.1           0.3102445                        0
 retained_transformed_median retained_transformed_max transformed_finite
                    2.875312                 19.39178               TRUE
                    3.121324                 13.93490               TRUE

Distribution figures show expression-filter-retained features after the human sentinel-row exclusion, on the original RPKM scale before transformation and on log2(RPKM + 1) after transformation. The raw-scale plot uses a pseudo-log display axis to show zeros and the wide RPKM range together. Values for included rows were not modified.

## Sample QC outputs

PCA used centered, unscaled filtered transformed gene values. Sample correlations are Pearson correlations across the same filtered transformed features. PCA scores and per-sample correlation summaries are saved as CSV tables, alongside the full correlation matrices. No sample was removed based on QC.

Human PC variance: 12.94% / 6.32%

Mouse PC variance: 33.76% / 22.31%

Human sample correlation summary range (mean correlation): 0.8969 to 0.9463

Mouse sample correlation summary range (mean correlation): 0.9543 to 0.9652

## Validation and provenance

Mechanical validation passed: finite, non-negative inputs; exact sample/manifest reconciliation; unique retained human and mouse feature IDs; exact sentinel-bearing human row set excluded across the complete human sample matrix; no sentinel values remaining in the human matrix used for preprocessing; threshold logic independently recomputed and count totals reconciled; transformed values finite; saved transformed matrices re-read with matching dimensions, feature IDs, sample IDs/order, and values; and original GEO matrix checksums match the acquisition record.

Input SHA-256: human raw b99e4d9d53f0835ceb0885365f43d4a4329f6e5aee6709abc823e94b4ca21cda; mouse raw 6b935dd814e6ec0f4706e55f47d8cd92a8e4e6f940f002c50311d810ae64deee; human duplicate-ID-excluded input 54acc1eb87d82bb245b5a9385cb57e6894842eea9d09eb870eb5682dbcc834cb.

Output SHA-256: human transformed matrix a3f3a6c50e3b8cc2327e713b6378217ce12284d5e517fa128b3d58a83dfcba3e; mouse transformed matrix 4914636a85620a01a6a3918352ce6c20394e3b431490951893f0f82ac5dccded.

R version: 4.5.2; ggplot2 version: 4.0.3.

Differential-expression analysis: NOT RUN. limma and all downstream orthology/pathway analyses remain pending user review of these finalized preprocessing/QC results.
