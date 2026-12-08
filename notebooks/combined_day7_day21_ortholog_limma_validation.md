# Combined Day 7/Day 21 mouse and human–mouse comparison validation

> **Historical validation record:** This note documents the earlier Script 06 reference-input workflow and its recorded comparisons. The current downstream workflow first generates Ensembl Compara Release 116 reference files with `scripts/ensembl_release116_reference.R`, then runs Scripts 06 and 07 as documented in the root [`README.md`](../README.md). Values and filenames in this historical validation are retained unchanged.


## Current Release 116 workflow and results

The current workflow runs scripts/ensembl_release116_reference.R first to generate the Release 116 reference tables, then Script 06, then Script 07. Script 06 uses the newly generated reference tables and current Script 05 outputs; archived reference data are not active inputs.

Current Script 06 results record 10,007 eligible tested one-to-one pairs, 802 significant in both species, 504 direction-concordant pairs, and 298 direction-discordant pairs. Feature mapping records 20,713 unique human mappings and 1,197 unmatched human features; mouse records 11,850 unique mappings, 1,019 unmatched features, and 36 ambiguous mappings. The current saved validation table contains 35 checks, all TRUE.

- Reference data: [Release 116 records](../results/tables/ensembl_compara_release116_human_mouse_records.csv) and [source provenance](../results/tables/ensembl_compara_source_provenance.csv).
- Current Script 06 summary and checks: [summary](../results/tables/GSE116250_GSE101977_release116_shared_DEG_summary.csv), [validation checks](../results/tables/GSE116250_GSE101977_release116_validation_checks.csv).
- Current shared DEG outputs: [eligible pairs](../results/tables/GSE116250_GSE101977_release116_eligible_one2one_tested_pairs.csv), [shared DEGs](../results/tables/GSE116250_GSE101977_release116_shared_DEGs.csv), [effect scatter](../results/figures/GSE116250_GSE101977_release116_ortholog_effect_scatter.png).
- Current GO BP results from Script 07: initial foreground 504 and effective annotated foreground 473; initial background 10,007 and effective annotated background 9,360; 5,221 terms tested and 6 significant. The current saved GO validation table contains 19 checks, all TRUE. The six enriched terms are muscle cell development, muscle structure development, cell communication, response to stimulus, signaling, and signal transduction. See [analysis summary](../results/tables/GO_BP_analysis_summary_release116.csv), [enrichment table](../results/tables/GO_BP_enrichment_release116.csv), and [validation checks](../results/tables/GO_BP_validation_checks_release116.csv).

The dated run information and results below are retained as a historical verification record. Its prior reference-input counts, output filenames, and statement that GO enrichment had not started do not describe the current workflow. Historical Day 21-only outputs are preserved under results/archive/day21_only/ and are not active inputs.
Run date: 2026-12-02  
Scope: combined-time-point analysis and consolidated-script verification. Scripts `04`–`06` were run in sequence; saved human and combined-mouse results were compared with the approved pre-refactor tables. GO enrichment was not started.

## Analysis scope and time-point distinction

This report documents the active mouse comparison that combines TAC Day 7 and Day 21 samples into TAC, and Sham Day 7 and Day 21 samples into Sham. It is a group-only comparison with no time-point covariate. Time-related variability may contribute to the estimated TAC-versus-Sham difference, so the estimate must not be interpreted as a Day 21-specific effect.

The previous Day 21-only result set remains preserved in the original unsuffixed files. In that historical comparison, three TAC Day 21 samples were compared with three Sham Day 21 samples; 12,310 genes were tested and four met BH-adjusted $p < 0.05$. Those historical results are not the active combined-time-point results below.

## Sample selection and preprocessing

The 12 selected mouse samples matched the GEO SOFT metadata and expression-matrix columns. Each condition has three biological replicates at each time point:

| Day | Sham samples (GEO IDs) | TAC samples (GEO IDs) |
|---|---|---|
| 7 | GSM2720005, GSM2720006, GSM2720007 | GSM2720008, GSM2720009, GSM2720010 |
| 21 | GSM2720011, GSM2720012, GSM2720013 | GSM2720014, GSM2720015, GSM2720016 |

Thus the combined groups are TAC $n=6$ and Sham $n=6$. The supplied GEO RPKM values were used without additional between-sample normalization. Values were transformed as $\log_2(\mathrm{RPKM}+1)$. Before limma testing, features were retained when RPKM was at least 1 in at least two biological samples within either combined group.

| Mouse preprocessing count | Features |
|---|---:|
| Before expression filtering | 23,951 |
| Retained | 12,905 |
| Removed by expression filter | 11,046 |

Expression distributions were inspected on the supplied RPKM scale and after transformation. The PCA used centered, unscaled filtered transformed expression values; sample correlations were calculated over the same features. PCA PC1 and PC2 explained 28.24% and 10.31% of variance. Mean sample-correlation values ranged from 0.9295 to 0.9556. No sample was removed based on QC.

The human comparison is DCM ($n=37$) versus non-failing ($n=14$), with 21,910 tested features. During consolidated-script verification, the human model was rerun with the approved group-only method and its full result table matched the approved pre-refactor table exactly. The human PCA PC1/PC2 variance was 12.94%/6.32%, and mean sample correlations ranged 0.8969–0.9463. Age and sex remain limitations of the group-only human model.

## Differential expression results

The mouse model used the group-only contrast combined Day 7/Day 21 TAC minus combined Day 7/Day 21 Sham, followed by limma empirical-Bayes moderation with `eBayes(trend = TRUE)`. The effect is the difference in mean $\log_2(\mathrm{RPKM}+1)$ expression, denoted $\Delta\log_2(\mathrm{RPKM}+1)$; it is not conventional log2 fold change. DEGs use BH-adjusted $p < 0.05$ with no effect-size cutoff.

| Dataset and comparison | Samples (experiment vs control) | Genes tested | DEGs, BH-adjusted $p < 0.05$ |
|---|---:|---:|---:|
| Human DCM vs NF (existing results) | 37 vs 14 | 21,910 | 8,497 |
| Mouse combined Day 7/Day 21 TAC vs combined Day 7/Day 21 Sham | 6 vs 6 | 12,905 | 2,438 |

The unified limma run used R 4.5.2 and limma 3.66.0. The contrast, group-only design, direct group-mean effect estimates, BH-adjusted values, DEG labels, and sample counts passed their checks for both datasets.

## Human–mouse ortholog mapping and shared DEGs

Stable Ensembl gene IDs were used for mapping GEO feature IDs, while original GEO feature IDs were retained in the audits and result tables. One-to-one orthology used Ensembl Compara release 116. In the mouse tested features, 11,746 mapped unambiguously to stable IDs, 1,120 were unmatched, and 39 were ambiguous. The human tested features had 21,910 unambiguous mappings, with no unmatched or ambiguous features. The comparison contained 9,995 eligible tested one-to-one pairs.

| Pair class | Count |
|---|---:|
| Significant in both datasets, same effect sign (primary concordant shared DEGs) | 503 |
| Significant in both datasets, opposite effect signs (direction-discordant) | 298 |
| Significant in both with indeterminate/zero sign | 0 |
| Other eligible tested pairs | 9,194 |
| All eligible tested one-to-one pairs | 9,995 |

The saved result table contains 801 ortholog pairs significant in both datasets. The independent row-level audit reproduced every class from the two saved BH-adjusted p-values and the signs of the saved species-specific $\Delta\log_2(\mathrm{RPKM}+1)$ estimates. It confirmed $503 + 298 = 801$, with zero indeterminate-sign pairs. The saved concordant and discordant output tables exactly match the corresponding row sets and pair IDs in the full tested-pair table.

The scatterplot script uses that full tested-pair table and maps its `shared_deg_class` column directly to point color. Script 06 regenerated the plot from the current pair table, and its validation confirms every plotted class is the same as the underlying row classification.

## Validation checks

| Validation area | Checks passed | Result |
|---|---:|---|
| Combined mouse preprocessing and QC | 9/9 | Passed |
| Human limma | 8/8 | Passed |
| Combined mouse limma | 8/8 | Passed |
| Ortholog mapping, pair counts, and plotted classifications | 13/13 | Passed |

The pair validation confirmed 9,995 eligible rows with unique human and mouse stable IDs; finite effect estimates and adjusted p-values; row-by-row agreement between recomputed and saved classes; concordant/discordant count reconciliation; and direct use of the validated `shared_deg_class` column for the regenerated scatterplot. The saved script-06 checks include $503+298=801$.

## Consolidated workflow verification

Scripts `04_expression_preprocessing_qc.R`, `05_limma_differential_expression.R`, and `06_ortholog_shared_deg.R` now form the single active analysis pipeline. The full human limma table, combined mouse limma table, and full eligible ortholog-pair table each matched their approved pre-refactor counterparts exactly. Human methods and results therefore remain unchanged. The former scripts 07–09 are retained under `scripts/archive/`; the historical Day 21-only result tables and figures remain in their original paths and are distinct from the combined mouse outputs.

## Reproducibility files

- Combined mouse preprocessing and QC: [unified analysis script](../scripts/04_expression_preprocessing_qc.R), [validation summary](../results/tables/GSE101977_combined_day7_day21_preprocessing_qc_validation.md), [sample manifest](../results/tables/GSE101977_combined_day7_day21_samples_used.csv), [validation checks](../results/tables/GSE101977_combined_day7_day21_validation_checks.csv)
- Human and combined mouse limma: [unified analysis script](../scripts/05_limma_differential_expression.R), [human all tested genes](../results/tables/GSE116250_limma_all_tested.csv), [mouse all tested genes](../results/tables/GSE101977_combined_day7_day21_limma_all_tested.csv), [mouse DEGs](../results/tables/GSE101977_combined_day7_day21_limma_DEGs_BH_lt_0.05.csv), [human validation checks](../results/tables/GSE116250_limma_validation_checks.csv), [mouse validation checks](../results/tables/GSE101977_combined_day7_day21_limma_validation_checks.csv)
- Mouse QC figures: [RPKM distribution](../results/figures/GSE101977_combined_day7_day21_rpkm_distribution_before_transform.png), [transformed distribution](../results/figures/GSE101977_combined_day7_day21_log2_distribution_after_transform.png), [PCA](../results/figures/GSE101977_combined_day7_day21_pca.png), [sample correlation](../results/figures/GSE101977_combined_day7_day21_sample_correlation.png), [mean–variance diagnostic](../results/figures/GSE101977_combined_day7_day21_limma_mean_variance.png), [volcano plot](../results/figures/GSE101977_combined_day7_day21_limma_volcano.png)
- Orthology and shared DEGs: [unified analysis script](../scripts/06_ortholog_shared_deg.R), [mapping summary](../results/tables/ortholog_mapping_summary_combined_day7_day21.csv), [full tested-pair table](../results/tables/human_mouse_one_to_one_ortholog_tested_pairs_combined_day7_day21.csv), [concordant shared DEGs](../results/tables/shared_DEGs_direction_concordant_combined_day7_day21.csv), [direction-discordant pairs](../results/tables/shared_DEGs_direction_discordant_combined_day7_day21.csv), [validation checks](../results/tables/ortholog_validation_checks_combined_day7_day21.csv), [scatterplot](../results/figures/human_mouse_one_to_one_ortholog_effects_combined_day7_day21.png)
- Historical Day 21-only mouse results: [all tested genes](../results/tables/GSE101977_limma_all_tested.csv), [DEGs](../results/tables/GSE101977_limma_DEGs_BH_lt_0.05.csv), [historical shared-DEG summary](../results/tables/shared_deg_analysis_summary.csv)

GO pathway enrichment has not been started. This report stops at the ortholog mapping and shared DEG comparison for review.
