# Decision log

> **Current workflow note:** This file is a chronological record. Entries that defer GO BP enrichment or describe earlier downstream steps reflect the project status when those decisions were recorded. The current executable workflow retrieves Ensembl Compara Release 116 references before Scripts 06 and 07; see the root [`README.md`](../README.md) for current commands and paths.

## 2026-11-29 — Use GEO RPKM matrices with limma

- **Decision:** Use the processed RPKM expression matrices provided for GSE116250 and GSE101977, log2-transform the values, and use limma for differential expression instead of raw counts with DESeq2.
- **Reason:** The processed RPKM matrices are available for both datasets, and this approach keeps the project focused on the planned human DCM versus non-failing and mouse Day 21 TAC versus Sham comparisons without requiring raw-read quantification for the human dataset.
- **Implications:** RPKM values are not raw counts and will not be analyzed with DESeq2. The selected transformation is log2(RPKM + 1); the selected filter retains genes with RPKM >= 1 in at least two samples within either group; and DEGs use BH-adjusted p < 0.05. Cross-species effect estimates are per-species differences in mean log2(RPKM + 1), not conventional log2 fold changes or direct comparisons of expression values.
- **Data handling:** GEO metadata were inspected only. No expression data have been downloaded and no analyses have been run. The human series lists an RPKM matrix and links samples to SRA records; the mouse series lists both an RPKM matrix and a read-count matrix.

## 2026-11-29 — Group-only human comparison

- **Decision:** Compare human DCM with non-failing samples using a group-only model; exclude ICM.
- **Reason:** Keep the analysis focused on the main research question. Age and sex are available in GEO metadata and will be noted as potential limitations rather than included as covariates.

## 2026-11-29 — Group-only mouse comparison

- **Decision:** Fit a group-only limma model for the GSE101977 Day 21 TAC versus Sham comparison.
- **Reason:** Keep the model aligned to the focused two-group research question; the Day 21 subset is small, so additional covariates could use substantial degrees of freedom.

## 2026-11-29 — Expected report outputs

- **Decision:** Prepare a compact report centered on the cross-species shared-gene comparison and pathway results, while saving complete per-gene and mapping tables as separate files.
- **Validation outputs:** Still create and inspect expression-distribution and sample-QC plots, even if they are not all included in the main report.

## 2026-11-29 — Between-sample normalization

- **Decision:** Do not apply an additional between-sample or quantile normalization to GEO's processed RPKM matrices.
- **Reason:** RPKM already accounts for library size and gene length, and forcing sample distributions to match could alter global expression patterns.
- **Validation:** Inspect pre/post-transformation distributions and sample-level QC; discuss any clear technical issue before applying a correction.

## 2026-11-29 — Initial raw-count filtering choice (superseded)

- **Initial decision:** For a raw-count workflow, retain genes with at least 10 total reads across all samples and report retained/removed gene counts for each dataset.
- **Status:** Superseded by the switch to RPKM input. A read-count threshold cannot be applied to RPKM values; the selected RPKM-scale filter is documented below.

## 2026-11-29 — Log transformation and expression-distribution checks

- **Decision:** Transform both RPKM matrices as log2(RPKM + 1), so zero values remain finite.
- **Validation requested:** Inspect and plot expression distributions before and after transformation to check that values look reasonable. Define the plot types and checks in the analysis plan.

## 2026-11-29 — RPKM-scale expression filter

- **Decision:** Retain a gene if RPKM is at least 1 in two or more biological samples within either comparison group. Apply this separately to each dataset before differential expression testing.
- **Reason:** Remove genes expressed only at trace levels while retaining genes with expression concentrated in one condition.
- **Reporting:** For each dataset, record the gene count before filtering, the count retained, and the count removed.

## 2026-11-29 — DEG significance and effect estimate

- **Decision:** Define DEGs using Benjamini-Hochberg adjusted p-value < 0.05 alone, with no minimum effect-size cutoff.
- **Effect estimate:** Report the limma contrast as experimental minus control difference in mean log2(RPKM + 1): DCM minus NF in human and TAC Day 21 minus Sham Day 21 in mouse. Call it Δlog2(RPKM + 1) or expression difference, not conventional log2FC.
- **Reason:** Retain statistically significant changes of any magnitude for the cross-species comparison and compare their direction and effect estimate consistently.
- **Output convention:** Rename limma's default `logFC` result field to an explicit expression-difference name so it is not mistaken for a conventional log2 fold change.

## 2026-11-29 — Definition of shared DEGs

- **Decision:** The primary shared DEG set will include one-to-one human-mouse orthologs with adjusted p-value < 0.05 in both species and the same sign for Δlog2(RPKM + 1).
- **Secondary reporting:** Orthologs significant in both datasets but with opposite effect-estimate signs will be reported separately as direction-discordant.
- **Reason:** The primary set should represent statistically supported changes that move in the same direction across the human disease and mouse model.

## 2026-11-29 — Ortholog mapping source

- **Decision:** Use Ensembl Compara one-to-one human-mouse orthology calls for cross-species mapping. Record the Ensembl release used when the analysis is run.
- **Reporting:** Count and identify genes that do not map to a qualifying one-to-one pair so that mapping losses are explicit.

## 2026-11-29 — Gene identifier handling

- **Decision:** Preserve the original GEO feature IDs for expression analysis; map to stable Ensembl gene IDs when possible for one-to-one orthology. Use gene symbols mainly for result presentation.
- **Reporting:** Report successfully mapped, unmatched, and ambiguously mapped genes. Do not silently combine or discard ambiguous identifiers.

## 2026-11-29 — Cross-species effect-estimate plot

- **Decision:** Plot human versus mouse Δlog2(RPKM + 1) for all eligible tested one-to-one ortholog pairs, highlighting concordant shared DEGs, significant opposite-direction pairs, and other pairs.
- **Reason:** Show the broader relationship between per-species effect estimates while clearly identifying the primary and discordant DEG classes.

## 2026-11-29 — Cross-species correlation summary

- **Decision:** Use the effect-estimate scatterplot without adding a Spearman correlation statistic.
- **Reason:** Keep the cross-species summary visual and focused on the per-gene estimates and their direction classes.

## 2026-11-29 — Pathway analysis method

- **Decision:** Use over-representation analysis (ORA) on the primary concordant shared DEG set.
- **Reason:** This directly tests pathway enrichment in the genes that are significant and directionally concordant across species, with a relatively straightforward interpretation.
- **Caveat:** ORA depends on the selected DEG cutoff and on an appropriate background universe; the background, GO BP database, annotation source, and pathway-term correction are specified in the decisions below.

## 2026-11-29 — ORA background universe

- **Decision:** Use all one-to-one ortholog pairs that passed expression filtering and were tested in both datasets as the ORA background universe, regardless of significance.
- **Reason:** These are the genes eligible to enter the shared DEG list, so the background reflects the actual selection process.

## 2026-11-29 — Pathway annotation database

- **Decision:** Use Gene Ontology Biological Process (GO BP) for ORA, using human identifiers for the human orthologs in the shared set.
- **Reason:** GO BP provides broad biological-process coverage for the cross-species shared gene list.
- **Caveat:** GO BP terms can overlap or be redundant; record the annotation release and the pathway-term multiple-testing procedure in the analysis plan.

## 2026-11-29 — Pathway-term significance

- **Decision:** Call GO BP terms enriched at Benjamini-Hochberg adjusted p-value < 0.05 across the tested terms.
- **Reason:** Account for multiple pathway terms while retaining a clear threshold for the pathway results.

## 2026-11-29 — GO annotation source

- **Decision:** Use Bioconductor's human `org.Hs.eg.db` package to map human Ensembl gene IDs to GO BP terms, and record the package version.
- **ORA universe detail:** Use the GO-annotated subset of eligible one-to-one pairs tested in both datasets; count and report eligible pairs without GO BP annotations.

## 2026-11-29 — Pathway expectations

- **Decision:** Present GO BP enrichment as exploratory with no pathway specified in advance.
- **Reason:** Avoid biasing the analysis toward expected pathways; interpret the adjusted results after analysis.

## 2026-11-29 — limma variance moderation

- **Decision:** Use limma empirical-Bayes moderation with `trend = TRUE` on the log2(RPKM + 1) expression values.
- **Reason:** This allows variance moderation to vary with average expression, which may be appropriate for transformed RPKM data.
- **Validation:** Inspect the mean-variance relationship as part of model diagnostics.

## 2026-11-29 — Sample QC and exclusions

- **Decision:** Use sample-level QC plots to flag unusual samples, but do not exclude samples automatically.
- **Review rule:** If an exclusion is proposed, establish a specific metadata or technical reason, discuss it before applying it, and document the decision.

## 2026-11-30 — Exclude repeated human Ensembl Gene IDs

- **Decision:** Exclude every row carrying a repeated Ensembl `Gene` feature ID from the primary human analysis. Do not combine or average duplicate rows. Preserve the downloaded source matrix unchanged and save the excluded IDs in `results/tables/GSE116250_excluded_duplicate_gene_ids.txt`.
- **Reason:** Most repeated-ID rows have different expression values and their origins cannot be resolved confidently from the available matrix annotation. Excluding all rows for each repeated ID avoids an arbitrary choice or aggregation before differential expression and ortholog mapping.
- **Observed counts:** The source matrix has 57,974 feature rows and 57,849 distinct Ensembl Gene IDs. There are 119 repeated IDs affecting 244 source rows. Excluding all rows for those IDs leaves 57,730 rows representing 57,730 unique IDs. The 244 affected rows are removed as gene records; the 119 repeated identifiers are the excluded gene IDs.
- **Outputs:** Keep the original file `data/raw/GSE116250_rpkm.txt.gz` unchanged. Use the derived, duplicate-ID-excluded matrix `data/processed/GSE116250_rpkm_unique_gene_ids.txt.gz` as the human input for subsequent expression filtering. The detailed summary is `results/tables/GSE116250_duplicate_id_exclusion_summary.md`.
- **Validation and boundary:** Confirm the derived matrix has unique feature IDs and reconcile source, excluded, and retained counts. This exclusion is separate from the planned RPKM >= 1 in at least two samples filter. No expression filtering or limma analysis has been run; pause for user review of the duplicate-ID findings before proceeding.

## 2026-11-30 — Expression preprocessing and sample QC

- **Authorization:** The user approved proceeding from duplicate-ID review to expression preprocessing and sample QC, with an explicit stop before limma.
- **Work performed:** Confirmed the supplied GEO matrices are labeled as RPKM; selected human DCM/NF samples and mouse Day 21 TAC/Sham samples by exact manifest-to-matrix reconciliation; applied the agreed RPKM >= 1 in at least two replicates in either group rule; transformed retained values with log2(RPKM + 1); saved derived matrices and expression distribution, PCA, and sample-correlation outputs. No additional between-sample normalization or sample exclusion was applied.
- **Counts:** Human: 57,730 features entering expression filtering, 21,975 retained, 35,755 removed. Mouse: 23,951 entering, 12,310 retained, 11,641 removed.
- **QC issue for review:** The selected human matrix contains 537 values exactly equal to 999999999 across 59 features and all 51 selected samples. This is implausible as ordinary RPKM, but its meaning is not established. These values were not altered or removed; the human filter, transformation, PCA, and correlation calculations included them. The human preprocessing and QC are provisional pending user interpretation. A cell-level audit is saved at `results/tables/GSE116250_extreme_value_audit_gt_1e6.csv`.
- **Validation:** Both original GEO matrix checksums match the acquisition record. Filter counts reconcile; saved transformed matrices were reread and checked against the computed values, feature IDs, dimensions, and sample order. Differential-expression, ortholog, and pathway analyses were not run.

## 2026-11-30 — Exclude human genes containing the sentinel value

- **Decision:** At the user's direction, remove every human feature row containing the exact value `999999999` rather than replacing any value with zero. Keep original GEO files unchanged.
- **Application:** Search the duplicate-ID-excluded human matrix across all 64 human sample columns, including ICM columns, before the DCM-versus-NF expression filter. This removes genes if the sentinel occurs in any human sample, even if only in an excluded ICM sample.
- **Observed counts:** 65 feature rows containing 656 sentinel-valued cells were excluded. Of the 57,730 unique-ID human features, 57,665 entered expression filtering; 21,910 passed and 35,755 failed the RPKM threshold. Total removed from the 57,730 starting features: 35,820 (65 sentinel-bearing plus 35,755 expression-filter removals). Mouse results remained 12,310 retained and 11,641 expression-filter removals from 23,951 input features.
- **QC:** Regenerated distributions, PCA, correlation plots, transformed matrices, and validation outputs for both datasets. Human PCA PC1/PC2 explain 12.94%/6.32%; mouse 33.76%/22.31%. Human DCM28 remains the lowest mean-correlation sample (0.8969), then DCM19 (0.9253); no samples were removed. Mouse mean sample-correlation range is 0.9543–0.9652.
- **Audit and validation:** Save the excluded gene list at `results/tables/GSE116250_excluded_999999999_genes.csv` and cell audit at `results/tables/GSE116250_999999999_cell_audit.csv`. Reconcile the removal set and counts; verify filtered feature IDs, sample IDs/order, transformed values, and unchanged source checksums. Final QC is complete and awaits user review. limma and downstream analyses were not run.

## 2026-11-30 — QC approval and limma differential-expression analysis

- **Authorization:** The user reviewed and approved the preprocessing and QC results, instructed that preprocessing/QC not be rerun, and authorized limma analysis for both planned comparisons. Ortholog mapping and pathway enrichment are explicitly deferred until the user reviews the limma results.
- **Work performed:** Used the existing filtered `log2(RPKM + 1)` matrices and verified selected sample columns against the GEO sample manifest. Fit group-only limma models for human DCM minus NF (37 vs 14 samples) and mouse TAC Day 21 minus Sham Day 21 (3 vs 3 samples), using `eBayes(trend = TRUE)` and BH adjustment. No additional normalization or sample exclusions were applied.
- **Results:** Human: 57,665 features entered the approved expression filter, 21,910 were retained and tested, and 8,497 met BH adjusted p < 0.05. Mouse: 23,951 entered, 12,310 were retained and tested, and 4 met BH adjusted p < 0.05. The saved effect estimate is the experimental-minus-control difference in mean log2(RPKM + 1), under the column `delta_log2_rpkm_plus1`.
- **Validation:** Confirmed matrix dimensions and selected groups; independently checked the limma contrast against the direct difference in group means; checked saved BH values against `p.adjust(..., method = "BH")`; checked DEG membership and counts against adjusted p < 0.05. Inspected volcano plots and mean-variance diagnostics. R 4.5.2 and limma 3.66.0 were used.
- **Outputs:** Reproducible script `scripts/05_limma_differential_expression.R`; full ranked tested-gene tables and DEG subsets for each dataset; `limma_analysis_summary.csv`, `limma_samples_used.csv`, and `limma_session_info.txt`; volcano and mean-variance figures for each dataset. Results await user review. No ortholog mapping, cross-species comparison, or pathway analysis has been run.

## 2026-12-01 — Limma approval and ortholog/shared-DEG comparison

- **Authorization:** The user reviewed the limma results, manually verified BH-adjusted p-values, approved the step, and authorized one-to-one ortholog mapping and shared-DEG comparison. GO BP enrichment remains deferred until review of these results.
- **Work performed:** Mapped tested GEO features to stable Ensembl gene IDs, queried Ensembl Compara release 116 for human–mouse orthology, retained only unambiguous one-to-one pairs tested in both datasets, joined the reviewed limma results, and classified pairs using the approved BH threshold and signed $Δ\log_2(\mathrm{RPKM}+1)$ estimates. The full mapping audit retains unmatched and ambiguous features. No GO analysis was run.
- **Results:** 21,910 human and 12,310 mouse features were tested; 9,698 eligible tested one-to-one pairs were compared. There were no pairs significant in both datasets, hence no concordant shared DEGs, direction-discordant pairs, or significant pairs with an indeterminate sign. The mouse limma table contained 4 DEGs; their mapping eligibility is detailed in `results/tables/mouse_DEG_ortholog_status.csv`.
- **Validation and outputs:** Saved feature-level mapping and source provenance, pair-level results, mapping summary, validation checks, software session information, and a scatterplot of all eligible tested pairs. See `scripts/06_ortholog_shared_deg.R` and `report/ortholog_mapping_shared_deg_summary.md`. The workflow stops before GO BP enrichment for user review.

## 2026-12-02 — Combine mouse Day 7 and Day 21 samples

- **Decision and authorization:** The user directed combining GEO-identified Day 7 and Day 21 TAC samples into one TAC group and Day 7 and Day 21 Sham samples into one Sham group. Fit a group-only limma model without a time-point covariate. Use the existing human limma results without rerunning human analysis.
- **Sample verification before analysis:** Reconciled all 24 mouse GSM records from the GEO SOFT metadata and all 24 raw matrix sample columns against the manifest. The selected 12 samples matched by GSM accession and matrix title: GSM2720005–GSM2720010 (Day 7) and GSM2720011–GSM2720016 (Day 21). Each day contains TAC n=3 and Sham n=3, yielding combined TAC n=6 and Sham n=6. Days 2 and 4 remain excluded. The verified sample IDs and groups are saved in the combined sample validation table.
- **Limitation:** Pooling the two time points without adjustment may introduce time-related variability. The combined estimate is not a Day 21-specific effect and must not be described or interpreted as such.
- **Reproducibility:** Preserve prior Day 21-only tables, figures, and report unchanged. Save new mouse preprocessing, QC, limma, mapping, and shared-DEG results with explicit combined Day 7/Day 21 names. Human results remain unchanged. Stop after the updated ortholog/shared-DEG comparison; GO enrichment remains deferred for user review.

## 2026-12-02 — Combined Day 7/Day 21 analysis and shared DEG results

- **Work performed:** Verified the selected GEO metadata and matrix sample IDs before analysis; reran mouse preprocessing, expression filtering, QC, and group-only limma using the combined Day 7/Day 21 groups. Reused the existing human limma results without rerunning human analysis. Remapped stable IDs and redid the release-116 one-to-one ortholog and shared-DEG comparison. Prior Day 21-only result files remain under their prior names.
- **Mouse results:** 12 samples (TAC 6, Sham 6); 23,951 features before filtering, 12,905 retained/tested, 11,046 filtered out, and 2,438 BH-significant DEGs. All sample, expression-filter, transformation, limma, and checksum checks passed; no QC-based sample exclusions were made.
- **Cross-species results:** 21,910 human and 12,905 mouse features tested; 9,995 eligible tested one-to-one ortholog pairs. There were 801 pairs significant in both species: 503 direction-concordant and 298 direction-discordant; zero had an indeterminate zero sign. Mouse stable-ID mapping yielded 11,746 unambiguous, 1,120 unmatched, and 39 ambiguous features. The feature-level audit reports all remaining nonqualifying orthology statuses.
- **Limitation and boundary:** The combined mouse model has no time-point covariate; time-related variability may contribute, and the result is not Day 21-specific. No GO BP enrichment was run; stop for user review.
- **Outputs:** See `report/ortholog_mapping_shared_deg_summary.md`, scripts `07`, `08`, and `09`, and the `_combined_day7_day21` output tables and figures under `results/`.

## 2026-12-02 — Consolidate the analysis scripts

- **Decision and scope:** The user requested one active pipeline in scripts `04`–`06`: preprocessing/QC for both datasets, separate group-only human and combined-mouse limma models, and updated one-to-one ortholog/shared-DEG comparison. The approved methods and result definitions remain unchanged. No GO enrichment was authorized.
- **Work performed:** Updated `04_expression_preprocessing_qc.R` and `05_limma_differential_expression.R`, and integrated the combined-time-point ortholog workflow into `06_ortholog_shared_deg.R`. Re-ran the unified scripts in sequence. Archived the former split scripts `07`–`09` under `scripts/archive/`. Updated `scripts/README.md`, the project README, and the validation/report documentation.
- **Verification:** Both source GEO checksums remain unchanged. The regenerated human full limma table (21,910 tested; 8,497 DEGs), combined mouse full limma table (12,905 tested; 2,438 DEGs), and full ortholog-pair table (9,995 pairs) match their approved pre-refactor tables exactly. Preprocessing/QC validation passed 9/9 checks; limma passed 8/8 checks for each species; ortholog mapping and classification passed 13/13 checks.
- **Shared DEG reconciliation:** 503 concordant plus 298 discordant pairs equals all 801 orthologs significant in both datasets. The plot was regenerated from the pair table, and the saved validation confirms plotted classes match each row's `shared_deg_class`.
- **Reproducibility and limitation:** Historical Day 21-only mouse results remain at their original paths; prior generic summaries are retained with `_day21_only` names. Active combined-mouse outputs keep the `_combined_day7_day21` suffix. Pooling Days 7 and 21 without adjustment may introduce time-related variability; the estimate is not Day 21-specific. Stop here for review; GO enrichment has not been started.
- **Outputs:** See `scripts/README.md`, `notebooks/combined_day7_day21_ortholog_limma_validation.md`, and `report/ortholog_mapping_shared_deg_summary.md`.
