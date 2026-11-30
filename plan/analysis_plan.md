# Analysis Plan: Human DCM and Mouse TAC Day 21 RNA-seq

**Status:** Approved analysis plan. The user approved the human duplicate-ID exclusion and the expression preprocessing/QC step. Preprocessing and QC were run on 2026-11-30, and the original GEO matrices remain unchanged. The human matrix contains 537 values exactly equal to 999999999 across 59 features and all 51 selected samples; their meaning is unresolved. Current human filtering, transformation, and QC include these values unchanged and are provisional pending user review. Do not proceed to limma, ortholog mapping, or pathway analysis until the value is interpreted and the QC outputs are reviewed.

**Project question:** Do human dilated cardiomyopathy (DCM) and mouse transverse aortic constriction (TAC) at Day 21 share differentially expressed genes and biological processes, and do mapped one-to-one orthologs show concordant directions and similar per-species expression differences?

## 1. Decisions from the interview

- Use GEO processed RPKM matrices: GSE116250 for human and GSE101977 for mouse. Do not use raw reads or DESeq2.
- Human comparison: DCM versus non-failing (NF); exclude ischemic cardiomyopathy (ICM). Use a group-only model; do not adjust for age or sex. Note these as possible confounders/limitations.
- Mouse comparison: TAC Day 21 versus Sham Day 21 only, using a group-only model.
- Use GEO RPKM values without extra between-sample normalization. Transform both datasets as $\log_2(\mathrm{RPKM}+1)$.
- Retain a gene if RPKM is at least 1 in at least two biological samples in either group. Apply the rule separately to each dataset and report pre-filter, retained, and removed gene counts.
- Use limma with empirical-Bayes moderation allowing an intensity trend (`eBayes(trend = TRUE)`).
- Call per-species DEGs at Benjamini-Hochberg (BH) adjusted $p<0.05$, with no minimum effect-size cutoff.
- Define the effect estimate as the experimental-minus-control difference in mean $\log_2(\mathrm{RPKM}+1)$: DCM minus NF for human and TAC Day 21 minus Sham Day 21 for mouse. Label it $\Delta\log_2(\mathrm{RPKM}+1)$ or “expression difference,” never conventional log2 fold change. Rename limma's default `logFC` field in saved results.
- Use Ensembl Compara one-to-one orthologs. Preserve GEO feature IDs for expression analysis; use stable Ensembl gene IDs where unambiguous for orthology and human gene symbols mainly for display. Record the Ensembl release and report mapped, unmatched, and ambiguous identifiers without silent collapsing or loss.
- Primary shared DEGs: one-to-one orthologs with adjusted $p<0.05$ in both datasets and the same sign for the per-species expression difference. Report significant orthologs with opposite signs separately as direction-discordant.
- Use GO Biological Process (GO BP) over-representation analysis (ORA) on the primary concordant shared set. Use human identifiers and Bioconductor `org.Hs.eg.db`, recording its version. Use BH adjusted $p<0.05$ for pathway terms. The background is the GO-annotated subset of one-to-one pairs that passed filtering and were tested in both datasets; count eligible pairs without GO BP annotation.
- Treat pathway analysis as exploratory; no pathway is pre-specified.
- Prepare a compact report focused on the cross-species gene comparison and pathway results, with full analysis tables and supporting QC outputs saved separately.

## 2. Dataset and sample design

### Human: GSE116250

The GEO record describes 37 DCM, 13 ICM, and 14 NF human left-ventricle samples. Exclude all ICM samples. The planned contrast is DCM (experimental) minus NF (control), expected to include 37 DCM and 14 NF biological samples if all listed samples have usable RPKM columns. The sample manifest must be reconciled to the actual matrix before analysis; the stated counts are not a reason to invent or silently drop samples.

### Mouse: GSE101977

Use only the GEO-identified Day 21 TAC and Day 21 Sham biological replicates. The GEO metadata indicates three samples per group. Exclude all other days and conditions. Verify exact GSM IDs, day labels, group labels, and replicate counts against the matrix columns before analysis.

### Design assumptions

- Each selected column represents one biological replicate and is independent for the planned group comparison.
- The models are group-only as selected in the interview. Human age and sex are not covariates; possible confounding is a limitation. No undocumented group or covariate will be inferred.
- The mouse Day 21 subset is small (three replicates per group according to GEO metadata), so statistical power may be limited.

## 3. Data acquisition and provenance

1. Retrieve the processed RPKM matrices and relevant sample metadata from the public GEO records. Do not retrieve SRA reads or substitute a raw-count workflow.
2. Save downloaded source files under `data/raw/` without modifying them. Record GEO access date, source URLs/file names, file sizes and checksums where practical, and the R/Bioconductor and annotation package versions used.
3. Create a sample manifest with GEO accession, GSM ID, species, condition, day where applicable, and inclusion/exclusion status with reason. Confirm the sample manifest against every matrix column.
4. Before modeling, verify matrix orientation, numeric values, non-negativity, finite values, feature IDs, sample IDs, and presence of the planned groups. Confirm that no ICM or non-Day-21 mouse samples enter the respective contrasts.

If the GEO matrix differs from the record, contains missing/ambiguous sample labels, or has unexplained missing/non-finite values, stop and resolve the discrepancy with the user before analysis. Do not impute, relabel, or remove samples silently.

## 4. Expression processing and QC

1. Preserve the original GEO RPKM matrices in `data/raw/`; do not modify them.
2. Before expression filtering or ortholog mapping, exclude from the primary human analysis every row whose Ensembl `Gene` feature ID occurs more than once. Do not average or combine duplicate rows. The completed audit found 119 repeated IDs covering 244 source rows; the derived human matrix retains 57,730 rows with 57,730 unique IDs. The 119 excluded IDs are listed in `results/tables/GSE116250_excluded_duplicate_gene_ids.txt`, and the derived matrix is `data/processed/GSE116250_rpkm_unique_gene_ids.txt.gz`. This is an identifier-resolution exclusion only, not the agreed RPKM expression filter. The source matrix SHA-256 is recorded in the exclusion summary.
3. Verify that the derived human matrix contains no duplicated Ensembl Gene IDs before continuing. Confirm the source row count, excluded ID count and row count, retained row count, and unique-ID count against the audit summary.
4. Preserve the original GEO feature IDs in all subsequent analysis tables; do not replace analysis identifiers with gene symbols.
5. Use the supplied RPKM values as provided; do not apply quantile normalization or another between-sample normalization.
6. Plot and inspect per-sample expression distributions on the original RPKM scale and after $\log_2(\mathrm{RPKM}+1)$. Use boxplots and/or density plots to check ranges, skew, zeros, and whether samples behave plausibly after transformation.
7. Apply the agreed expression filter separately per dataset after the human duplicate-ID exclusion. For each gene, retain it if at least two samples in the experimental group have RPKM $\ge 1$ or at least two samples in the control group have RPKM $\ge 1$. Report the number of genes entering the expression filter, retained, and removed for each dataset; for human, the starting set is the 57,730 unique-ID rows.
8. Use the filtered transformed matrices for sample-level QC. Generate PCA and sample-correlation plots to flag unusual samples. A sample that separates in PCA is not by itself grounds for exclusion. Keep all metadata-verified samples unless a specific identity or technical problem is established; discuss and document a proposed exclusion before applying it.
9. During later annotation, report ambiguous feature-to-Ensembl mappings and ortholog relationships without silently selecting among mappings or collapsing rows.

## 5. Differential expression analysis

Analyze each dataset independently in R with limma:

1. Build a group-only design for the selected samples.
2. Fit the filtered $\log_2(\mathrm{RPKM}+1)$ expression matrix with `lmFit`.
3. Define the contrasts in experimental-minus-control order: human DCM minus NF; mouse TAC Day 21 minus Sham Day 21.
4. Apply `contrasts.fit` and empirical-Bayes moderation with `eBayes(trend = TRUE)`.
5. Adjust p-values over tested genes separately for each dataset using BH. A DEG is a tested gene with adjusted $p<0.05$. Do not add an effect-size cutoff.
6. Interpret the contrast coefficient as $\Delta\log_2(\mathrm{RPKM}+1)$, the difference in mean transformed expression. Rename limma's `logFC` output column to an explicit field such as `delta_log2_rpkm1` and use the agreed label in all tables and figures.

The RPKM-based effect estimate is not a conventional log2 fold change in raw abundance. Human and mouse estimates come from distinct datasets and species-specific matrices; compare their signs and patterns and describe numerical magnitudes cautiously. Do not compare raw expression values directly between species or claim that a one-unit difference has identical biological meaning in both datasets.

## 6. Ortholog mapping and shared-gene comparison

1. Map original feature IDs unambiguously to stable Ensembl gene IDs where possible. Use the selected Ensembl Compara release to identify one-to-one human-mouse orthologs; record the release/date and mapping fields.
2. Preserve the original dataset IDs and ortholog IDs in the joined table. Add symbols for readable presentation only.
3. Audit and report counts of IDs mapped successfully, unmatched, ambiguous, and failing the one-to-one orthology requirement. Do not silently collapse duplicate genes or choose among ambiguous pairs.
4. Join the per-species limma results by the one-to-one ortholog pair. Include each species' $\Delta\log_2(\mathrm{RPKM}+1)$, raw p-value, BH-adjusted p-value, and sign.
5. Classify pairs as:
   - **Primary shared, direction-concordant DEG:** adjusted $p<0.05$ in both species and the same non-zero sign for the two expression differences.
   - **Direction-discordant significant ortholog:** adjusted $p<0.05$ in both species and opposite signs.
   - **Other tested ortholog pairs:** all other eligible pairs, retained in the full joined results table for context.
6. Plot human versus mouse expression differences for all eligible tested one-to-one ortholog pairs. Highlight the primary concordant set, direction-discordant significant pairs, and other pairs. Do not calculate a correlation statistic; the scatterplot is the selected summary.

## 7. GO BP pathway analysis

1. Run over-representation analysis on the primary shared, direction-concordant DEG set using human Ensembl IDs and GO BP annotations from `org.Hs.eg.db`.
2. Define the eligible universe as one-to-one ortholog pairs that passed expression filtering and were tested in both species, restricted to pairs with a usable GO BP annotation. Report the number of eligible tested pairs without GO BP annotation.
3. Use a one-sided over-representation test and BH-adjust p-values across tested GO BP terms. Call terms enriched at adjusted $p<0.05$. Save the full tested-term results, not only significant terms.
4. Record R/Bioconductor and `org.Hs.eg.db` versions and the GO annotation version available through that package. GO BP terms may overlap or be redundant; report results as exploratory and do not select only expected pathways.
5. If the concordant DEG set or the annotated universe is too small for interpretable enrichment, report that limitation rather than changing the gene threshold or pathway definition after seeing results.

## 8. Expected outputs

The analysis is expected to produce auditable outputs; the number of DEGs, shared orthologs, and significant pathways is not guaranteed in advance.

### Tables

- Verified sample manifest and group counts for each dataset.
- Human duplicate-ID exclusion audit and excluded-ID list: source rows/IDs, repeated IDs excluded, all affected rows removed, retained rows, and the remaining-ID uniqueness check.
- Per-dataset expression-filter summary: genes entering the expression filter, retained, and removed (for human, after the duplicate-ID exclusion).
- Full limma results per dataset, including original feature ID, display symbol where available, average expression, $\Delta\log_2(\mathrm{RPKM}+1)$, raw p-value, and BH-adjusted p-value.
- Per-dataset DEG subsets at adjusted $p<0.05$.
- A concise DEG-count summary for the report: total significant human DCM-versus-NF DEGs; total significant mouse TAC Day 21-versus-Sham Day 21 DEGs; one-to-one ortholog pairs significant in both datasets regardless of direction; primary direction-concordant shared DEGs; and direction-discordant shared DEGs. Define “significant” using the existing BH-adjusted $p<0.05$ rule. If any pair is significant in both but has a zero or otherwise indeterminate effect sign, show that count separately so the shared-significant total is transparent and the concordant/discordant categories are not forced.
- Ortholog mapping audit with mapped, unmatched, ambiguous, and non-one-to-one counts.
- Full paired one-to-one ortholog table plus separate concordant and direction-discordant significant lists.
- Full GO BP ORA results, with significant terms identified by adjusted $p<0.05$.

Include the DEG-count summary in the report's results overview and save the underlying count table under `results/tables/`. Counts are analysis outputs to be calculated after plan approval; do not imply expected numeric values in advance.

### Figures and report

- QC figures: pre- and post-transformation expression distributions, PCA, and sample-correlation views. Inspect these even if they are kept outside the compact report.
- Compact report figures: the cross-species effect-estimate scatterplot and GO BP ORA dot plot (if terms meet the reporting criteria).
- Save useful supporting plots, including per-species volcano plots if produced, under `results/figures/`; use $\Delta\log_2(\mathrm{RPKM}+1)$ labels rather than “log2FC.”
- Keep detailed tables under `results/tables/` and summarize key methods, results, and limitations in `report/`.

## 9. Validation and reproducibility checklist

- Confirm the expression matrix columns match the verified manifest and selected GEO samples exactly; verify human ICM exclusion and mouse Day 21-only selection.
- Confirm that only finite, non-negative RPKM values enter the transformation; verify that $\log_2(\mathrm{RPKM}+1)$ is finite.
- For the human duplicate-ID exclusion, reconcile 57,974 source rows, 57,849 distinct source IDs, 119 repeated IDs, 244 affected source rows removed, and 57,730 retained rows/unique IDs. Independently confirm that all retained human Ensembl Gene IDs are unique and that the raw source matrix checksum matches its recorded value. Confirm the exclusion list contains each repeated ID once. Do not alter the raw matrix.
- Check pre/post-transform distributions and PCA/correlation plots; record flags and any discussed sample-exclusion decision.
- Reconcile expression-filter input, retained, and removed gene counts for both datasets; for human, the expression-filter input is the unique-ID derived matrix. Verify the group-specific RPKM filter implementation.
- Confirm group-only design matrices and contrast signs using the stated experimental-minus-control order. Validate each contrast independently on a small deterministic expression fixture with known group means: an experimental-group increase must yield a positive estimate and an experimental-group decrease must yield a negative estimate, for both DCM minus NF and TAC Day 21 minus Sham Day 21. This checks contrast orientation without using the GEO results to define the expected answer.
- Check the limma output for finite estimates, p-values in $[0,1]$, BH-adjusted p-values in $[0,1]$, and the expected field label `delta_log2_rpkm1` (or its approved equivalent).
- Independently validate ortholog mapping using a small fixed known-answer fixture that is separate from the analysis datasets and frozen before production mapping. Include verified one-to-one human-mouse pairs, a known unmatched case, and a known non-one-to-one/ambiguous case, with expected stable IDs and status supported by an independent reference. Check that qualifying pairs are one-to-one and unique, and that unmatched or ambiguous cases are reported in their expected categories. Record the fixture's reference and annotation/release details.
- Independently validate shared-DEG classification using a hand-built fixture with pre-specified adjusted p-values and expression-difference signs. Its expected cases must include: significant in both with the same sign (concordant); significant in both with opposite signs (discordant); significant in only one dataset; significant in neither; and a zero/indeterminate sign edge case. Confirm that the first two are classified as concordant and discordant, respectively; that one-sided and non-significant cases are not counted as shared-significant; that a both-significant zero/indeterminate case remains in the shared-significant total but is not mislabeled as concordant or discordant; and that the summary counts reconcile to the row-level classifications.
- Confirm the shared concordant and discordant classifications from both adjusted p-values and effect-estimate signs; reconcile all tested one-to-one pairs to the mapping audit and the DEG-count summary.
- Confirm the ORA universe contains only eligible, tested, GO-annotated one-to-one pairs, and document the tested-term and annotation counts.
- Save software/package versions, GEO and Ensembl release details, parameters, and input file checksums with the results.
- Keep the expected answers for the ortholog, classification, and contrast-direction fixtures independent of the production result-generating steps, and record the pass/fail outcome of each validation in the reproducibility notes. Implement and run these checks only after the analysis plan is approved; they are planned validation steps and have not been run during plan preparation.

## 10. Limitations and interpretation

- Human age and sex are not adjusted for and may confound the DCM-versus-NF comparison.
- Processed RPKM values inherit the GEO submitters' quantification and normalization choices; results depend on the submitted matrices and their annotations.
- The mouse Day 21 group size is small, which may limit power. A lack of significant shared genes or pathways would not establish that the model and human disease have no shared biology.
- The analysis tests association with group status, not causality. It cannot establish that TAC reproduces all aspects of human DCM.
- Ortholog mapping and GO annotation are incomplete and version-dependent. Mapping and annotation losses will be shown explicitly.
- Effect estimates are differences on separately transformed species-specific RPKM matrices, not conventional log2 fold changes. Cross-species effect-magnitude comparisons require caution.

## 11. Approval boundary

The analysis plan has been approved. Expression matrices and sample metadata have been downloaded and verified, and the human duplicate-ID exclusion has been applied to a derived matrix only. The current review gate is the duplicate-ID exclusion report: do not proceed to expression filtering or limma until the user has reviewed these findings. After review, continue with the approved workflow; the original GEO matrices must remain unchanged.
