# Analysis Plan: Human DCM and Combined Mouse TAC Day 7/Day 21 RNA-seq

> **Workflow status:** This document preserves the approved scientific rationale and decisions. The 2026-12-02 checkpoint that deferred GO BP was superseded when the downstream workflow was completed. The current executable sequence and complete file paths are in the root [`README.md`](../README.md).

**Status:** Approved analysis workflow finalized. Scripts 00–05 and their outputs have been validated. The standalone Ensembl Compara Release 116 reference retrieval and Scripts 06–07 have been completed, and reproducibility verification was completed separately. Historical Day 21-only results remain preserved under `results/archive/` and are not active inputs.

**Project question:** Do human dilated cardiomyopathy (DCM) and mouse transverse aortic constriction (TAC; Day 7 and Day 21 samples combined within group) share differentially expressed genes, and do mapped one-to-one orthologs show concordant directions and similar per-species expression differences?

## Current finalized workflow and file handoffs

Run from the project root in the order shown. The README contains the exact command, package, and complete output list for each script; this table records the active dependency chain.

| Step | Inputs / source | Main outputs passed forward |
|---|---|---|
| 00–01: GEO acquisition and sample verification | NCBI GEO GSE116250 and GSE101977 source files; `data/raw/` files are checksum-verified | Four GEO source files in `data/raw/`; `results/tables/sample_manifest.csv` |
| 02–03: human identifier and sentinel audits | Human GEO matrix; sample manifest | `data/processed/GSE116250_rpkm_unique_gene_ids.txt.gz`; `data/processed/GSE116250_rpkm_unique_no_sentinel.txt.gz`; audit tables in `results/tables/` |
| 04: preprocessing and QC | Sample manifest; derived human matrices; mouse GEO matrix; human exclusion audits | Filtered log2(RPKM + 1) human and combined Day 7/Day 21 mouse matrices in `data/processed/`; QC tables and figures in `results/` |
| 05: limma | Sample manifest, expression-filter summary, and the two processed expression matrices | Human and combined-mouse all-tested and DEG tables under `results/tables/`; limma diagnostics and validation outputs under `results/` |
| Ensembl Release 116 retrieval | Release-pinned Ensembl Compara BioMart at `https://jun2026.archive.ensembl.org/biomart/martservice`: registry, dataset metadata, homology records, and mouse gene catalog; no project-file input | `results/tables/ensembl_compara_release116_human_mouse_records.csv`; `results/tables/ensembl_compara_source_provenance.csv` |
| 06: ortholog and shared-DEG comparison | The two newly generated Ensembl reference files and four Script 05 human/combined-mouse all-tested and DEG tables | Release 116 mapping audits, eligible-pair table, `results/tables/GSE116250_GSE101977_release116_shared_DEGs.csv`, summary/validation/session tables, and ortholog effect scatter in `results/` |
| 07: GO BP enrichment | Current Script 06 `GSE116250_GSE101977_release116_shared_DEGs.csv` and `GSE116250_GSE101977_release116_eligible_one2one_tested_pairs.csv` | Release 116 GO BP mapping, enrichment, parameter, provenance, validation, summary, package/session tables, and `results/figures/GO_BP_dotplot_release116.png` |

The standalone retrieval script creates the reference inputs used by Script 06; Script 06 does not retrieve or use archived reference data. Script 07 uses the current Script 06 results. Files under `results/archive/` are historical preservation copies and must not enter the active workflow.

The retrieval step requires R packages `data.table` and `digest` and Ensembl network access; Scripts 06 and 07 use the dependencies listed in the README. The README is authoritative for each script's exact input/output paths, complete package list, and project-root command.

## 1. Decisions from the interview

- Use GEO processed RPKM matrices: GSE116250 for human and GSE101977 for mouse. Do not use raw reads or DESeq2.
- Human comparison: DCM versus non-failing (NF); exclude ischemic cardiomyopathy (ICM). Use a group-only model; do not adjust for age or sex. Note these as possible confounders/limitations.
- Mouse comparison: combine TAC Day 7 and Day 21 samples as TAC and Sham Day 7 and Day 21 samples as Sham; use a group-only model with no time-point covariate. Do not interpret the effect as Day 21-specific.
- Use GEO RPKM values without extra between-sample normalization. Transform both datasets as $\log_2(\mathrm{RPKM}+1)$.
- Retain a gene if RPKM is at least 1 in at least two biological samples in either group. Apply the rule separately to each dataset and report pre-filter, retained, and removed gene counts.
- Use limma with empirical-Bayes moderation allowing an intensity trend (`eBayes(trend = TRUE)`).
- Call per-species DEGs at Benjamini-Hochberg (BH) adjusted $p<0.05$, with no minimum effect-size cutoff.
- Define the effect estimate as the experimental-minus-control difference in mean $\log_2(\mathrm{RPKM}+1)$: DCM minus NF for human and combined Day 7/Day 21 TAC minus combined Day 7/Day 21 Sham for mouse. Label it $\Delta\log_2(\mathrm{RPKM}+1)$ or “expression difference,” never conventional log2 fold change. Rename limma's default `logFC` field in saved results.
- Use Ensembl Compara one-to-one orthologs. Preserve GEO feature IDs for expression analysis; use stable Ensembl gene IDs where unambiguous for orthology and human gene symbols mainly for display. Record the Ensembl release and report mapped, unmatched, and ambiguous identifiers without silent collapsing or loss.
- Primary shared DEGs: one-to-one orthologs with adjusted $p<0.05$ in both datasets and the same sign for the per-species expression difference. Report significant orthologs with opposite signs separately as direction-discordant.
- Use GO Biological Process (GO BP) over-representation analysis (ORA) on the primary concordant shared set. Use human identifiers and Bioconductor `org.Hs.eg.db`, recording its version. Use BH adjusted $p<0.05$ for pathway terms. The background is the GO-annotated subset of one-to-one pairs that passed filtering and were tested in both datasets; count eligible pairs without GO BP annotation.
- Treat pathway analysis as exploratory; no pathway is pre-specified.
- Prepare a compact report focused on the cross-species gene comparison and pathway results, with full analysis tables and supporting QC outputs saved separately.

## 2. Dataset and sample design

### Human: GSE116250

The GEO record describes 37 DCM, 13 ICM, and 14 NF human left-ventricle samples. Exclude all ICM samples. The planned contrast is DCM (experimental) minus NF (control), expected to include 37 DCM and 14 NF biological samples if all listed samples have usable RPKM columns. The sample manifest must be reconciled to the actual matrix before analysis; the stated counts are not a reason to invent or silently drop samples.

### Mouse: GSE101977

Use the GEO-identified Day 7 and Day 21 samples. Combine the three Day 7 and three Day 21 TAC replicates into TAC (n=6); combine the three Day 7 and three Day 21 Sham replicates into Sham (n=6). Exclude Days 2 and 4 and verify the exact GSM IDs, day labels, groups, and replicate counts against both the GEO SOFT metadata and raw matrix columns before analysis. Historical Day 21-only results are retained unchanged for reproducibility.

### Design assumptions

- Each selected column represents one biological replicate and is independent for the planned group comparison.
- The models are group-only as selected in the interview. Human age and sex are not covariates; possible confounding is a limitation. No undocumented group or covariate will be inferred.
- Each combined mouse group has six biological samples across two time points. Combining time points without adjustment may introduce time-related variability; this result is not a Day 21-specific effect. Day-wise sample counts remain three per group at each time point.

## 3. Data acquisition and provenance

1. Retrieve the processed RPKM matrices and relevant sample metadata from the public GEO records. Do not retrieve SRA reads or substitute a raw-count workflow.
2. Save downloaded source files under `data/raw/` without modifying them. Record GEO access date, source URLs/file names, file sizes and checksums where practical, and the R/Bioconductor and annotation package versions used.
3. Create a sample manifest with GEO accession, GSM ID, species, condition, day where applicable, and inclusion/exclusion status with reason. Confirm the sample manifest against every matrix column.
4. Before modeling, verify matrix orientation, numeric values, non-negativity, finite values, feature IDs, sample IDs, and presence of the planned groups. Confirm that no ICM samples enter the human contrast and that only mouse Day 7 and Day 21 TAC/Sham samples enter the combined mouse contrast; exclude mouse Days 2 and 4.

If the GEO matrix differs from the record, contains missing/ambiguous sample labels, or has unexplained missing/non-finite values, stop and resolve the discrepancy with the user before analysis. Do not impute, relabel, or remove samples silently.

## 4. Expression processing and QC

1. Preserve the original GEO RPKM matrices in `data/raw/`; do not modify them.
2. Before expression filtering or ortholog mapping, exclude from the primary human analysis every row whose Ensembl `Gene` feature ID occurs more than once. Do not average or combine duplicate rows. The completed audit found 119 repeated IDs covering 244 source rows; the derived human matrix retains 57,730 rows with 57,730 unique IDs. The 119 excluded IDs are listed in `results/tables/GSE116250_excluded_duplicate_gene_ids.txt`, and the derived matrix is `data/processed/GSE116250_rpkm_unique_gene_ids.txt.gz`. This is an identifier-resolution exclusion only, not the agreed RPKM expression filter. The source matrix SHA-256 is recorded in the exclusion summary.
3. Verify that the derived human matrix contains no duplicated Ensembl Gene IDs before continuing. Confirm the source row count, excluded ID count and row count, retained row count, and unique-ID count against the audit summary.
4. In response to the user's QC review, scan every human matrix sample column in the duplicate-ID-excluded derived matrix for the exact value `999999999`. Exclude every feature row containing that value, including rows with sentinel cells only in ICM samples. Do not replace individual cells or alter either GEO source file. Save the excluded feature IDs and a cell-level audit under `results/tables/`; report feature rows removed and sentinel-valued cells.
5. Preserve the original GEO feature IDs in all subsequent analysis tables; do not replace analysis identifiers with gene symbols.
6. Use the supplied RPKM values as provided for retained features; do not apply quantile normalization or another between-sample normalization.
7. Plot and inspect per-sample expression distributions on the original RPKM scale and after $\log_2(\mathrm{RPKM}+1)$. Use boxplots and/or density plots to check ranges, skew, zeros, and whether samples behave plausibly after transformation.
8. Apply the agreed expression filter separately per dataset. For human, apply it after duplicate-ID and sentinel-bearing feature exclusions; for each gene, retain it if at least two samples in the experimental group have RPKM $\ge 1$ or at least two samples in the control group have RPKM $\ge 1$. Report features entering expression filtering, retained, and removed by that filter, alongside sentinel exclusions and total removed. For mouse, report features entering the filter, retained, and removed.
9. Use the filtered transformed matrices for sample-level QC. Generate PCA and sample-correlation plots to flag unusual samples. A sample that separates in PCA is not by itself grounds for exclusion. Keep all metadata-verified samples unless a specific identity or technical problem is established; discuss and document a proposed exclusion before applying it.
10. During later annotation, report ambiguous feature-to-Ensembl mappings and ortholog relationships without silently selecting among mappings or collapsing rows.

## 5. Differential expression analysis

Analyze each dataset independently in R with limma:

1. Build a group-only design for the selected samples.
2. Fit the filtered $\log_2(\mathrm{RPKM}+1)$ expression matrix with `lmFit`.
3. Define contrasts in experimental-minus-control order: human DCM minus NF; mouse combined Day 7/Day 21 TAC minus combined Day 7/Day 21 Sham.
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
- Human sentinel-bearing feature exclusion list and cell-level audit, with counts separated from expression-filter removals.
- Per-dataset expression-filter summary: genes entering the expression filter, retained, and removed (for human, after duplicate-ID and sentinel-bearing feature exclusions).
- Full limma results per dataset, including original feature ID, display symbol where available, average expression, $\Delta\log_2(\mathrm{RPKM}+1)$, raw p-value, and BH-adjusted p-value.
- Per-dataset DEG subsets at adjusted $p<0.05$.
- A concise DEG-count summary for the report: total significant human DCM-versus-NF DEGs; total significant mouse combined Day 7/Day 21 TAC-versus-Sham DEGs; one-to-one ortholog pairs significant in both datasets regardless of direction; primary direction-concordant shared DEGs; and direction-discordant shared DEGs. Define “significant” using the existing BH-adjusted $p<0.05$ rule. If any pair is significant in both but has a zero or otherwise indeterminate effect sign, show that count separately so the shared-significant total is transparent and the concordant/discordant categories are not forced.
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

- Confirm the expression matrix columns match the verified manifest and selected GEO samples exactly; verify human ICM exclusion and mouse Day 7/Day 21 selection, including three biological samples per condition at each day and six per combined condition.
- Confirm that only finite, non-negative RPKM values enter the transformation; verify that $\log_2(\mathrm{RPKM}+1)$ is finite.
- For the human duplicate-ID exclusion, reconcile 57,974 source rows, 57,849 distinct source IDs, 119 repeated IDs, 244 affected source rows removed, and 57,730 retained rows/unique IDs. Independently confirm that all retained human Ensembl Gene IDs are unique and that the raw source matrix checksum matches its recorded value. Confirm the exclusion list contains each repeated ID once. Do not alter the raw matrix.
- Check pre/post-transform distributions and PCA/correlation plots; record flags and any discussed sample-exclusion decision.
- Reconcile human duplicate-ID, sentinel-bearing feature, and expression-filter counts separately and in total; reconcile mouse expression-filter input, retained, and removed counts. Verify that no sentinel-bearing human feature reaches transformation or QC and verify the group-specific RPKM filter implementation.
- Confirm group-only design matrices and contrast signs using the stated experimental-minus-control order. Validate each contrast independently on a small deterministic expression fixture with known group means: an experimental-group increase must yield a positive estimate and an experimental-group decrease must yield a negative estimate, for both DCM minus NF and combined TAC minus Sham. This checks contrast orientation without using the GEO results to define the expected answer.
- Check the limma output for finite estimates, p-values in $[0,1]$, BH-adjusted p-values in $[0,1]$, and the expected field label `delta_log2_rpkm1` (or its approved equivalent).
- Independently validate ortholog mapping using a small fixed known-answer fixture that is separate from the analysis datasets and frozen before production mapping. Include verified one-to-one human-mouse pairs, a known unmatched case, and a known non-one-to-one/ambiguous case, with expected stable IDs and status supported by an independent reference. Check that qualifying pairs are one-to-one and unique, and that unmatched or ambiguous cases are reported in their expected categories. Record the fixture's reference and annotation/release details.
- Independently validate shared-DEG classification using a hand-built fixture with pre-specified adjusted p-values and expression-difference signs. Its expected cases must include: significant in both with the same sign (concordant); significant in both with opposite signs (discordant); significant in only one dataset; significant in neither; and a zero/indeterminate sign edge case. Confirm that the first two are classified as concordant and discordant, respectively; that one-sided and non-significant cases are not counted as shared-significant; that a both-significant zero/indeterminate case remains in the shared-significant total but is not mislabeled as concordant or discordant; and that the summary counts reconcile to the row-level classifications.
- Confirm the shared concordant and discordant classifications from both adjusted p-values and effect-estimate signs; reconcile all tested one-to-one pairs to the mapping audit and the DEG-count summary.
- Confirm the ORA universe contains only eligible, tested, GO-annotated one-to-one pairs, and document the tested-term and annotation counts.
- Save software/package versions, GEO and Ensembl release details, parameters, and input file checksums with the results.
- Keep the expected answers for the ortholog, classification, and contrast-direction fixtures independent of the production result-generating steps, and record the pass/fail outcome of each validation in the reproducibility notes. For the approved combined-time-point update, these checks were implemented and run; their outcomes are recorded in the relevant preprocessing, limma, ortholog, and GO validation outputs and in the separate reproducibility record.

## 10. Limitations and interpretation

- Human age and sex are not adjusted for and may confound the DCM-versus-NF comparison.
- Processed RPKM values inherit the GEO submitters' quantification and normalization choices; results depend on the submitted matrices and their annotations.
- The mouse group-only comparison combines Day 7 and Day 21 without adjustment. Time-related variability may contribute to the estimated group difference, and the result must not be interpreted as a Day 21-specific effect. A lack of significant shared genes or pathways would not establish that the model and human disease have no shared biology.
- The analysis tests association with group status, not causality. It cannot establish that TAC reproduces all aspects of human DCM.
- Ortholog mapping and GO annotation are incomplete and version-dependent. Mapping and annotation losses will be shown explicitly.
- Effect estimates are differences on separately transformed species-specific RPKM matrices, not conventional log2 fold changes. Cross-species effect-magnitude comparisons require caution.

## 11. Finalized workflow and historical results

The active comparison is human GSE116250 DCM versus NF and mouse GSE101977 combined Day 7 + Day 21 TAC versus combined Day 7 + Day 21 Sham. The approved preprocessing, QC, and group-only limma methods above apply to both comparisons; the mouse model has no time-point covariate. The active downstream sequence is the standalone Ensembl Compara Release 116 reference retrieval, Script 06 one-to-one ortholog/shared-DEG comparison, then Script 07 exploratory GO BP ORA. Script 06 must use the newly generated reference records and provenance files, and Script 07 must use current Script 06 outputs. Exact commands, dependencies, and output paths are maintained in the root README.

The earlier 2026-12-02 checkpoint to stop before GO BP is superseded by completion of the authorized downstream workflow. Day 21-only mouse preprocessing, limma, ortholog, and shared-DEG outputs remain historical and preserved under `results/archive/`; they are not active inputs or replacements for the combined-time-point results. Preserve these archives and the approved scientific methods unless the user explicitly requests a change.
