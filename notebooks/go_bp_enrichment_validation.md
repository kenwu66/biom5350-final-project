# GO Biological Process enrichment validation

> **Historical validation record:** This note records a prior GO BP run and its then-current inputs, counts, and outputs. The active workflow now consumes the Release 116 Script 06 files documented in the root [`README.md`](../README.md), and Script 07 writes the `GO_BP_*_release116` outputs. Historical validation values below are retained unchanged.


## Current Release 116 GO BP results

Script 07 now uses the current Release 116 Script 06 shared-DEG and eligible-pair tables. The current analysis records 504 initial concordant shared DEGs (473 GO-annotated), 10,007 initial eligible background pairs (9,360 GO-annotated), 5,221 tested GO BP terms, and 6 significantly enriched terms (BH-adjusted p < 0.05): muscle cell development, muscle structure development, cell communication, response to stimulus, signaling, and signal transduction. The saved current validation table records 19 checks, all TRUE. The saved package record reports R 4.5.2, AnnotationDbi 1.72.0, org.Hs.eg.db 3.22.0, clusterProfiler 4.18.4, and ggplot2 4.0.3.

- [Enrichment table](../results/tables/GO_BP_enrichment_release116.csv) and [dot plot](../results/figures/GO_BP_dotplot_release116.png).
- [Analysis summary](../results/tables/GO_BP_analysis_summary_release116.csv), [parameters](../results/tables/GO_BP_analysis_parameters_release116.csv), and [input provenance](../results/tables/GO_BP_input_provenance_release116.csv).
- [Identifier mapping audit](../results/tables/GO_BP_identifier_mapping_audit_release116.csv), [unmapped primary genes](../results/tables/GO_BP_unmapped_primary_genes_release116.csv), and [unmapped background pairs](../results/tables/GO_BP_unmapped_background_pairs_release116.csv).
- [Annotation mapping summary](../results/tables/GO_BP_annotation_mapping_summary_release116.csv), [validation checks](../results/tables/GO_BP_validation_checks_release116.csv), [package versions](../results/tables/GO_BP_package_versions_release116.csv), and [session information](../results/tables/GO_BP_session_info_release116.txt).
Run date: 2026-12-02  
Scope: exploratory GO BP over-representation analysis for the active combined Day 7/Day 21 mouse comparison. The analysis reused the reviewed script-06 result tables and did not rerun preprocessing, limma, or ortholog mapping.

## Inputs and method

The primary set contained the 503 direction-concordant shared DEGs. The supplied background contained all 9,995 eligible tested one-to-one human–mouse ortholog pairs. Human Ensembl gene IDs were queried in `org.Hs.eg.db` for GO Biological Process terms. ORA used Benjamini–Hochberg correction; significant terms are defined by adjusted $p < 0.05$. The package cutoffs were set to 1 so the saved enrichment table contains all returned terms, not only significant terms. The plotted 20 terms are ordered by adjusted p-value.

| Set | Input genes | With GO BP annotations | Without GO BP annotations |
|---|---:|---:|---:|
| Concordant shared DEGs | 503 | 472 | 31 |
| Eligible tested ortholog background | 9,995 | 9,352 | 643 |

The ORA returned 5,217 GO BP terms; six met the adjusted-$p$ threshold:

| GO ID | Biological process | Gene ratio | BH-adjusted $p$ |
|---|---|---:|---:|
| GO:0055001 | muscle cell development | 24/472 | 0.00223 |
| GO:0061061 | muscle structure development | 50/472 | 0.01975 |
| GO:0007154 | cell communication | 226/472 | 0.02575 |
| GO:0050896 | response to stimulus | 290/472 | 0.02575 |
| GO:0023052 | signaling | 225/472 | 0.02690 |
| GO:0007165 | signal transduction | 211/472 | 0.03234 |

These terms are exploratory and reflect the GO annotations and tested universe used here.

## Validation

All 10 checks passed. They confirm the exact primary and background counts, unique Ensembl identifiers, primary-set membership in the background, mapping coverage reconciliation, a complete saved enrichment table with BH-adjusted values, and creation of the dot plot. Unmapped genes and background pairs are preserved in separate audit tables.

| Package | Version |
|---|---:|
| R | 4.5.2 |
| AnnotationDbi | 1.72.0 |
| org.Hs.eg.db | 3.22.0 |
| clusterProfiler | 4.18.4 |
| ggplot2 | 4.0.3 |

## Reproducibility files

- Analysis script: [07_go_bp_enrichment.R](../scripts/07_go_bp_enrichment.R)
- Complete result table: [GO BP enrichment results](../results/tables/GO_BP_enrichment_combined_day7_day21.csv)
- Annotation counts: [mapping summary](../results/tables/GO_BP_annotation_mapping_summary_combined_day7_day21.csv)
- Unmapped genes: [primary genes](../results/tables/GO_BP_unmapped_primary_genes_combined_day7_day21.csv), [background pairs](../results/tables/GO_BP_unmapped_background_pairs_combined_day7_day21.csv)
- Parameters and software: [analysis parameters](../results/tables/GO_BP_analysis_parameters_combined_day7_day21.csv), [package versions](../results/tables/GO_BP_package_versions_combined_day7_day21.csv), [session information](../results/tables/GO_BP_session_info_combined_day7_day21.txt)
- Validation checks: [GO BP checks](../results/tables/GO_BP_validation_checks_combined_day7_day21.csv)
- Figure: [GO BP dot plot](../results/figures/GO_BP_dotplot_combined_day7_day21.png)

No KEGG, Reactome, or GSEA analyses were run. Work stopped after GO enrichment for review.
