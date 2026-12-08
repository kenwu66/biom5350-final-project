# Limma differential-expression validation

## Current finalized analysis

The active Script 05 results use human GSE116250 DCM vs NF (37 vs 14 samples) and mouse GSE101977 combined Day 7 + Day 21 TAC vs Sham (6 vs 6 samples), with no mouse time-point covariate. The approved group-only limma model and BH-adjusted p < 0.05 DEG rule are unchanged. Current results contain 21,910 tested human genes and 8,497 DEGs, and 12,905 tested mouse genes and 2,438 DEGs.

- Current summary: [limma_analysis_summary.csv](../results/tables/limma_analysis_summary.csv).
- Human tested genes and DEGs: [all tested](../results/tables/GSE116250_limma_all_tested.csv), [DEGs](../results/tables/GSE116250_limma_DEGs_BH_lt_0.05.csv).
- Combined mouse tested genes and DEGs: [all tested](../results/tables/GSE101977_combined_day7_day21_limma_all_tested.csv), [DEGs](../results/tables/GSE101977_combined_day7_day21_limma_DEGs_BH_lt_0.05.csv).
- Current validation records: human and combined-mouse check tables are listed in the root README; their saved records each contain 8/8 TRUE checks.

## Historical validation record (2026-11-30)

The dated run record below is retained as historical evidence. Its Day 21-only mouse sample counts, gene counts, DEG results, and unsuffixed output links describe the superseded comparison; they are not current results or inputs.


Run date: 2026-11-30

## Workflow and comparisons

The analysis used the previously filtered GEO RPKM matrices transformed as $\log_2(\mathrm{RPKM}+1)$. No between-sample normalization or preprocessing was rerun. Separate group-only limma models were fitted for human DCM minus NF and mouse TAC Day 21 minus Sham Day 21, followed by empirical-Bayes moderation with `eBayes(trend = TRUE)`. The reported effect is the experimental-minus-control difference in mean $\log_2(\mathrm{RPKM}+1)$; it is not conventional log2 fold change. DEGs are defined by BH-adjusted p-value $< 0.05$, with no effect-size cutoff.

## Results

| Dataset and contrast | Samples (experiment vs control) | Genes tested | Significant DEGs | Upregulated | Downregulated |
|---|---:|---:|---:|---:|---:|
| Human DCM vs NF | 37 vs 14 | 21,910 | 8,497 | 5,125 | 3,372 |
| Mouse TAC Day 21 vs Sham Day 21 | 3 vs 3 | 12,310 | 4 | 2 | 2 |

The four mouse DEGs were **Mir3074-2** ($+7.540$), **Mir6992** ($+5.870$), **Snora52** ($-5.213$), and **Sorcs2** ($-1.106$), with effect estimates in `delta_log2_rpkm_plus1` units ($\Delta\log_2(\mathrm{RPKM}+1)$).

## Validation and limitations

The selected matrix columns matched the sample manifest: 51 human samples (37 DCM, 14 NF) and six mouse Day 21 samples (three TAC, three Sham). No ICM or other mouse time-point samples entered the models. Contrasts were coded DCM minus NF and TAC minus Sham, so a positive estimate indicates higher expression in the experimental group. Estimates were checked against direct differences in group means. Tested-gene counts matched the saved expression-filter counts, adjusted p-values were checked against BH adjustment of the limma p-values, and DEG counts matched the adjusted p-value threshold. Volcano plots and mean-variance diagnostics were inspected.

The mouse comparison has only three biological replicates per group and yielded four significant DEGs, so it has limited power and the estimates warrant caution. The human model is group-only; age and sex were not included as covariates and remain potential limitations. No ortholog mapping or pathway analysis has been performed at this stage. Analysis used R 4.5.2 and limma 3.66.0.

## Analysis files

- [R analysis script](../scripts/05_limma_differential_expression.R)
- Complete tested-gene result tables: [human](../results/tables/GSE116250_limma_all_tested.csv) · [mouse](../results/tables/GSE101977_limma_all_tested.csv)
- Significant DEG tables (BH-adjusted p < 0.05): [human](../results/tables/GSE116250_limma_DEGs_BH_lt_0.05.csv) · [mouse](../results/tables/GSE101977_limma_DEGs_BH_lt_0.05.csv)
- Volcano plots: [human](../results/figures/GSE116250_limma_volcano.png) · [mouse](../results/figures/GSE101977_limma_volcano.png)
- [Limma analysis summary](../results/tables/limma_analysis_summary.csv)
