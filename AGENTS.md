# Project

Compare transcriptional changes between human dilated cardiomyopathy (DCM) and mouse transverse aortic constriction (TAC)-induced cardiac remodeling at Day 21. Identify shared differentially expressed genes (DEGs) and compare their signed effect estimates across species.

# Data

- Human: GSE116250
  - RNA-seq of human left ventricle, 37 human dilated cardiomyopathy (DCM), 13 ischemic cardiomyopathy (ICM) and 14 non-failing (NF) (Sweet et al., BMC Genomics 2018).
  - Exclude ICM samples.
  - Compare human dilated cardiomyopathy (DCM) (Experiments) and non-failing (Controls)
- Mouse: GSE101977
  - RNA-seq of mouse heart after transverse aortic constriction (pressure-overload heart failure) at several time points.
  - Compare TAC Day 21 (Experiments) and Sham Day 21 (Controls) only.
- Fit group-only limma models for both planned comparisons; for human, treat age and sex as limitations rather than covariates.
- Use the processed RPKM expression matrices from GEO for both datasets. Verify sample IDs, group labels, and biological replicates from GEO metadata before analysis. Do not download expression data or run analyses until the analysis plan is approved.
- Use the GEO RPKM matrices as supplied without additional between-sample normalization; check distributions and sample QC before modeling.

# Conventions

- Use R for analysis, with tidyverse for data handling and ggplot2 for plots where practical.
- Use limma for differential expression analysis on log2(RPKM + 1) values.
- Use limma empirical-Bayes moderation with an intensity trend (`eBayes(trend = TRUE)`) and inspect the mean-variance relationship.
- Before differential expression testing, retain genes with RPKM >= 1 in at least two biological samples within either group. Report the number of genes before filtering, retained, and removed for each dataset.
- Inspect expression distributions before and after log2(RPKM + 1) transformation.
- Define DEGs using Benjamini-Hochberg adjusted p-value < 0.05, with no additional effect-size cutoff.
- Define the limma effect estimate as the difference in mean log2(RPKM + 1) expression: DCM minus NF for human and TAC Day 21 minus Sham Day 21 for mouse. Denote this as Δlog2(RPKM + 1) or expression difference; do not call it conventional log2FC. Rename limma's default `logFC` output column accordingly in results.
- Comment each major code step so the analysis can be understood and reproduced.
- Use one-to-one human-mouse orthologs from Ensembl Compara for cross-species comparison. Record the Ensembl release used and report genes without a qualifying one-to-one pair.
- Preserve GEO feature IDs for analysis; map unambiguously to stable Ensembl gene IDs for orthology, and use symbols for display. Report mapped, unmatched, and ambiguously mapped genes without silently combining or dropping them.
- Define primary shared DEGs as one-to-one orthologs with adjusted p-value < 0.05 in both datasets and the same sign for Δlog2(RPKM + 1). Report orthologs significant in both datasets with opposite signs separately as direction-discordant.
- Plot human versus mouse Δlog2(RPKM + 1) for all eligible tested one-to-one ortholog pairs, highlighting concordant shared DEGs, direction-discordant pairs, and other pairs.
- Use over-representation analysis (ORA) on the primary concordant shared DEG set for the pathway analysis, with GO-annotated one-to-one ortholog pairs that passed filtering and were tested in both datasets as the background universe. Use human ortholog identifiers and Bioconductor `org.Hs.eg.db`; use BH-adjusted p < 0.05 for pathway-term significance and record package/version details. Report eligible pairs without GO BP annotations.
- Treat GO BP enrichment as exploratory; do not pre-specify expected pathways.

# Layout

- data/raw/: downloaded GEO data
- scripts/: R analysis scripts
- notebooks/: exploratory analysis
- worksheets/: Save Work_Process.jpynb only
- plan/: analysis plan and decision log
- chat/: AI chat history
- tests/: code and data verification
- results/tables/: analysis results
- results/figures/: final figures
- report/: final report

# Boundaries

- Never modify original files in data/raw/ or commit raw data to GitHub.
- Do not invent missing metadata, sample labels, or experimental groups.
- Do not include mouse time points other than Day21.
- Do not compare raw expression values directly across species.
- Do not silently discard or duplicate samples or genes during filtering and ortholog mapping.
- Use PCA and sample-correlation plots for QC; do not remove an unusual sample automatically. Discuss and document any proposed sample exclusion before applying it.
- Do not download expression data or run analyses before the analysis plan is approved.
- Do not make important analysis decisions without discussing them with me.
