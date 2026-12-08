# Mouse combined Day 7/Day 21 preprocessing and QC validation

Run date: 2026-12-02

The source was the GEO-supplied RPKM matrix; no between-sample normalization was applied. The verified analysis includes Day 7 and Day 21 TAC samples as TAC and Day 7 and Day 21 Sham samples as Sham. The model/comparison is not Day 21-specific.

Selected samples: 12; TAC n=6; Sham n=6. Day 7 and Day 21 each contain three TAC and three Sham biological replicates.

Features before filtering: 23951; retained: 12905; removed: 11046. Filter: RPKM >= 1 in at least two samples within either combined group.

PCA PC1/PC2 variance: 28.24% / 10.31%. Mean sample correlation range: 0.9295 to 0.9556. No sample was removed based on QC.

## Validation

The consolidated `scripts/04_expression_preprocessing_qc.R` regenerated this matrix as part of preprocessing both species. GSM2720005–GSM2720016 matched the verified manifest and matrix columns; each day contained three TAC and three Sham samples, giving six per combined group. All 9/9 combined-mouse preprocessing checks passed. The saved transformed matrix was re-read and matched by feature IDs, sample IDs/order, and values. Original GEO input checksum was verified.

Input SHA-256: 6b935dd814e6ec0f4706e55f47d8cd92a8e4e6f940f002c50311d810ae64deee. R 4.5.2; ggplot2 4.0.3.

## Interpretation limitation

The approved group-only comparison pools Day 7 and Day 21 without adjustment. Time-related variability may contribute to the estimated TAC-versus-Sham difference; do not interpret it as a Day 21-specific effect.
