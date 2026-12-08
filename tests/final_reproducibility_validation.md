# Final reproducibility validation

> **Historical verification record:** This verification covers the prior pipeline revision, in which the two Ensembl Compara tables were treated as pre-generated inputs to Script 06. The current documented workflow also runs `scripts/ensembl_release116_reference.R` before Scripts 06–07. This report preserves the earlier run and its recorded results; consult the root [`README.md`](../README.md) for the current pipeline and paths.

**Result: PASS.** The documented scripts regenerated every active analysis output in an isolated copy. Numerical results, parsed table content, and figure pixels match the validated project outputs. The only differences are run metadata, the scratch-copy source path, and CSV line-ending serialization. Sample labels and exclusion reasons match exactly.

## Scope and safeguards

- Followed the root `README.md` order, scripts `00` through `07`, in an isolated project at `/tmp/biom5350-final-repro-resolved-0aJK4H/project`. Its `results/` directories began empty except for the two pinned Ensembl Compara input tables required by script 06.
- The run regenerated 61 analysis outputs: 14 figures and 47 tables. The two generic Compara source/provenance tables are inputs, not generated outputs. The output path set matches the 61 script-produced active result files exactly; there are no missing, extra, duplicate, or undocumented active outputs.
- Compared CSV cells using relative tolerance $10^{-9}$ and absolute tolerance $10^{-10}$; compared PNGs by decoded pixels, ignoring file metadata. Text and table metadata differences are itemized below.
- All 63 non-placeholder active files (61 outputs and two Compara input tables) still match the pre-run checksums in [`final_reproducibility_inventory.tsv`](final_reproducibility_inventory.tsv), excluding the nine files moved to the historical archive. Each moved file matches both its original inventory checksum and the new [legacy archive manifest](../results/archive/legacy_split_mouse_outputs/ARCHIVE_MANIFEST.tsv).
- The 29 Day 21-only files and nine legacy split-mouse files remain present with matching checksums in their respective [Day 21-only manifest](../results/archive/day21_only/ARCHIVE_MANIFEST.tsv) and legacy manifest. All four GEO source files in the isolated copy are byte-identical to `data/raw/` and retain their recorded SHA-256 values. The isolated run did not write to the active results, raw-data, or archive folders.

## Script execution

Each script exited successfully in the documented order:

| Script | Status | Verification |
| --- | --- | --- |
| `scripts/00_download_geo_sources.R` | PASS (0) | Verified all four existing GEO files and their SHA-256 checksums; no download was needed. |
| `scripts/01_verify_geo_samples.R` | PASS (0) | Verified 37 human DCM, 14 human NF, and 13 excluded ICM samples; verified three TAC and three Sham samples at each included mouse day. |
| `scripts/02_exclude_human_duplicate_ids.R` | PASS (0) | Excluded 119 duplicated IDs / 244 rows and retained 57,730 unique-ID rows. |
| `scripts/03_exclude_human_sentinel_rows.R` | PASS (0) | Excluded 65 sentinel-bearing feature rows / 656 cells; regenerated both high-value audit tables. |
| `scripts/04_expression_preprocessing_qc.R` | PASS (0) | Reproduced filtering, transformation, QC, and validation outputs for both datasets. |
| `scripts/05_limma_differential_expression.R` | PASS (0) | Reproduced both approved group-only limma comparisons. |
| `scripts/06_ortholog_shared_deg.R` | PASS (0) | Reproduced release-116 ortholog mapping and shared-DEG outputs using combined mouse results. |
| `scripts/07_go_bp_enrichment.R` | PASS (0) | Reproduced GO BP ORA from the combined mouse shared-DEG results. |

R 4.5.2 and the documented R/Bioconductor dependencies were available. Scripts 06 and 07 printed the AnnotationDbi `select()` 1:many mapping notice; both completed successfully and their validation checks passed.

## Numerical results and output comparison

| Measure | Human DCM vs NF | Combined mouse TAC vs Sham |
| --- | ---: | ---: |
| Samples | 37 DCM, 14 NF | 6 TAC, 6 Sham (Day 7 and Day 21 pooled) |
| Features entering expression filtering | 57,665 | 23,951 |
| Features retained and tested | 21,910 | 12,905 |
| DEGs at BH-adjusted $p<0.05$ | 8,497 | 2,438 |

All 14 regenerated figures are pixel-identical to the current figures. Numerical cells across the 47 regenerated tables are identical within the stated tolerance. The human high-value audit again contains 537 cells across 59 features and 51 planned samples; all 537 flagged values are the exact GEO sentinel `999999999`. The two audit CSVs match the validated outputs exactly.

Cross-species results reproduce 9,995 eligible tested one-to-one ortholog pairs: 503 direction-concordant primary shared DEGs, 298 direction-discordant pairs, zero significant pairs with indeterminate sign, and 9,194 other tested pairs. Human stable-ID mapping covers all 21,910 tested features; mouse mapping records 11,746 unambiguous IDs, 1,120 unmatched features, and 39 ambiguous mappings. GO BP analysis again reports 472 of 503 primary genes and 9,352 of 9,995 background pairs with annotations; six terms meet BH-adjusted $p<0.05$. All 39 recorded checks across the human, mouse, ortholog, and GO validation tables passed.

## Metadata differences and archive disposition

Four files differ at the byte or text level only in run-specific metadata or serialization; their numerical and biological content is unchanged:

- `ensembl_compara_source_provenance_combined_day7_day21.csv`: the source path points into the temporary copy and retrieval timestamps reflect this run. Source checksums, Compara release, and package version agree.
- `shared_deg_analysis_summary_combined_day7_day21.csv`: the query timestamp is from this run; all analysis counts and package versions agree.
- `expression_preprocessing_qc_validation.md`: the run date is `2026-12-03` instead of `2026-12-02`.
- `sample_manifest.csv`: generated CSV line endings differ from the saved file. Parsed rows and every sample label, inclusion status, and exclusion reason are identical, including `Day outside combined Day 7/Day 21 scope` for excluded mouse days.

The nine older combined-mouse tables produced by superseded scripts `07` and `08` are redundant with the unified workflow's current outputs and were moved to `results/archive/legacy_split_mouse_outputs/`:

- `GSE101977_combined_day7_day21_expression_filter_summary.csv`
- `GSE101977_combined_day7_day21_expression_scale_summary.csv`
- `GSE101977_combined_day7_day21_limma_analysis_summary.csv`
- `GSE101977_combined_day7_day21_limma_samples_used.csv`
- `GSE101977_combined_day7_day21_limma_session_info.txt`
- `GSE101977_combined_day7_day21_mean_variance_diagnostic.csv`
- `GSE101977_combined_day7_day21_preprocessing_qc_validation.md`
- `GSE101977_combined_day7_day21_preprocessing_session_info.txt`
- `GSE101977_combined_day7_day21_samples_used.csv`

The two human extreme-value audit tables were retained in the active results and are now generated by script 03. The 29 Day 21-only historical files remain in `results/archive/day21_only/`. Checksums for both archives match their manifests; no result was deleted or overwritten.

## Warnings, errors, and limitations

- No script failures or missing dependencies occurred.
- The AnnotationDbi 1:many notices from scripts 06 and 07 are recorded above; relevant mapping audits and validation checks passed.
- GEO acquisition verified the existing source files, so this validation did not test an external download.
- The validation confirms reproducibility in the recorded R/package environment. Run timestamps, temporary source paths, and CSV line endings can vary without changing sample selection, exclusions, numerical results, or figures.

## Final status

**PASS** — every active analysis output is generated by the documented scripts, all numerical and figure comparisons pass, sample labels and exclusion reasons are consistent, and archived results and raw GEO data remain unchanged.
