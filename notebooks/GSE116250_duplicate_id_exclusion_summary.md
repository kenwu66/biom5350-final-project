# GSE116250 duplicated-ID exclusion summary

For the primary human analysis, all rows carrying any repeated Ensembl `Gene` ID are excluded. The raw GEO RPKM matrix remains unchanged. This step resolves duplicate gene identifiers only.

## Current downstream analysis status

Preprocessing and differential-expression analysis have since been completed. The active human analysis retained 21,910 tested genes and identified 8,497 DEGs; the active mouse comparison combines Day 7 and Day 21 TAC vs Sham. See the expression filter summary and limma analysis summary. The duplicate-exclusion counts and source-matrix integrity statement below remain the dated record for this preprocessing step.

| Quantity | Count |
|---|---:|
| Source matrix feature rows | 57974 |
| Distinct source Ensembl Gene IDs | 57849 |
| Repeated Ensembl Gene IDs excluded | 119 |
| Source rows excluded (all rows for those IDs) | 244 |
| Extra duplicate rows beyond one per repeated ID (context only) | 125 |
| Rows retained in derived human matrix | 57730 |
| Unique Gene IDs in derived matrix | 57730 |

- Excluded ID list: `results/tables/GSE116250_excluded_duplicate_gene_ids.txt`.
- Derived matrix: `data/processed/GSE116250_rpkm_unique_gene_ids.txt.gz`.
- Source matrix: `data/raw/GSE116250_rpkm.txt.gz` (unchanged; SHA-256: `b99e4d9d53f0835ceb0885365f43d4a4329f6e5aee6709abc823e94b4ca21cda`).
- Validation: remaining IDs are unique (`57730` unique IDs for `57730` rows); raw matrix SHA-256 matched before and after this step.
