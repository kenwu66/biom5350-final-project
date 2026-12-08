# GEO data acquisition and sample metadata validation

## Current workflow status

The acquisition details and checksums in this document are the dated 2026-11-30 acquisition record; they were not re-downloaded or reverified during this documentation update. The project has since completed the approved analysis: human GSE116250 DCM vs NF and combined mouse GSE101977 Day 7 + Day 21 TAC vs Sham. Current sample assignments are recorded in sample_manifest.csv, and current tested-gene/DEG counts are recorded in limma_analysis_summary.csv.

The remaining text is retained as the historical acquisition-time record, including its then-pending review and duplicate-ID statements. Those statements do not describe the current workflow status.


Retrieved processed RPKM matrices and GEO family SOFT metadata on 2026-11-30. No expression transformation, filtering, modeling, differential-expression analysis, or pathway analysis was performed.

## Sources and file integrity
- `data/raw/GSE116250_rpkm.txt.gz` — 7,487,245 bytes; SHA-256 `b99e4d9d53f0835ceb0885365f43d4a4329f6e5aee6709abc823e94b4ca21cda`; source: https://ftp.ncbi.nlm.nih.gov/geo/series/GSE116nnn/GSE116250/suppl/GSE116250_rpkm.txt.gz
- `data/raw/GSE101977_RNA-seq_RPKM.txt.gz` — 1,625,749 bytes; SHA-256 `6b935dd814e6ec0f4706e55f47d8cd92a8e4e6f940f002c50311d810ae64deee`; source: https://ftp.ncbi.nlm.nih.gov/geo/series/GSE101nnn/GSE101977/suppl/GSE101977_RNA-seq_RPKM.txt.gz
- `data/raw/GSE116250_family.soft.gz` — 6,714 bytes; SHA-256 `81d2cdabb7bd9ed831da8e0ba77085eac3734480caa8c5b1b142d96a634a3dbf`; source: https://ftp.ncbi.nlm.nih.gov/geo/series/GSE116nnn/GSE116250/soft/GSE116250_family.soft.gz
- `data/raw/GSE101977_family.soft.gz` — 3,078 bytes; SHA-256 `2b0ac8e52b4fe47c3e3ec82c4a69dca2a128a73c555f9d92c588a809270a783b`; source: https://ftp.ncbi.nlm.nih.gov/geo/series/GSE101nnn/GSE101977/soft/GSE101977_family.soft.gz
- All four gzip archives passed `gzip -t`.

## Matrix structure and GEO sample reconciliation
### GSE116250
- GEO SOFT samples: 64; matrix sample columns: 64; matrix feature rows: 57,974; annotation columns: 2; matrix/GEO sample titles reconcile exactly: True.
- Matrix annotations: Gene, Common_name. Sample labels in matrix are GEO sample titles; manifest links those labels to GSM accessions.
- Structural checks: 119 feature IDs are repeated (125 additional rows beyond their first occurrence); empty feature IDs=0; rows with unexpected field count=0; missing expression cells=0; nonnumeric expression cells=0; negative values=0; nonfinite values=0.
- GEO disease groups represented in matrix: DCM=37, NF=14, ICM=13. Planned comparison includes DCM as experiment and NF as control; ICM is excluded.
- Human matrix feature columns are `Gene` (stable Ensembl-like IDs) and `Common_name` (display symbols); all 64 sample columns are represented in the manifest.
### GSE101977
- GEO SOFT samples: 24; matrix sample columns: 24; matrix feature rows: 23,951; annotation columns: 1; matrix/GEO sample titles reconcile exactly: True.
- Matrix annotations: Gene. Sample labels in matrix are GEO sample titles; manifest links those labels to GSM accessions.
- Structural checks: duplicate feature IDs=0; empty feature IDs=0; rows with unexpected field count=0; missing expression cells=0; nonnumeric expression cells=0; negative values=0; nonfinite values=0.
- Planned Day 21 samples: Sham controls=3; TAC experiments=3. Other time points are marked excluded in the manifest.
- Mouse matrix has `Gene` as its feature column and 24 sample columns across Days 2, 4, 7, and 21; the GEO matrix feature IDs are symbols, so stable-ID mapping will need an explicit documented annotation step later.

## Review notes
- `results/tables/sample_manifest.csv` gives every sample column in both matrices, its GEO GSM accession, metadata title/source, planned condition, inclusion status, and exclusion reason.
- Human age and sex are present in GEO sample metadata; the approved group-only model will not adjust for them, and this remains a stated limitation.
- Before any modeling, review the manifest and confirm the group assignments. The next step is held until that review; this acquisition step did not run differential expression or pathway analysis.

## Issues requiring resolution
- GSE116250: 119 `Gene` identifiers occur more than once, creating 125 repeated rows beyond the first occurrence (57,974 rows total; 57,849 unique identifiers). The downloaded matrix is unchanged. These rows have not been collapsed or removed; determine and document how to handle them before modeling.
