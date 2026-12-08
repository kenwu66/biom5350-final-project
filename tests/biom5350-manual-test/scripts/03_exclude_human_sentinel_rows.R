# Purpose: audit sentinel and extreme values, then exclude sentinel-bearing rows.
# Inputs: data/processed/GSE116250_rpkm_unique_gene_ids.txt.gz;
#   results/tables/sample_manifest.csv.
# Outputs: data/processed/GSE116250_rpkm_unique_no_sentinel.txt.gz;
#   results/tables/GSE116250_excluded_999999999_genes.csv;
#   results/tables/GSE116250_999999999_cell_audit.csv;
#   results/tables/GSE116250_extreme_value_audit_gt_1e6.csv;
#   results/tables/GSE116250_extreme_value_summary.csv.
# Main steps: audit exact 999999999 cells across all human samples and values
#   above 1e6 in planned DCM/NF samples; remove whole sentinel-bearing rows only.
#   Run from the project root: Rscript scripts/03_exclude_human_sentinel_rows.R

project_root <- normalizePath(".")
unique_path <- file.path(project_root, "data", "processed", "GSE116250_rpkm_unique_gene_ids.txt.gz")
manifest_path <- file.path(project_root, "results", "tables", "sample_manifest.csv")
table_dir <- file.path(project_root, "results", "tables")
processed_dir <- file.path(project_root, "data", "processed")

human <- read.delim(gzfile(unique_path), check.names = FALSE, stringsAsFactors = FALSE)
manifest <- read.csv(manifest_path, stringsAsFactors = FALSE, check.names = FALSE)
all_md <- manifest[manifest$dataset == "GSE116250", , drop = FALSE]
sample_columns <- all_md$matrix_column
if (!setequal(setdiff(names(human), c("Gene", "Common_name")), sample_columns)) {
  stop("Human matrix sample columns do not reconcile with all 64 human GEO samples")
}
values <- as.matrix(human[, sample_columns, drop = FALSE])
storage.mode(values) <- "numeric"
if (anyNA(values) || any(!is.finite(values)) || any(values < 0)) stop("Invalid numeric values in human RPKM matrix")

sentinel <- 999999999
cells <- which(values == sentinel, arr.ind = TRUE)
gene_mask <- rowSums(values == sentinel) > 0L
gene_rows <- which(gene_mask)
excluded <- data.frame(
  Gene = human$Gene[gene_rows], Common_name = human$Common_name[gene_rows],
  sentinel_value_cells = rowSums(values == sentinel)[gene_rows],
  affected_matrix_columns = vapply(gene_rows, function(i) paste(colnames(values)[values[i, ] == sentinel], collapse = ";"), character(1)),
  affected_GEO_accessions = vapply(gene_rows, function(i) {
    cols <- colnames(values)[values[i, ] == sentinel]
    paste(all_md$GEO_accession[match(cols, all_md$matrix_column)], collapse = ";")
  }, character(1)), stringsAsFactors = FALSE
)
cell_audit <- if (nrow(cells)) data.frame(
  Gene = human$Gene[cells[, 1]], Common_name = human$Common_name[cells[, 1]],
  matrix_column = colnames(values)[cells[, 2]],
  GEO_accession = all_md$GEO_accession[match(colnames(values)[cells[, 2]], all_md$matrix_column)],
  condition = all_md$condition[match(colnames(values)[cells[, 2]], all_md$matrix_column)],
  day = all_md$day[match(colnames(values)[cells[, 2]], all_md$matrix_column)],
  value = values[cells], stringsAsFactors = FALSE
) else data.frame(Gene=character(), Common_name=character(), matrix_column=character(),
                 GEO_accession=character(), condition=character(), day=character(), value=numeric())

# Preserve the separate high-value diagnostic for the planned human groups.
# This is an audit only: the sentinel-row exclusion below remains the sole
# expression-data modification, and the diagnostic does not affect analysis.
planned_human_md <- all_md[all_md$include_in_planned_comparison == "yes" &
                             all_md$condition %in% c("DCM", "NF"), , drop = FALSE]
planned_human_columns <- planned_human_md$matrix_column
planned_human_values <- values[, planned_human_columns, drop = FALSE]
extreme_threshold <- 1e6
extreme_cells <- which(planned_human_values > extreme_threshold, arr.ind = TRUE)
extreme_audit <- if (nrow(extreme_cells)) data.frame(
  Gene = human$Gene[extreme_cells[, 1]],
  Common_name = human$Common_name[extreme_cells[, 1]],
  matrix_column = planned_human_columns[extreme_cells[, 2]],
  GEO_accession = planned_human_md$GEO_accession[extreme_cells[, 2]],
  condition = planned_human_md$condition[extreme_cells[, 2]],
  value = planned_human_values[extreme_cells],
  stringsAsFactors = FALSE
) else data.frame(Gene = character(), Common_name = character(), matrix_column = character(),
                  GEO_accession = character(), condition = character(), value = numeric())
extreme_summary <- data.frame(
  diagnostic_threshold = "> 1,000,000 RPKM (audit only; no data modification)",
  flagged_cells = nrow(extreme_audit),
  distinct_features = length(unique(extreme_audit$Gene)),
  distinct_selected_samples = length(unique(extreme_audit$matrix_column)),
  exact_999999999_cells = sum(extreme_audit$value == sentinel),
  other_values_above_threshold = sum(extreme_audit$value != sentinel),
  stringsAsFactors = FALSE
)
stopifnot(nrow(extreme_audit) == 537L,
          extreme_summary$distinct_features == 59L,
          extreme_summary$distinct_selected_samples == 51L,
          extreme_summary$exact_999999999_cells == 537L,
          extreme_summary$other_values_above_threshold == 0L)

write.csv(excluded, file.path(table_dir, "GSE116250_excluded_999999999_genes.csv"), row.names = FALSE)
write.csv(cell_audit, file.path(table_dir, "GSE116250_999999999_cell_audit.csv"), row.names = FALSE)
write.csv(extreme_audit, file.path(table_dir, "GSE116250_extreme_value_audit_gt_1e6.csv"), row.names = FALSE)
write.csv(extreme_summary, file.path(table_dir, "GSE116250_extreme_value_summary.csv"), row.names = FALSE)
clean <- human[!gene_mask, , drop = FALSE]
if (any(clean$Gene %in% excluded$Gene) || any(as.matrix(clean[, sample_columns, drop = FALSE]) == sentinel)) {
  stop("Sentinel-bearing rows remain after exclusion")
}
out <- gzfile(file.path(processed_dir, "GSE116250_rpkm_unique_no_sentinel.txt.gz"), "wt")
write.table(clean, out, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
close(out)
stopifnot(nrow(excluded) == 65L, nrow(cell_audit) == 656L,
          nrow(clean) == 57665L, nrow(clean) + nrow(excluded) == nrow(human),
          identical(excluded$Gene, human$Gene[gene_mask]))
cat("Human sentinel exclusion verified: 65 feature rows and 656 cells excluded; 57,665 rows retained.\n")
cat("Human high-value audit verified: 537 cells across 59 features and 51 planned samples; all flagged cells are the exact GEO sentinel.\n")
