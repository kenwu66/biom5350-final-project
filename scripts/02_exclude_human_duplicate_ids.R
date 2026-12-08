# Purpose: audit repeated human feature IDs and create a duplicate-free matrix.
# Input: data/raw/GSE116250_rpkm.txt.gz.
# Outputs: data/processed/GSE116250_rpkm_unique_gene_ids.txt.gz;
#   results/tables/GSE116250_duplicate_feature_id_audit.csv;
#   results/tables/GSE116250_excluded_duplicate_gene_ids.txt.
# Main steps: identify every repeated ID, save its audit, and exclude all rows
#   carrying those IDs from the derived matrix; keep the GEO source unchanged.
#   Run from the project root: Rscript scripts/02_exclude_human_duplicate_ids.R

project_root <- normalizePath(".")
raw_path <- file.path(project_root, "data", "raw", "GSE116250_rpkm.txt.gz")
processed_dir <- file.path(project_root, "data", "processed")
table_dir <- file.path(project_root, "results", "tables")
dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

human <- read.delim(gzfile(raw_path), check.names = FALSE, stringsAsFactors = FALSE)
stopifnot(all(c("Gene", "Common_name") %in% names(human)), !anyNA(human$Gene), all(nzchar(human$Gene)))
sample_columns <- setdiff(names(human), c("Gene", "Common_name"))
counts <- table(human$Gene)
duplicate_ids <- names(counts[counts > 1L])
duplicate_rows <- which(human$Gene %in% duplicate_ids)
duplicate_audit <- do.call(rbind, lapply(duplicate_ids, function(id) {
  rows <- which(human$Gene == id)
  profiles <- unique(human[rows, sample_columns, drop = FALSE])
  data.frame(Gene_ID = id, Common_name = human$Common_name[rows[[1]]],
             occurrences = length(rows),
             expression_values = if (nrow(profiles) == 1L) "identical across rows" else "different across rows",
             distinct_64_sample_profiles = nrow(profiles),
             matrix_line_numbers_header_is_line_1 = paste(rows + 1L, collapse = ";"),
             common_name_consistent = length(unique(human$Common_name[rows])) == 1L,
             stringsAsFactors = FALSE)
}))
duplicate_audit <- duplicate_audit[order(duplicate_audit$Gene_ID), , drop = FALSE]
write.csv(duplicate_audit, file.path(table_dir, "GSE116250_duplicate_feature_id_audit.csv"), row.names = FALSE)
write.table(data.frame(Gene_ID = duplicate_ids),
            file.path(table_dir, "GSE116250_excluded_duplicate_gene_ids.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)

unique_human <- human[!human$Gene %in% duplicate_ids, , drop = FALSE]
stopifnot(nrow(duplicate_audit) == 119L, nrow(human) == 57974L,
          length(duplicate_rows) == 244L, nrow(unique_human) == 57730L,
          !anyDuplicated(unique_human$Gene), nrow(duplicate_audit) == length(duplicate_ids))
out <- gzfile(file.path(processed_dir, "GSE116250_rpkm_unique_gene_ids.txt.gz"), "wt")
write.table(unique_human, out, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
close(out)
cat("Human duplicate-ID exclusion verified: 119 IDs / 244 rows removed; 57,730 rows retained with unique IDs.\n")
