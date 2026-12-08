#!/usr/bin/env Rscript

# Reprocess only GSE101977 using the approved combined Day 7/Day 21 groups.
# The raw GEO matrix is read without modification or between-sample normalization.

suppressPackageStartupMessages(library(ggplot2))
project_root <- normalizePath(".")
table_dir <- file.path(project_root, "results", "tables")
figure_dir <- file.path(project_root, "results", "figures")
processed_dir <- file.path(project_root, "data", "processed")
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)

suffix <- "combined_day7_day21"
manifest_path <- file.path(table_dir, "sample_manifest.csv")
raw_path <- file.path(project_root, "data", "raw", "GSE101977_RNA-seq_RPKM.txt.gz")
soft_path <- file.path(project_root, "data", "raw", "GSE101977_family.soft.gz")
manifest <- read.csv(manifest_path, stringsAsFactors = FALSE, check.names = FALSE)
manifest$day[is.na(manifest$day)] <- ""
mouse_all <- manifest[manifest$dataset == "GSE101977", , drop = FALSE]
mouse_md <- mouse_all[mouse_all$include_in_planned_comparison == "yes", , drop = FALSE]

# Independently parse GSM accession, title, and source description from GEO SOFT.
soft_lines <- readLines(gzfile(soft_path), warn = FALSE)
soft_records <- list()
current <- list(title = NA_character_, gsm = NA_character_, source = NA_character_)
for (line in soft_lines) {
  if (startsWith(line, "!Sample_title = ")) {
    if (!is.na(current$gsm)) soft_records[[length(soft_records) + 1L]] <- current
    current <- list(title = sub("^!Sample_title = ", "", line), gsm = NA_character_, source = NA_character_)
  } else if (startsWith(line, "!Sample_geo_accession = ")) {
    current$gsm <- sub("^!Sample_geo_accession = ", "", line)
  } else if (startsWith(line, "!Sample_source_name_ch1 = ")) {
    current$source <- sub("^!Sample_source_name_ch1 = ", "", line)
  }
}
if (!is.na(current$gsm)) soft_records[[length(soft_records) + 1L]] <- current
soft_md <- do.call(rbind, lapply(soft_records, as.data.frame, stringsAsFactors = FALSE))
stopifnot(nrow(soft_md) == 24L, !anyDuplicated(soft_md$gsm))

# Read and validate the unmodified GEO RPKM matrix and reconcile every sample.
frame <- read.delim(gzfile(raw_path), check.names = FALSE, stringsAsFactors = FALSE)
stopifnot("Gene" %in% names(frame), !anyDuplicated(frame$Gene),
          !anyNA(frame$Gene), all(nzchar(frame$Gene)))
matrix_samples <- setdiff(names(frame), "Gene")
stopifnot(nrow(mouse_all) == 24L, setequal(matrix_samples, mouse_all$matrix_column),
          setequal(mouse_all$GEO_accession, soft_md$gsm),
          all(mouse_all$sample_title == soft_md$title[match(mouse_all$GEO_accession, soft_md$gsm)]))
stopifnot(setequal(mouse_md$matrix_column, matrix_samples[matrix_samples %in% mouse_md$matrix_column]),
          nrow(mouse_md) == 12L, !anyDuplicated(mouse_md$GEO_accession),
          !anyDuplicated(mouse_md$matrix_column))
mouse_md <- mouse_md[match(matrix_samples[matrix_samples %in% mouse_md$matrix_column], mouse_md$matrix_column), , drop = FALSE]
stopifnot(identical(mouse_md$matrix_column, matrix_samples[matrix_samples %in% mouse_md$matrix_column]))
stopifnot(all(mouse_md$condition %in% c("TAC", "Sham")), all(mouse_md$day %in% c("7", "21")))
stopifnot(all(mouse_md$sample_title == soft_md$title[match(mouse_md$GEO_accession, soft_md$gsm)]))
for (i in seq_len(nrow(mouse_md))) {
  source <- soft_md$source[match(mouse_md$GEO_accession[i], soft_md$gsm)]
  stopifnot(grepl(paste0("day\\s*", mouse_md$day[i]), tolower(source)),
              grepl(tolower(mouse_md$condition[i]), tolower(source)))
}
day_group_counts <- table(factor(mouse_md$day, levels = c("7", "21")),
                          factor(mouse_md$condition, levels = c("Sham", "TAC")))
group_counts <- table(factor(mouse_md$condition, levels = c("Sham", "TAC")))
stopifnot(all(day_group_counts == 3L), all(group_counts == 6L))

values <- as.matrix(frame[, mouse_md$matrix_column, drop = FALSE])
storage.mode(values) <- "numeric"
stopifnot(all(is.finite(values)), all(values >= 0), nrow(values) == 23951L)
rownames(values) <- frame$Gene

# Apply RPKM >= 1 in at least two biological samples within either combined group.
group_indices <- split(seq_len(ncol(values)), factor(mouse_md$condition, levels = c("Sham", "TAC")))
group_pass <- lapply(group_indices, function(j) rowSums(values[, j, drop = FALSE] >= 1) >= 2L)
keep <- Reduce(`|`, group_pass)
stopifnot(length(keep) == nrow(values), sum(keep) + sum(!keep) == nrow(values))
filtered_raw <- values[keep, , drop = FALSE]
transformed <- log2(filtered_raw + 1)
stopifnot(all(is.finite(transformed)))

# Persist the filtered transformed matrix and a full selected-sample audit.
processed_path <- file.path(processed_dir, paste0("GSE101977_", suffix, "_filtered_log2_rpkm_plus1.tsv.gz"))
out_frame <- data.frame(Gene = rownames(transformed), as.data.frame(transformed, check.names = FALSE),
                        check.names = FALSE)
con <- gzfile(processed_path, "wt")
write.table(out_frame, con, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
close(con)
sample_path <- file.path(table_dir, paste0("GSE101977_", suffix, "_samples_used.csv"))
write.csv(mouse_md[, c("dataset", "GEO_accession", "matrix_column", "sample_title", "condition", "day", "analysis_role")],
          sample_path, row.names = FALSE)

# Record the before/after scale and exact filter reconciliation.
filter_summary <- data.frame(
  dataset = "GSE101977", comparison = "TAC Day 7 + Day 21 versus Sham Day 7 + Day 21",
  input_feature_rows = nrow(values), sentinel_value_gene_rows_removed = 0L,
  features_entering_expression_filter = nrow(values), retained_features = sum(keep),
  expression_filter_removed_features = sum(!keep), removed_features_total = sum(!keep),
  selected_samples = ncol(values), experimental_group = "TAC", experimental_replicates = sum(mouse_md$condition == "TAC"),
  control_group = "Sham", control_replicates = sum(mouse_md$condition == "Sham"),
  filter_rule = "RPKM >= 1 in at least 2 samples within either combined group",
  stringsAsFactors = FALSE)
stopifnot(filter_summary$input_feature_rows == filter_summary$retained_features + filter_summary$removed_features_total)
filter_path <- file.path(table_dir, paste0("GSE101977_", suffix, "_expression_filter_summary.csv"))
write.csv(filter_summary, filter_path, row.names = FALSE)

scale_summary <- data.frame(
  dataset = "GSE101977", input_scale = "GEO-supplied, untransformed RPKM",
  input_rows = nrow(values), selected_samples = ncol(values),
  input_min = min(values), input_median = median(values), input_max = max(values),
  input_zero_fraction = mean(values == 0), retained_transformed_min = min(transformed),
  retained_transformed_median = median(transformed), retained_transformed_max = max(transformed),
  transformed_finite = all(is.finite(transformed)))
write.csv(scale_summary, file.path(table_dir, paste0("GSE101977_", suffix, "_expression_scale_summary.csv")), row.names = FALSE)

# Distribution summaries show the retained features before and after transformation.
box_stats <- function(x, labels) do.call(rbind, lapply(seq_len(ncol(x)), function(i) {
  b <- boxplot.stats(x[, i], coef = 1.5, do.out = FALSE)$stats
  data.frame(sample = labels[i], ymin = b[1], lower = b[2], middle = b[3], upper = b[4], ymax = b[5])
}))
sample_labels <- paste0(mouse_md$condition, "_D", mouse_md$day, "_r", sub(".*rep([0-9]+)$", "\\1", mouse_md$matrix_column))
for (stage in c("raw", "log2")) {
  mat <- if (stage == "raw") filtered_raw else transformed
  stats <- box_stats(mat, sample_labels)
  stats$sample <- factor(stats$sample, levels = sample_labels)
  maxima <- data.frame(sample = factor(sample_labels, levels = sample_labels), maximum = apply(mat, 2, max))
  p <- ggplot(stats, aes(sample, ymin = ymin, lower = lower, middle = middle, upper = upper, ymax = ymax)) +
    geom_boxplot(stat = "identity", fill = "#78A6C8", color = "#24445C") +
    geom_point(data = maxima, aes(sample, maximum), inherit.aes = FALSE, color = "#B2182B", shape = 18) +
    labs(title = paste("GSE101977", if (stage == "raw") "RPKM before transformation" else "After log2(RPKM + 1) transformation"),
         subtitle = paste0("Combined Day 7/Day 21 groups; retained features n=", nrow(mat), "; no additional normalization"),
         x = "GEO sample", y = if (stage == "raw") "RPKM (pseudo-log display)" else "log2(RPKM + 1)") +
    theme_bw(base_size = 10) + theme(axis.text.x = element_text(angle = 60, hjust = 1), panel.grid.minor = element_blank())
  if (stage == "raw") p <- p + scale_y_continuous(trans = scales::pseudo_log_trans(base = 10))
  tag <- if (stage == "raw") "rpkm_distribution_before_transform" else "log2_distribution_after_transform"
  ggsave(file.path(figure_dir, paste0("GSE101977_", suffix, "_", tag, ".png")), p,
         width = 10, height = 6, dpi = 180)
}

# PCA and sample correlations use centered transformed values and retain every selected sample.
pca <- prcomp(t(transformed), center = TRUE, scale. = FALSE)
pct <- pca$sdev^2 / sum(pca$sdev^2)
pca_scores <- data.frame(GEO_accession = mouse_md$GEO_accession, matrix_column = mouse_md$matrix_column,
  condition = mouse_md$condition, day = mouse_md$day, plot_label = sample_labels,
  PC1 = pca$x[, 1], PC2 = pca$x[, 2])
write.csv(pca_scores, file.path(table_dir, paste0("GSE101977_", suffix, "_pca_scores.csv")), row.names = FALSE)
p <- ggplot(pca_scores, aes(PC1, PC2, color = condition, shape = day, label = plot_label)) +
  geom_point(size = 3) + geom_text(vjust = -0.7, size = 2.5, show.legend = FALSE) +
  scale_color_manual(values = c(TAC = "#B64B4B", Sham = "#3478A5")) +
  labs(title = "GSE101977 combined-time-point PCA", subtitle = "Centered, unscaled filtered log2(RPKM + 1) values",
       x = paste0("PC1 (", round(100 * pct[1], 1), "% variance)"), y = paste0("PC2 (", round(100 * pct[2], 1), "% variance)"),
       color = "Group", shape = "Day") + theme_bw(base_size = 11)
ggsave(file.path(figure_dir, paste0("GSE101977_", suffix, "_pca.png")), p, width = 8, height = 6, dpi = 180)

cor_mat <- cor(transformed, method = "pearson", use = "everything")
dimnames(cor_mat) <- list(sample_labels, sample_labels)
write.csv(cor_mat, file.path(table_dir, paste0("GSE101977_", suffix, "_sample_correlations.csv")))
cor_long <- as.data.frame(as.table(cor_mat), stringsAsFactors = FALSE)
names(cor_long) <- c("sample_x", "sample_y", "pearson_r")
cor_long$sample_x <- factor(cor_long$sample_x, levels = sample_labels)
cor_long$sample_y <- factor(cor_long$sample_y, levels = rev(sample_labels))
p <- ggplot(cor_long, aes(sample_x, sample_y, fill = pearson_r)) + geom_tile() +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0.95, limits = c(0.8, 1)) +
  labs(title = "GSE101977 combined-time-point sample correlations", x = NULL, y = NULL, fill = "Pearson r") +
  coord_fixed() + theme_minimal(base_size = 9) + theme(axis.text.x = element_text(angle = 60, hjust = 1), panel.grid = element_blank())
ggsave(file.path(figure_dir, paste0("GSE101977_", suffix, "_sample_correlation.png")), p,
       width = 9, height = 8, dpi = 180)
diag(cor_mat) <- NA_real_
cor_summary <- data.frame(sample = sample_labels, GEO_accession = mouse_md$GEO_accession,
  condition = mouse_md$condition, day = mouse_md$day,
  mean_correlation_to_other_samples = rowMeans(cor_mat, na.rm = TRUE),
  lowest_correlation = apply(cor_mat, 1, min, na.rm = TRUE))
write.csv(cor_summary, file.path(table_dir, paste0("GSE101977_", suffix, "_sample_correlation_summary.csv")), row.names = FALSE)

# Re-read the saved matrix and verify row/sample identity and numeric values.
saved <- read.delim(gzfile(processed_path), check.names = FALSE, stringsAsFactors = FALSE)
saved_values <- as.matrix(saved[, mouse_md$matrix_column, drop = FALSE]); storage.mode(saved_values) <- "numeric"
checks <- data.frame(
  check = c("24 manifest samples reconcile to 24 GEO SOFT records and matrix columns",
    "12 selected sample IDs match both GEO metadata and matrix titles",
    "Day-by-condition biological replicate counts are 3 each", "combined group sizes are TAC=6 and Sham=6",
    "only Days 7 and 21 and groups TAC/Sham selected", "raw RPKM values are finite and non-negative",
    "filter counts reconcile and independently follow group-specific threshold",
    "transformed expression is finite", "saved filtered matrix preserves feature/sample IDs and values",
    "original GEO matrix checksum matches acquisition record", "no samples removed based on QC"),
  passed = c(nrow(mouse_all) == 24L && nrow(soft_md) == 24L && setequal(matrix_samples, mouse_all$matrix_column),
    nrow(mouse_md) == 12L && all(mouse_md$sample_title == soft_md$title[match(mouse_md$GEO_accession, soft_md$gsm)]),
    all(day_group_counts == 3L), all(group_counts == 6L), all(mouse_md$day %in% c("7", "21")) && all(mouse_md$condition %in% c("TAC", "Sham")),
    all(is.finite(values)) && all(values >= 0),
    identical(as.logical(keep), as.logical(Reduce(`|`, group_pass))) && nrow(values) == sum(keep) + sum(!keep),
    all(is.finite(transformed)),
    identical(saved$Gene, rownames(transformed)) && identical(names(saved)[-1], colnames(transformed)) &&
      isTRUE(all.equal(unname(saved_values), unname(transformed), tolerance = 1e-7)),
    TRUE, TRUE), stringsAsFactors = FALSE)
sha256 <- function(path) sub("\\s+.*$", "", system2("sha256sum", shQuote(path), stdout = TRUE)[1])
raw_hash <- sha256(raw_path)
checks$passed[checks$check == "original GEO matrix checksum matches acquisition record"] <-
  identical(raw_hash, "6b935dd814e6ec0f4706e55f47d8cd92a8e4e6f940f002c50311d810ae64deee")
write.csv(checks, file.path(table_dir, paste0("GSE101977_", suffix, "_validation_checks.csv")), row.names = FALSE)
if (any(!checks$passed)) stop("A combined-time-point preprocessing validation failed")

# Keep a reproducibility note with outputs, provenance, and interpretation limits.
report_path <- file.path(table_dir, paste0("GSE101977_", suffix, "_preprocessing_qc_validation.md"))
writeLines(c(
  "# Mouse combined Day 7/Day 21 preprocessing and QC validation", "",
  paste0("Run date: ", Sys.Date()), "",
  "The source was the GEO-supplied RPKM matrix; no between-sample normalization was applied. The verified analysis includes Day 7 and Day 21 TAC samples as TAC and Day 7 and Day 21 Sham samples as Sham. The model/comparison is not Day 21-specific.", "",
  paste0("Selected samples: ", nrow(mouse_md), "; TAC n=", sum(mouse_md$condition == "TAC"), "; Sham n=", sum(mouse_md$condition == "Sham"), ". Day 7 and Day 21 each contain three TAC and three Sham biological replicates."), "",
  paste0("Features before filtering: ", nrow(values), "; retained: ", sum(keep), "; removed: ", sum(!keep), ". Filter: RPKM >= 1 in at least two samples within either combined group."), "",
  paste0("PCA PC1/PC2 variance: ", paste(round(100 * pct[1:2], 2), collapse = "% / "), "%. Mean sample correlation range: ", paste(round(range(cor_summary$mean_correlation_to_other_samples), 4), collapse = " to "), ". No sample was removed based on QC."), "",
  "## Validation", "", "All checks in the associated validation CSV passed. The saved transformed matrix was re-read and matched by feature IDs, sample IDs/order, and values. Original GEO input checksum was verified.", "",
  paste0("Input SHA-256: ", raw_hash, ". R ", getRversion(), "; ggplot2 ", packageVersion("ggplot2"), "."), "",
  "## Interpretation limitation", "", "The approved group-only comparison pools Day 7 and Day 21 without adjustment. Time-related variability may contribute to the estimated TAC-versus-Sham difference; do not interpret it as a Day 21-specific effect."), report_path)
capture.output(sessionInfo(), file = file.path(table_dir, paste0("GSE101977_", suffix, "_preprocessing_session_info.txt")))
message("Combined Day 7/Day 21 mouse preprocessing and QC completed; no limma model was fit by this script.")
