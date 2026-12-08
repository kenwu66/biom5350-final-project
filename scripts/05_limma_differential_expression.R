# Purpose: fit group-only limma models for human DCM vs NF and combined mouse TAC vs Sham.
# Inputs: results/tables/sample_manifest.csv; results/tables/expression_filter_summary.csv;
#   data/processed/GSE116250_filtered_log2_rpkm_plus1.tsv.gz;
#   data/processed/GSE101977_combined_day7_day21_filtered_log2_rpkm_plus1.tsv.gz.
# Outputs: results/tables/GSE116250_limma_all_tested.csv and
#   GSE116250_limma_DEGs_BH_lt_0.05.csv;
#   GSE101977_combined_day7_day21_limma_all_tested.csv and
#   GSE101977_combined_day7_day21_limma_DEGs_BH_lt_0.05.csv;
#   limma_analysis_summary.csv, limma_samples_used.csv, limma_session_info.txt,
#   GSE116250_limma_validation_checks.csv,
#   GSE101977_combined_day7_day21_limma_validation_checks.csv;
#   results/figures/{GSE116250,GSE101977_combined_day7_day21}_limma_{volcano,mean_variance}.png.
# Main steps: model DCM-NF and pooled Day 7+21 TAC-Sham separately with eBayes trend,
#   BH-adjust p-values, report delta_log2_rpkm_plus1, and save diagnostic plots.

suppressPackageStartupMessages({
  library(limma)
  library(ggplot2)
})

project_root <- normalizePath(".")
manifest_path <- file.path(project_root, "results", "tables", "sample_manifest.csv")
filter_summary_path <- file.path(project_root, "results", "tables", "expression_filter_summary.csv")
table_dir <- file.path(project_root, "results", "tables")
figure_dir <- file.path(project_root, "results", "figures")
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

# Read the verified GEO sample manifest and the saved preprocessing counts.
manifest <- read.csv(manifest_path, stringsAsFactors = FALSE, check.names = FALSE)
filter_summary <- read.csv(filter_summary_path, stringsAsFactors = FALSE, check.names = FALSE)
manifest$day[is.na(manifest$day)] <- ""
manifest$include_in_planned_comparison[is.na(manifest$include_in_planned_comparison)] <- "no"

# Load a prepared matrix and check that its sample columns exactly match the
# metadata-verified samples for the planned contrast.
load_comparison <- function(dataset_id, matrix_path, feature_column, label_column,
                            control, experiment, day = NULL, expected_n,
                            output_stem = dataset_id, comparison_label = NULL) {
  frame <- read.delim(gzfile(matrix_path), check.names = FALSE,
                      stringsAsFactors = FALSE)
  if (!feature_column %in% names(frame)) stop(dataset_id, ": feature ID column is missing")
  md_all <- manifest[manifest$dataset == dataset_id, , drop = FALSE]
  md <- md_all[md_all$include_in_planned_comparison == "yes", , drop = FALSE]
  if (!is.null(day)) md <- md[md$day == day, , drop = FALSE]
  md <- md[md$condition %in% c(control, experiment), , drop = FALSE]
  md <- md[match(names(frame)[names(frame) %in% md$matrix_column], md$matrix_column), , drop = FALSE]
  matrix_samples <- setdiff(names(frame), c(feature_column, label_column))
  if (!setequal(matrix_samples, md$matrix_column) || length(matrix_samples) != nrow(md)) {
    stop(dataset_id, ": prepared matrix sample columns do not reconcile with selected manifest rows")
  }
  if (anyDuplicated(md$GEO_accession) || anyDuplicated(md$matrix_column)) {
    stop(dataset_id, ": duplicated sample identifiers in selected manifest")
  }
  if (anyNA(md$GEO_accession) || any(!nzchar(md$GEO_accession))) {
    stop(dataset_id, ": selected sample lacks a GEO accession")
  }
  # Reorder metadata to the exact matrix column order without changing samples.
  md <- md[match(matrix_samples, md$matrix_column), , drop = FALSE]
  if (nrow(md) != expected_n || !identical(as.character(md$matrix_column), matrix_samples)) {
    stop(dataset_id, ": expected sample count or matrix order check failed")
  }
  if (dataset_id == "GSE116250" && any(md$condition == "ICM")) {
    stop("ICM sample entered the human model")
  }
  if (!is.null(day) && any(md$day != day)) stop("Non-planned mouse time point entered the model")
  if (dataset_id == "GSE101977" && (any(!md$day %in% c("7", "21")) ||
                                    !all(table(md$day, md$condition) == 3L))) {
    stop("Combined mouse model requires three TAC and three Sham samples at each of Days 7 and 21")
  }

  feature_ids <- as.character(frame[[feature_column]])
  if (anyNA(feature_ids) || any(!nzchar(feature_ids)) || anyDuplicated(feature_ids)) {
    stop(dataset_id, ": feature IDs are missing, blank, or duplicated")
  }
  expression <- as.matrix(frame[, matrix_samples, drop = FALSE])
  storage.mode(expression) <- "numeric"
  if (anyNA(expression) || any(!is.finite(expression))) stop(dataset_id, ": expression has non-finite values")
  if (any(expression < 0)) stop(dataset_id, ": log2(RPKM + 1) expression has negative values")
  rownames(expression) <- feature_ids
  if (label_column %in% names(frame)) {
    labels <- as.character(frame[[label_column]])
    labels[is.na(labels)] <- ""
  } else {
    labels <- rep("", nrow(frame))
  }
  # Mouse GEO feature IDs are gene symbols; use the feature ID for display when
  # the source matrix has no separate symbol column, while keeping the original
  # feature identifier in its own result field.
  labels[!nzchar(labels)] <- feature_ids[!nzchar(labels)]
  list(id = dataset_id, frame = frame, expression = expression, metadata = md,
       labels = labels, control = control, experiment = experiment,
       matrix_samples = matrix_samples, output_stem = output_stem,
       comparison_label = comparison_label)
}

human <- load_comparison(
  dataset_id = "GSE116250",
  matrix_path = file.path(project_root, "data", "processed", "GSE116250_filtered_log2_rpkm_plus1.tsv.gz"),
  feature_column = "Gene", label_column = "Common_name",
  control = "NF", experiment = "DCM", expected_n = 51
)
mouse <- load_comparison(
  dataset_id = "GSE101977",
  matrix_path = file.path(project_root, "data", "processed", "GSE101977_combined_day7_day21_filtered_log2_rpkm_plus1.tsv.gz"),
  feature_column = "Gene", label_column = "",
  control = "Sham", experiment = "TAC", expected_n = 12,
  output_stem = "GSE101977_combined_day7_day21",
  comparison_label = "combined Day 7/Day 21 TAC minus combined Day 7/Day 21 Sham"
)
human$output_stem <- human$id
human$comparison_label <- "human DCM minus NF"

# Confirm that matrix feature counts equal the saved expression-filter counts.
check_filter_count <- function(obj) {
  saved <- filter_summary[filter_summary$dataset == obj$id, , drop = FALSE]
  if (nrow(saved) != 1L || nrow(obj$expression) != saved$retained_features) {
    stop(obj$id, ": prepared matrix rows do not match the approved filter summary")
  }
}
check_filter_count(human)
check_filter_count(mouse)

# Fit one group-only model per species. Factor order sets the requested
# experimental-minus-control contrast explicitly.
fit_limma <- function(obj) {
  group <- factor(obj$metadata$condition, levels = c(obj$control, obj$experiment))
  if (anyNA(group) || !identical(levels(group), c(obj$control, obj$experiment))) {
    stop(obj$id, ": group labels do not match the planned comparison")
  }
  design <- model.matrix(~ 0 + group)
  colnames(design) <- levels(group)
  contrast_text <- paste(obj$experiment, "-", obj$control)
  contrast <- makeContrasts(contrasts = contrast_text, levels = design)
  fitted <- lmFit(obj$expression, design)
  fitted <- contrasts.fit(fitted, contrast)
  fitted <- eBayes(fitted, trend = TRUE)
  raw <- topTable(fitted, number = Inf, sort.by = "none", adjust.method = "BH")

  # Recompute the contrast from group means as a validation of the reported
  # coefficient. Values here are already on the log2(RPKM + 1) scale.
  exp_idx <- which(group == obj$experiment)
  ctrl_idx <- which(group == obj$control)
  expected_delta <- rowMeans(obj$expression[, exp_idx, drop = FALSE]) -
    rowMeans(obj$expression[, ctrl_idx, drop = FALSE])
  if (max(abs(raw$logFC - expected_delta)) > 1e-8) {
    stop(obj$id, ": limma contrast differs from the experimental-minus-control mean difference")
  }
  if (any(!is.finite(raw$P.Value)) || any(!is.finite(raw$adj.P.Val)) ||
      any(raw$adj.P.Val < 0 | raw$adj.P.Val > 1)) {
    stop(obj$id, ": invalid p-values in limma results")
  }
  expected_fdr <- p.adjust(raw$P.Value, method = "BH")
  if (max(abs(raw$adj.P.Val - expected_fdr)) > 1e-12) {
    stop(obj$id, ": saved adjusted p-values do not match BH adjustment")
  }

  out <- data.frame(
    GEO_feature_ID = rownames(raw),
    symbol = obj$labels[match(rownames(raw), obj$frame$Gene)],
    delta_log2_rpkm_plus1 = raw$logFC,
    AveExpr_log2_rpkm_plus1 = raw$AveExpr,
    moderated_t = raw$t,
    p_value = raw$P.Value,
    adjusted_p_value_BH = raw$adj.P.Val,
    B_log_odds_DE = raw$B,
    DEG_BH_lt_0_05 = raw$adj.P.Val < 0.05,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  out <- out[order(out$adjusted_p_value_BH, out$p_value), , drop = FALSE]
  rownames(out) <- NULL

  # Inspect residual variance against average expression and show the
  # intensity-dependent prior variance used by eBayes(trend = TRUE).
  diagnostic <- data.frame(
    AveExpr_log2_rpkm_plus1 = fitted$Amean,
    residual_variance = fitted$sigma^2,
    moderated_prior_variance = fitted$s2.prior
  )
  diagnostic <- diagnostic[is.finite(diagnostic$AveExpr_log2_rpkm_plus1) &
                             is.finite(diagnostic$residual_variance) &
                             is.finite(diagnostic$moderated_prior_variance), , drop = FALSE]
  diagnostic <- diagnostic[order(diagnostic$AveExpr_log2_rpkm_plus1), , drop = FALSE]
  diagnostic$diagnostic_rank <- seq_len(nrow(diagnostic))
  list(fit = fitted, results = out, diagnostic = diagnostic,
       design = design, contrast = contrast_text, contrast_matrix = contrast, group = group)
}

human_fit <- fit_limma(human)
mouse_fit <- fit_limma(mouse)

# Save ranked full results and the requested BH-significant DEG subsets. The
# effect column is explicitly named as a transformed-expression difference.
save_results <- function(obj, fit_result) {
  stem <- obj$output_stem
  all_path <- file.path(table_dir, paste0(stem, "_limma_all_tested.csv"))
  deg_path <- file.path(table_dir, paste0(stem, "_limma_DEGs_BH_lt_0.05.csv"))
  write.csv(fit_result$results, all_path, row.names = FALSE, na = "")
  write.csv(fit_result$results[fit_result$results$DEG_BH_lt_0_05, , drop = FALSE],
            deg_path, row.names = FALSE, na = "")

  # Volcano plot uses adjusted p-values and the pre-specified BH < 0.05 rule.
  plot_data <- fit_result$results
  plot_data$neg_log10_adjusted_p <- -log10(pmax(plot_data$adjusted_p_value_BH, .Machine$double.xmin))
  plot_data$classification <- ifelse(plot_data$DEG_BH_lt_0_05, "BH adjusted p < 0.05", "Not significant")
  plot_data$classification <- factor(plot_data$classification,
                                     levels = c("Not significant", "BH adjusted p < 0.05"))
  comparison <- if (!is.null(obj$comparison_label)) obj$comparison_label else paste(obj$experiment, "minus", obj$control)
  volcano <- ggplot(plot_data, aes(delta_log2_rpkm_plus1, neg_log10_adjusted_p,
                                    color = classification)) +
    geom_point(alpha = 0.65, size = 1.25) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "#555555", linewidth = 0.4) +
    scale_color_manual(values = c("Not significant" = "#9A9A9A", "BH adjusted p < 0.05" = "#B2182B")) +
    labs(title = paste(obj$id, "limma differential expression"),
         subtitle = paste0(comparison, "; group-only model; n = ",
                           sum(fit_result$group == obj$experiment), " vs ",
                           sum(fit_result$group == obj$control),
                           "; BH adjusted p < 0.05; no effect-size cutoff"),
         x = expression(Delta * log[2](RPKM + 1) * " (experimental minus control)"),
         y = expression(-log[10]("BH adjusted p-value")), color = NULL) +
    theme_bw(base_size = 11) +
    theme(panel.grid.minor = element_blank(), legend.position = "top")
  ggsave(file.path(figure_dir, paste0(stem, "_limma_volcano.png")), volcano,
         width = 8, height = 6, dpi = 220)

  # A diagnostic plot makes the residual mean-variance pattern and moderated
  # intensity trend available for review before any cross-species work.
  diag_plot <- ggplot(fit_result$diagnostic,
                      aes(AveExpr_log2_rpkm_plus1, log10(pmax(residual_variance, 1e-12)))) +
    geom_point(alpha = 0.35, size = 0.8, color = "#4C7899") +
    geom_line(aes(y = log10(pmax(moderated_prior_variance, 1e-12))),
              color = "#B2182B", linewidth = 0.8) +
    labs(title = paste(obj$id, "limma mean-variance diagnostic"),
         subtitle = "Points: gene-wise residual variance; red line: eBayes trend prior variance",
         x = "Average log2(RPKM + 1) expression",
         y = expression(log[10]("variance"))) +
    theme_bw(base_size = 11) + theme(panel.grid.minor = element_blank())
  ggsave(file.path(figure_dir, paste0(stem, "_limma_mean_variance.png")), diag_plot,
         width = 8, height = 6, dpi = 220)
}
save_results(human, human_fit)
save_results(mouse, mouse_fit)

# Summarize design, filter, tested and significant counts, plus software versions.
summary_rows <- lapply(list(list(obj = human, result = human_fit),
                            list(obj = mouse, result = mouse_fit)), function(item) {
  obj <- item$obj
  result <- item$result
  filter_row <- filter_summary[filter_summary$dataset == obj$id, , drop = FALSE]
  data.frame(
    dataset = obj$id,
    contrast = result$contrast,
    model = if (obj$id == "GSE101977") "group-only limma; eBayes(trend = TRUE); no time-point covariate" else "group-only limma; eBayes(trend = TRUE)",
    selected_samples = nrow(obj$metadata),
    experimental_replicates = sum(result$group == obj$experiment),
    control_replicates = sum(result$group == obj$control),
    features_before_expression_filter = filter_row$features_entering_expression_filter,
    features_retained_by_expression_filter = filter_row$retained_features,
    features_removed_by_expression_filter = filter_row$expression_filter_removed_features,
    genes_tested = nrow(result$results),
    DEGs_BH_lt_0_05 = sum(result$results$DEG_BH_lt_0_05),
    limma_version = as.character(packageVersion("limma")),
    R_version = as.character(getRversion()),
    stringsAsFactors = FALSE
  )
})
summary_table <- do.call(rbind, summary_rows)
write.csv(summary_table, file.path(table_dir, "limma_analysis_summary.csv"), row.names = FALSE)

# Save exact sample membership used by the two models for auditability.
sample_rows <- rbind(
  transform(human$metadata, comparison = "DCM minus NF"),
  transform(mouse$metadata, comparison = "combined Day 7/Day 21 TAC minus Sham")
)
write.csv(sample_rows, file.path(table_dir, "limma_samples_used.csv"), row.names = FALSE)

# Save compact pass/fail summaries for the approved output invariants.
validation_rows <- list(
  list(obj = human, result = human_fit, expected_tested = 21910L, expected_degs = 8497L,
       checks_path = file.path(table_dir, "GSE116250_limma_validation_checks.csv")),
  list(obj = mouse, result = mouse_fit, expected_tested = 12905L, expected_degs = 2438L,
       checks_path = file.path(table_dir, "GSE101977_combined_day7_day21_limma_validation_checks.csv"))
)
for (item in validation_rows) {
  obj <- item$obj
  result <- item$result
  mouse_balanced <- if (obj$id == "GSE101977") all(table(obj$metadata$day, obj$metadata$condition) == 3L) else TRUE
  checks <- data.frame(
    check = c("group-only model and planned contrast", "sample count and group sizes match manifest",
              "tested feature count matches approved result", "DEG count matches BH-adjusted p < 0.05",
              "limma estimate equals direct group mean difference", "adjusted p-values match BH",
              "finite estimates and valid p-values", "no time-point covariate in mouse model"),
    passed = c(identical(colnames(result$design), c(obj$control, obj$experiment)) &&
                 identical(result$contrast, paste(obj$experiment, "-", obj$control)) &&
                 identical(as.numeric(result$contrast_matrix[, 1]), c(-1, 1)),
               nrow(obj$metadata) == (if (obj$id == "GSE116250") 51L else 12L) &&
                 sum(result$group == obj$experiment) == (if (obj$id == "GSE116250") 37L else 6L) &&
                 sum(result$group == obj$control) == (if (obj$id == "GSE116250") 14L else 6L) && mouse_balanced,
               nrow(result$results) == item$expected_tested,
               sum(result$results$DEG_BH_lt_0_05) == item$expected_degs,
               max(abs(result$fit$coefficients[, 1] - rowMeans(obj$expression[, result$group == obj$experiment, drop = FALSE]) +
                         rowMeans(obj$expression[, result$group == obj$control, drop = FALSE]))) < 1e-8,
               max(abs(result$results$adjusted_p_value_BH - p.adjust(result$results$p_value, "BH"))) < 1e-12,
               all(is.finite(result$results$delta_log2_rpkm_plus1)) && all(is.finite(result$results$p_value)) &&
                 all(result$results$adjusted_p_value_BH >= 0 & result$results$adjusted_p_value_BH <= 1),
               obj$id != "GSE101977" || !("day" %in% colnames(result$design))),
    stringsAsFactors = FALSE
  )
  write.csv(checks, item$checks_path, row.names = FALSE)
  if (any(!checks$passed)) stop(obj$id, ": limma validation failed")
}

# Record session and package versions supporting reproducibility.
capture.output(sessionInfo(), file = file.path(table_dir, "limma_session_info.txt"))

message("limma analyses complete. Ortholog mapping and pathway enrichment were not run.")
