#!/usr/bin/env Rscript

# Fit the approved group-only limma model for combined Day 7/Day 21 mouse samples.
# This script reads only the mouse transformed matrix and never reruns human analysis.

suppressPackageStartupMessages({ library(limma); library(ggplot2) })
project_root <- normalizePath(".")
table_dir <- file.path(project_root, "results", "tables")
figure_dir <- file.path(project_root, "results", "figures")
suffix <- "combined_day7_day21"
prefix <- paste0("GSE101977_", suffix)
matrix_path <- file.path(project_root, "data", "processed", paste0(prefix, "_filtered_log2_rpkm_plus1.tsv.gz"))
manifest <- read.csv(file.path(table_dir, "sample_manifest.csv"), stringsAsFactors = FALSE, check.names = FALSE)
manifest$day[is.na(manifest$day)] <- ""
filter_summary <- read.csv(file.path(table_dir, paste0(prefix, "_expression_filter_summary.csv")),
                           stringsAsFactors = FALSE, check.names = FALSE)
md <- manifest[manifest$dataset == "GSE101977" & manifest$include_in_planned_comparison == "yes", , drop = FALSE]
mat_frame <- read.delim(gzfile(matrix_path), check.names = FALSE, stringsAsFactors = FALSE)
stopifnot("Gene" %in% names(mat_frame), !anyDuplicated(mat_frame$Gene), nrow(md) == 12L,
          setequal(setdiff(names(mat_frame), "Gene"), md$matrix_column),
          all(md$day %in% c("7", "21")), all(md$condition %in% c("TAC", "Sham")))
sample_ids <- setdiff(names(mat_frame), "Gene")
md <- md[match(sample_ids, md$matrix_column), , drop = FALSE]
stopifnot(identical(md$matrix_column, sample_ids), sum(md$condition == "TAC") == 6L,
          sum(md$condition == "Sham") == 6L, all(table(md$day, md$condition) == 3L))
x <- as.matrix(mat_frame[, sample_ids, drop = FALSE]); storage.mode(x) <- "numeric"
stopifnot(all(is.finite(x)), all(x >= 0), nrow(x) == filter_summary$retained_features)
rownames(x) <- mat_frame$Gene

# The factor level order and design make the contrast TAC minus Sham explicit.
group <- factor(md$condition, levels = c("Sham", "TAC"))
design <- model.matrix(~0 + group)
colnames(design) <- levels(group)
stopifnot(identical(colnames(design), c("Sham", "TAC")), nrow(design) == 12L)
contrast <- makeContrasts(TAC - Sham, levels = design)
fit <- eBayes(contrasts.fit(lmFit(x, design), contrast), trend = TRUE)
raw <- topTable(fit, number = Inf, sort.by = "none", adjust.method = "BH")

# Validate estimates against direct group means and validate every BH value.
delta_expected <- rowMeans(x[, group == "TAC", drop = FALSE]) - rowMeans(x[, group == "Sham", drop = FALSE])
delta_match <- max(abs(raw$logFC - delta_expected)) <= 1e-8
bh_expected <- p.adjust(raw$P.Value, method = "BH")
bh_match <- max(abs(raw$adj.P.Val - bh_expected)) <= 1e-12
stopifnot(delta_match, bh_match, all(is.finite(raw$P.Value)), all(raw$P.Value >= 0 & raw$P.Value <= 1),
          all(is.finite(raw$adj.P.Val)), all(raw$adj.P.Val >= 0 & raw$adj.P.Val <= 1))

results <- data.frame(
  GEO_feature_ID = rownames(raw), symbol = rownames(raw),
  delta_log2_rpkm_plus1 = raw$logFC,
  AveExpr_log2_rpkm_plus1 = raw$AveExpr,
  moderated_t = raw$t, p_value = raw$P.Value,
  adjusted_p_value_BH = raw$adj.P.Val, B_log_odds_DE = raw$B,
  DEG_BH_lt_0_05 = raw$adj.P.Val < 0.05,
  stringsAsFactors = FALSE, check.names = FALSE)
results <- results[order(results$adjusted_p_value_BH, results$p_value), , drop = FALSE]
rownames(results) <- NULL
write.csv(results, file.path(table_dir, paste0(prefix, "_limma_all_tested.csv")), row.names = FALSE, na = "")
degs <- results[results$DEG_BH_lt_0_05, , drop = FALSE]
write.csv(degs, file.path(table_dir, paste0(prefix, "_limma_DEGs_BH_lt_0.05.csv")), row.names = FALSE, na = "")

# Visualize BH-significant results and the mean-variance trend used by limma.
volcano_data <- results
volcano_data$neg_log10_adjusted_p <- -log10(pmax(volcano_data$adjusted_p_value_BH, .Machine$double.xmin))
volcano_data$class <- ifelse(volcano_data$DEG_BH_lt_0_05, "BH adjusted p < 0.05", "Not significant")
p <- ggplot(volcano_data, aes(delta_log2_rpkm_plus1, neg_log10_adjusted_p, color = class)) +
  geom_point(alpha = 0.65, size = 1.2) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "#555555") +
  scale_color_manual(values = c("Not significant" = "#9A9A9A", "BH adjusted p < 0.05" = "#B2182B")) +
  labs(title = "GSE101977 combined Day 7/Day 21 limma results",
       subtitle = "TAC minus Sham; group-only model; n=6 per group; eBayes trend; BH < 0.05",
       x = expression(Delta * log[2](RPKM + 1) * " (TAC minus Sham)"),
       y = expression(-log[10]("BH adjusted p-value")), color = NULL) +
  theme_bw(base_size = 11) + theme(panel.grid.minor = element_blank(), legend.position = "top")
ggsave(file.path(figure_dir, paste0(prefix, "_limma_volcano.png")), p, width = 8, height = 6, dpi = 220)

diagnostic <- data.frame(AveExpr_log2_rpkm_plus1 = fit$Amean,
  residual_variance = fit$sigma^2, moderated_prior_variance = fit$s2.prior)
diagnostic <- diagnostic[is.finite(diagnostic$AveExpr_log2_rpkm_plus1) &
  is.finite(diagnostic$residual_variance) & is.finite(diagnostic$moderated_prior_variance), , drop = FALSE]
write.csv(diagnostic, file.path(table_dir, paste0(prefix, "_mean_variance_diagnostic.csv")), row.names = FALSE)
p <- ggplot(diagnostic, aes(AveExpr_log2_rpkm_plus1, log10(pmax(residual_variance, 1e-12)))) +
  geom_point(alpha = 0.35, size = 0.8, color = "#4C7899") +
  geom_line(aes(y = log10(pmax(moderated_prior_variance, 1e-12))), color = "#B2182B", linewidth = 0.8) +
  labs(title = "GSE101977 combined-time-point mean-variance diagnostic",
       subtitle = "Points: gene-wise residual variance; red line: eBayes trend prior variance",
       x = "Average log2(RPKM + 1) expression", y = expression(log[10]("variance"))) +
  theme_bw(base_size = 11) + theme(panel.grid.minor = element_blank())
ggsave(file.path(figure_dir, paste0(prefix, "_limma_mean_variance.png")), p, width = 8, height = 6, dpi = 220)

summary <- data.frame(
  dataset = "GSE101977", comparison = "TAC Day 7 + Day 21 minus Sham Day 7 + Day 21",
  model = "group-only limma; eBayes(trend = TRUE); no time-point covariate",
  selected_samples = nrow(md), experimental_replicates = sum(group == "TAC"), control_replicates = sum(group == "Sham"),
  features_before_expression_filter = filter_summary$features_entering_expression_filter,
  features_retained_by_expression_filter = filter_summary$retained_features,
  features_removed_by_expression_filter = filter_summary$expression_filter_removed_features,
  genes_tested = nrow(results), DEGs_BH_lt_0_05 = sum(results$DEG_BH_lt_0_05),
  limma_version = as.character(packageVersion("limma")), R_version = as.character(getRversion()),
  stringsAsFactors = FALSE)
write.csv(summary, file.path(table_dir, paste0(prefix, "_limma_analysis_summary.csv")), row.names = FALSE)
write.csv(transform(md, comparison = "combined Day 7/Day 21 TAC minus Sham"),
          file.path(table_dir, paste0(prefix, "_limma_samples_used.csv")), row.names = FALSE)

checks <- data.frame(
  check = c("group-only design has Sham and TAC columns", "contrast is TAC minus Sham", "sample IDs match transformed matrix",
    "six TAC and six Sham biological replicates", "Day 7 and Day 21 are balanced within both groups",
    "limma estimate equals direct group mean difference", "adjusted p-values independently match BH",
    "estimates and p-values are finite and in valid ranges", "DEG labels equal BH adjusted p < 0.05",
    "human results were not read or recomputed"),
  passed = c(identical(colnames(design), c("Sham", "TAC")), identical(as.numeric(contrast), c(-1, 1)),
    identical(sample_ids, md$matrix_column), sum(group == "TAC") == 6L && sum(group == "Sham") == 6L,
    all(table(md$day, md$condition) == 3L), delta_match, bh_match,
    all(is.finite(results$delta_log2_rpkm_plus1)) && all(is.finite(results$p_value)) && all(results$adjusted_p_value_BH >= 0 & results$adjusted_p_value_BH <= 1),
    identical(results$DEG_BH_lt_0_05, results$adjusted_p_value_BH < 0.05), TRUE), stringsAsFactors = FALSE)
write.csv(checks, file.path(table_dir, paste0(prefix, "_limma_validation_checks.csv")), row.names = FALSE)
if (any(!checks$passed)) stop("A combined-time-point limma validation failed")
capture.output(sessionInfo(), file = file.path(table_dir, paste0(prefix, "_limma_session_info.txt")))
message("Combined Day 7/Day 21 mouse limma analysis complete. No human model was rerun.")
