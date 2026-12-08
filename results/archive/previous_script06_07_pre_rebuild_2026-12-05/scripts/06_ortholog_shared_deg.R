#!/usr/bin/env Rscript

# Purpose: map tested features to Ensembl IDs and compare shared human–mouse DEGs.
# Inputs: results/tables/GSE116250_limma_all_tested.csv;
#   results/tables/GSE101977_combined_day7_day21_limma_all_tested.csv;
#   results/tables/ensembl_compara_release116_human_mouse_records.csv;
#   results/tables/ensembl_compara_source_provenance.csv.
# Outputs (results/tables/): ensembl_compara_release116_human_mouse_records_combined_day7_day21.csv;
#   ensembl_compara_source_provenance_combined_day7_day21.csv;
#   ortholog_feature_mapping_audit_combined_day7_day21.csv;
#   human_mouse_one_to_one_ortholog_tested_pairs_combined_day7_day21.csv;
#   mouse_DEG_ortholog_status_combined_day7_day21.csv;
#   shared_DEGs_direction_concordant_combined_day7_day21.csv;
#   shared_DEGs_direction_discordant_combined_day7_day21.csv;
#   shared_DEGs_sign_indeterminate_combined_day7_day21.csv;
#   ortholog_mapping_summary_combined_day7_day21.csv;
#   shared_deg_analysis_summary_combined_day7_day21.csv;
#   ortholog_validation_checks_combined_day7_day21.csv;
#   ortholog_analysis_session_info_combined_day7_day21.txt;
#   results/figures/human_mouse_one_to_one_ortholog_effects_combined_day7_day21.png.
# Main steps: preserve unmapped/ambiguous cases, select eligible one-to-one pairs,
#   classify concordant/discordant DEGs by BH significance and effect signs, and plot all pairs.

suppressPackageStartupMessages({
  library(AnnotationDbi)
  library(org.Mm.eg.db)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = FALSE)
script_arg <- sub("^--file=", "", args[grepl("^--file=", args)])
if (length(script_arg) != 1L) stop("Run with Rscript scripts/06_ortholog_shared_deg.R")
project_root <- normalizePath(file.path(dirname(script_arg), ".."), mustWork = TRUE)
table_dir <- file.path(project_root, "results", "tables")
figure_dir <- file.path(project_root, "results", "figures")
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

human_file <- file.path(table_dir, "GSE116250_limma_all_tested.csv")
mouse_file <- file.path(table_dir, "GSE101977_combined_day7_day21_limma_all_tested.csv")
stopifnot(file.exists(human_file), file.exists(mouse_file))
human <- read.csv(human_file, stringsAsFactors = FALSE, check.names = FALSE)
mouse <- read.csv(mouse_file, stringsAsFactors = FALSE, check.names = FALSE)

# Confirm result schemas, unique source feature IDs, and the existing tested
# universes. Human GEO IDs are stable ENSG IDs; mouse GEO IDs are gene symbols.
required <- c("GEO_feature_ID", "symbol", "delta_log2_rpkm_plus1", "p_value", "adjusted_p_value_BH", "DEG_BH_lt_0_05")
for (x in list(human, mouse)) {
  if (!all(required %in% names(x))) stop("A limma table is missing required columns")
  if (anyNA(x$GEO_feature_ID) || any(!nzchar(x$GEO_feature_ID)) || anyDuplicated(x$GEO_feature_ID)) {
    stop("A limma table has missing or duplicated GEO feature IDs")
  }
  if (any(!is.finite(x$delta_log2_rpkm_plus1)) || any(!is.finite(x$p_value)) ||
      any(!is.finite(x$adjusted_p_value_BH))) stop("A limma table contains non-finite estimates or p-values")
}
if (nrow(human) != 21910L || nrow(mouse) != 12905L ||
    sum(human$adjusted_p_value_BH < 0.05) != 8497L ||
    sum(mouse$adjusted_p_value_BH < 0.05) != 2438L) {
  stop("Human or combined mouse tested/DEG counts differ from the approved results")
}

# Reuse the saved, release-pinned Ensembl Compara records from the reviewed
# human comparison. Map mouse GEO symbols to Ensembl IDs using the installed
# Bioconductor mouse annotation package, preserving one-to-many ambiguities.
ensembl_release <- 116L
compara_source <- file.path(table_dir, "ensembl_compara_release116_human_mouse_records.csv")
provenance_source <- file.path(table_dir, "ensembl_compara_source_provenance.csv")
if (!file.exists(compara_source) || !file.exists(provenance_source)) {
  stop("The saved Ensembl Compara release-116 source records/provenance are required")
}
compara <- read.csv(compara_source, stringsAsFactors = FALSE, check.names = FALSE, na.strings = c("", "NA"))
names(compara) <- c("human_ensembl_gene_id", "human_symbol_ensembl",
                    "mouse_ensembl_gene_id", "mouse_symbol_ensembl", "orthology_type")
compara <- unique(compara[compara$human_ensembl_gene_id %in% human$GEO_feature_ID, , drop = FALSE])
write.csv(compara, file.path(table_dir, "ensembl_compara_release116_human_mouse_records_combined_day7_day21.csv"),
          row.names = FALSE, na = "")

# Use exact mouse symbols from the GEO features as keys; candidate IDs and
# reverse duplicate-symbol relationships remain visible in the mapping audit.
mouse_map_raw <- AnnotationDbi::select(org.Mm.eg.db,
  keys = unique(mouse$GEO_feature_ID), columns = "ENSEMBL", keytype = "SYMBOL")
names(mouse_map_raw) <- c("GEO_feature_ID", "mouse_ensembl_gene_id")
mouse_map_raw <- unique(mouse_map_raw[!is.na(mouse_map_raw$mouse_ensembl_gene_id) &
                                       nzchar(mouse_map_raw$mouse_ensembl_gene_id), , drop = FALSE])
compara_sha256 <- sub("[[:space:]].*$", "",
  as.character(system2("sha256sum", shQuote(compara_source), stdout = TRUE)[1]))
source_provenance <- data.frame(
  source = c("Saved Ensembl Compara human-to-mouse orthology records",
             "Bioconductor org.Mm.eg.db SYMBOL-to-ENSEMBL mapping"),
  release = c(ensembl_release, NA_integer_),
  endpoint_or_file = c(compara_source, "AnnotationDbi::select(org.Mm.eg.db, keytype='SYMBOL', columns='ENSEMBL')"),
  source_sha256 = c(compara_sha256,
                    paste0("org.Mm.eg.db ", as.character(packageVersion("org.Mm.eg.db")))),
  observed_release_or_version = c("Ensembl Compara release 116 (existing verified source)",
                                  as.character(packageVersion("org.Mm.eg.db"))),
  retrieved_UTC = format(Sys.time(), tz = "UTC", usetz = TRUE),
  stringsAsFactors = FALSE
)
write.csv(source_provenance, file.path(table_dir, "ensembl_compara_source_provenance_combined_day7_day21.csv"), row.names = FALSE)

# Build complete source-feature to stable-gene-ID mapping audits for both
# species. For mouse, a source symbol is ambiguous if it maps to multiple IDs,
# or if the same Ensembl ID is claimed by multiple source feature rows.
human_map <- data.frame(
  GEO_feature_ID = human$GEO_feature_ID,
  stable_ensembl_gene_id = human$GEO_feature_ID,
  mapping_status = ifelse(grepl("^ENSG[0-9]{11}$", human$GEO_feature_ID),
                          "unambiguous_stable_ensembl_id", "unmatched_not_stable_ensembl_id"),
  n_candidate_ensembl_ids = ifelse(grepl("^ENSG[0-9]{11}$", human$GEO_feature_ID), 1L, 0L),
  source_symbol = human$symbol, stringsAsFactors = FALSE
)

mouse_map <- data.frame(GEO_feature_ID = mouse$GEO_feature_ID, stringsAsFactors = FALSE)
mouse_map$stable_ensembl_gene_id <- NA_character_
mouse_map$n_candidate_ensembl_ids <- 0L
mouse_ids_by_symbol <- split(mouse_map_raw$mouse_ensembl_gene_id, mouse_map_raw$GEO_feature_ID)
for (i in seq_len(nrow(mouse_map))) {
  ids <- unique(mouse_ids_by_symbol[[mouse_map$GEO_feature_ID[i]]])
  if (is.null(ids)) ids <- character()
  mouse_map$n_candidate_ensembl_ids[i] <- length(ids)
  if (length(ids) == 1L) mouse_map$stable_ensembl_gene_id[i] <- ids
}
reverse_n <- table(mouse_map$stable_ensembl_gene_id[!is.na(mouse_map$stable_ensembl_gene_id)])
mouse_map$n_source_features_per_ensembl_id <- ifelse(
  is.na(mouse_map$stable_ensembl_gene_id), 0L,
  as.integer(reverse_n[mouse_map$stable_ensembl_gene_id])
)
mouse_map$mapping_status <- ifelse(mouse_map$n_candidate_ensembl_ids == 0L, "unmatched_symbol",
  ifelse(mouse_map$n_candidate_ensembl_ids > 1L | mouse_map$n_source_features_per_ensembl_id > 1L,
         "ambiguous_symbol_to_ensembl_mapping", "unambiguous_symbol_to_ensembl_mapping"))
mouse_map$source_symbol <- mouse_map$GEO_feature_ID
mouse_map$stable_ensembl_gene_id[mouse_map$mapping_status != "unambiguous_symbol_to_ensembl_mapping"] <- NA_character_

# Retain the Compara relation class for every human stable ID and determine
# which source-feature pairs passed all identifier, orthology, and tested-set
# checks. Non-one-to-one, absent-counterpart, and ambiguous cases stay visible.
compara$human_ensembl_gene_id <- as.character(compara$human_ensembl_gene_id)
compara$mouse_ensembl_gene_id <- as.character(compara$mouse_ensembl_gene_id)
compara$orthology_type <- as.character(compara$orthology_type)
compara <- compara[!is.na(compara$human_ensembl_gene_id) & nzchar(compara$human_ensembl_gene_id), , drop = FALSE]
one2one <- compara[compara$orthology_type == "ortholog_one2one" &
                     !is.na(compara$mouse_ensembl_gene_id) & nzchar(compara$mouse_ensembl_gene_id), , drop = FALSE]
all_compara_by_human <- split(compara$mouse_ensembl_gene_id, compara$human_ensembl_gene_id)
all_compara_by_mouse <- split(compara$human_ensembl_gene_id, compara$mouse_ensembl_gene_id)
one2one_by_human <- split(one2one$mouse_ensembl_gene_id, one2one$human_ensembl_gene_id)
one2one_by_mouse <- split(one2one$human_ensembl_gene_id, one2one$mouse_ensembl_gene_id)
mouse_rows_by_ensembl <- split(which(mouse_map$mapping_status == "unambiguous_symbol_to_ensembl_mapping"),
                               mouse_map$stable_ensembl_gene_id[mouse_map$mapping_status == "unambiguous_symbol_to_ensembl_mapping"])
human_map$orthology_status <- "no_ensembl_compara_homolog"
human_map$orthology_candidate_count <- 0L
human_map$qualifying_mouse_ensembl_gene_id <- NA_character_
for (i in seq_len(nrow(human_map))) {
  id <- human_map$stable_ensembl_gene_id[i]
  if (is.na(id) || human_map$mapping_status[i] != "unambiguous_stable_ensembl_id") next
  rec <- unique(all_compara_by_human[[id]])
  rec <- rec[!is.na(rec) & nzchar(rec)]
  if (!length(rec)) next
  pairs <- unique(one2one_by_human[[id]])
  if (is.null(pairs)) pairs <- character()
  human_map$orthology_candidate_count[i] <- length(pairs)
  if (!length(pairs)) {
    human_map$orthology_status[i] <- "has_homolog_but_not_one_to_one"
  } else if (length(pairs) > 1L) {
    human_map$orthology_status[i] <- "ambiguous_multiple_one_to_one_records"
  } else {
    orth_mouse <- pairs[1]
    mouse_rows <- mouse_rows_by_ensembl[[orth_mouse]]
    if (is.null(mouse_rows)) mouse_rows <- integer()
    if (!length(mouse_rows)) {
      human_map$orthology_status[i] <- "one_to_one_mouse_feature_not_tested_or_unmapped"
    } else if (length(mouse_rows) > 1L) {
      human_map$orthology_status[i] <- "ambiguous_multiple_mouse_source_features"
    } else {
      human_map$orthology_status[i] <- "eligible_tested_one_to_one_pair"
      human_map$qualifying_mouse_ensembl_gene_id[i] <- orth_mouse
    }
  }
}

# Mirror orthology status onto each mouse feature, retaining all unmatched and
# non-qualifying features in the mapping audit.
mouse_map$orthology_status <- "no_ensembl_compara_homolog_in_tested_human_set"
mouse_map$orthology_candidate_count <- 0L
mouse_map$qualifying_human_ensembl_gene_id <- NA_character_
for (i in seq_len(nrow(mouse_map))) {
  id <- mouse_map$stable_ensembl_gene_id[i]
  if (is.na(id) || mouse_map$mapping_status[i] != "unambiguous_symbol_to_ensembl_mapping") next
  rec <- unique(all_compara_by_mouse[[id]])
  rec <- rec[!is.na(rec) & nzchar(rec)]
  if (!length(rec)) next
  human_ids <- unique(one2one_by_mouse[[id]])
  if (is.null(human_ids)) human_ids <- character()
  human_ids <- intersect(human_ids, human$GEO_feature_ID)
  mouse_map$orthology_candidate_count[i] <- length(human_ids)
  if (!length(unique(one2one_by_mouse[[id]]))) {
    mouse_map$orthology_status[i] <- "has_homolog_but_not_one_to_one"
  } else if (length(human_ids) > 1L) {
    mouse_map$orthology_status[i] <- "ambiguous_multiple_human_one_to_one_records"
  } else if (length(human_ids) == 1L) {
    hi <- match(human_ids, human_map$stable_ensembl_gene_id)
    if (human_map$orthology_status[hi] == "eligible_tested_one_to_one_pair") {
      mouse_map$orthology_status[i] <- "eligible_tested_one_to_one_pair"
      mouse_map$qualifying_human_ensembl_gene_id[i] <- human_ids
    } else {
      mouse_map$orthology_status[i] <- "one_to_one_human_feature_not_eligible_or_tested"
    }
  } else {
    mouse_map$orthology_status[i] <- "one_to_one_human_feature_not_tested"
  }
}

# Join each eligible pair to both full limma tables and classify the pair using
# the prespecified BH threshold and nonzero signs of transformed-expression
# differences. Keep all eligible tested pairs, including non-significant pairs.
classify_shared_deg <- function(human_q, mouse_q, human_delta, mouse_delta, cutoff = 0.05) {
  both_sig <- human_q < cutoff & mouse_q < cutoff
  human_sign <- sign(human_delta)
  mouse_sign <- sign(mouse_delta)
  ifelse(!both_sig, "other_tested_one_to_one_pair",
    ifelse(human_sign == 0 | mouse_sign == 0, "significant_both_indeterminate_sign",
      ifelse(human_sign == mouse_sign, "primary_shared_direction_concordant",
             "direction_discordant_significant")))
}

# Exercise every prespecified class with fixed, hand-built values so category
# logic is checked independently of the observed GEO results.
classification_fixture <- data.frame(
  human_q = c(0.01, 0.01, 0.01, 0.50, 0.01),
  mouse_q = c(0.04, 0.01, 0.50, 0.50, 0.01),
  human_delta = c(1, 1, 1, -1, 0),
  mouse_delta = c(2, -1, 1, -1, 1),
  expected = c("primary_shared_direction_concordant", "direction_discordant_significant",
               "other_tested_one_to_one_pair", "other_tested_one_to_one_pair",
               "significant_both_indeterminate_sign"),
  stringsAsFactors = FALSE
)
classification_fixture_passed <- identical(
  classify_shared_deg(classification_fixture$human_q, classification_fixture$mouse_q,
                      classification_fixture$human_delta, classification_fixture$mouse_delta),
  classification_fixture$expected
)
if (!classification_fixture_passed) stop("Shared-DEG classification fixture failed")

eligible_h <- human_map[human_map$orthology_status == "eligible_tested_one_to_one_pair", , drop = FALSE]
mouse_eligible <- mouse_map[mouse_map$orthology_status == "eligible_tested_one_to_one_pair", , drop = FALSE]
pair_keys <- merge(
  eligible_h[, c("GEO_feature_ID", "stable_ensembl_gene_id", "qualifying_mouse_ensembl_gene_id")],
  mouse_eligible[, c("GEO_feature_ID", "stable_ensembl_gene_id")],
  by.x = "qualifying_mouse_ensembl_gene_id", by.y = "stable_ensembl_gene_id",
  all = FALSE, sort = FALSE
)
if (anyDuplicated(pair_keys$GEO_feature_ID.x) || anyDuplicated(pair_keys$GEO_feature_ID.y)) {
  stop("Eligible one-to-one feature join produced duplicate human or mouse features")
}
human_for_pairs <- human[match(pair_keys$GEO_feature_ID.x, human$GEO_feature_ID), , drop = FALSE]
mouse_for_pairs <- mouse[match(pair_keys$GEO_feature_ID.y, mouse$GEO_feature_ID), , drop = FALSE]
pairs <- data.frame(
  human_GEO_feature_ID = human_for_pairs$GEO_feature_ID, human_symbol = human_for_pairs$symbol,
  human_ensembl_gene_id = pair_keys$stable_ensembl_gene_id,
  mouse_GEO_feature_ID = mouse_for_pairs$GEO_feature_ID, mouse_symbol = mouse_for_pairs$symbol,
  mouse_ensembl_gene_id = pair_keys$qualifying_mouse_ensembl_gene_id,
  human_delta_log2_rpkm_plus1 = human_for_pairs$delta_log2_rpkm_plus1,
  human_p_value = human_for_pairs$p_value, human_adjusted_p_value_BH = human_for_pairs$adjusted_p_value_BH,
  human_DEG_BH_lt_0_05 = human_for_pairs$adjusted_p_value_BH < 0.05,
  mouse_delta_log2_rpkm_plus1 = mouse_for_pairs$delta_log2_rpkm_plus1,
  mouse_p_value = mouse_for_pairs$p_value, mouse_adjusted_p_value_BH = mouse_for_pairs$adjusted_p_value_BH,
  mouse_DEG_BH_lt_0_05 = mouse_for_pairs$adjusted_p_value_BH < 0.05,
  stringsAsFactors = FALSE
)
if (nrow(pairs)) {
  human_sign <- sign(pairs$human_delta_log2_rpkm_plus1)
  mouse_sign <- sign(pairs$mouse_delta_log2_rpkm_plus1)
  pairs$human_effect_sign <- ifelse(human_sign > 0, "positive", ifelse(human_sign < 0, "negative", "zero"))
  pairs$mouse_effect_sign <- ifelse(mouse_sign > 0, "positive", ifelse(mouse_sign < 0, "negative", "zero"))
  pairs$shared_deg_class <- classify_shared_deg(
    pairs$human_adjusted_p_value_BH, pairs$mouse_adjusted_p_value_BH,
    pairs$human_delta_log2_rpkm_plus1, pairs$mouse_delta_log2_rpkm_plus1
  )
  pairs <- pairs[order(pairs$shared_deg_class, pairs$human_adjusted_p_value_BH,
                       pairs$mouse_adjusted_p_value_BH), , drop = FALSE]
  rownames(pairs) <- NULL
}

# Save detailed mapping and pair audits before producing concise summaries.
human_map$species <- "Homo sapiens"
mouse_map$species <- "Mus musculus"
feature_audit <- rbind(
  data.frame(species = human_map$species, GEO_feature_ID = human_map$GEO_feature_ID,
             stable_ensembl_gene_id = human_map$stable_ensembl_gene_id,
             source_symbol = human_map$source_symbol, feature_mapping_status = human_map$mapping_status,
             n_candidate_ensembl_ids = human_map$n_candidate_ensembl_ids,
             orthology_status = human_map$orthology_status,
             orthology_candidate_count = human_map$orthology_candidate_count,
             qualifying_ortholog_ensembl_gene_id = human_map$qualifying_mouse_ensembl_gene_id),
  data.frame(species = mouse_map$species, GEO_feature_ID = mouse_map$GEO_feature_ID,
             stable_ensembl_gene_id = mouse_map$stable_ensembl_gene_id,
             source_symbol = mouse_map$source_symbol, feature_mapping_status = mouse_map$mapping_status,
             n_candidate_ensembl_ids = mouse_map$n_candidate_ensembl_ids,
             orthology_status = mouse_map$orthology_status,
             orthology_candidate_count = mouse_map$orthology_candidate_count,
             qualifying_ortholog_ensembl_gene_id = mouse_map$qualifying_human_ensembl_gene_id)
)
write.csv(feature_audit, file.path(table_dir, "ortholog_feature_mapping_audit_combined_day7_day21.csv"), row.names = FALSE, na = "")
write.csv(pairs, file.path(table_dir, "human_mouse_one_to_one_ortholog_tested_pairs_combined_day7_day21.csv"), row.names = FALSE, na = "")
# Show the status of each mouse DEG alongside its stable-ID mapping and whether
# it entered the eligible tested one-to-one pair set.
mouse_deg_status <- merge(
  mouse[mouse$adjusted_p_value_BH < 0.05, , drop = FALSE],
  feature_audit[feature_audit$species == "Mus musculus", , drop = FALSE],
  by = "GEO_feature_ID", all.x = TRUE, sort = FALSE
)
write.csv(mouse_deg_status, file.path(table_dir, "mouse_DEG_ortholog_status_combined_day7_day21.csv"), row.names = FALSE, na = "")
write.csv(pairs[pairs$shared_deg_class == "primary_shared_direction_concordant", , drop = FALSE],
          file.path(table_dir, "shared_DEGs_direction_concordant_combined_day7_day21.csv"), row.names = FALSE, na = "")
write.csv(pairs[pairs$shared_deg_class == "direction_discordant_significant", , drop = FALSE],
          file.path(table_dir, "shared_DEGs_direction_discordant_combined_day7_day21.csv"), row.names = FALSE, na = "")
write.csv(pairs[pairs$shared_deg_class == "significant_both_indeterminate_sign", , drop = FALSE],
          file.path(table_dir, "shared_DEGs_sign_indeterminate_combined_day7_day21.csv"), row.names = FALSE, na = "")

# Report feature-level status counts and an analysis summary that reconciles
# tested genes, stable-ID mapping, Compara relationships, and pair classes.
mapping_summary <- do.call(rbind, lapply(c("Homo sapiens", "Mus musculus"), function(sp) {
  x <- feature_audit[feature_audit$species == sp, , drop = FALSE]
  data.frame(species = sp, tested_GEO_features = nrow(x),
    unambiguous_stable_ID_mapped = sum(grepl("^unambiguous", x$feature_mapping_status)),
    unmatched_to_stable_ID = sum(grepl("^unmatched", x$feature_mapping_status)),
    ambiguously_mapped = sum(grepl("^ambiguous", x$feature_mapping_status)),
    eligible_tested_one_to_one_pairs = sum(x$orthology_status == "eligible_tested_one_to_one_pair"),
    no_qualifying_one_to_one_pair_or_pair_not_tested = sum(x$orthology_status != "eligible_tested_one_to_one_pair"),
    stringsAsFactors = FALSE)
}))
write.csv(mapping_summary, file.path(table_dir, "ortholog_mapping_summary_combined_day7_day21.csv"), row.names = FALSE)

classes <- c("primary_shared_direction_concordant", "direction_discordant_significant",
             "significant_both_indeterminate_sign", "other_tested_one_to_one_pair")
class_counts <- table(factor(pairs$shared_deg_class, levels = classes))
analysis_summary <- data.frame(
  Ensembl_Compara_release = ensembl_release,
  human_tested_features = nrow(human), mouse_tested_features = nrow(mouse),
  human_DEGs_BH_lt_0_05 = sum(human$adjusted_p_value_BH < 0.05),
  mouse_DEGs_BH_lt_0_05 = sum(mouse$adjusted_p_value_BH < 0.05),
  eligible_tested_one_to_one_pairs = nrow(pairs),
  significant_in_both_datasets = sum(pairs$human_DEG_BH_lt_0_05 & pairs$mouse_DEG_BH_lt_0_05),
  primary_shared_direction_concordant = unname(class_counts["primary_shared_direction_concordant"]),
  direction_discordant_significant = unname(class_counts["direction_discordant_significant"]),
  significant_both_indeterminate_sign = unname(class_counts["significant_both_indeterminate_sign"]),
  other_tested_one_to_one_pairs = unname(class_counts["other_tested_one_to_one_pair"]),
  AnnotationDbi_version = as.character(packageVersion("AnnotationDbi")),
  org.Mm.eg.db_version = as.character(packageVersion("org.Mm.eg.db")),
  ggplot2_version = as.character(packageVersion("ggplot2")),
  query_timestamp_UTC = format(Sys.time(), tz = "UTC", usetz = TRUE),
  stringsAsFactors = FALSE
)
write.csv(analysis_summary, file.path(table_dir, "shared_deg_analysis_summary_combined_day7_day21.csv"), row.names = FALSE)

# Plot every eligible tested pair. The axes are per-species transformed-
# expression differences; they are compared by sign and pattern, not as raw
# expression values across species. No correlation coefficient is calculated.
if (!nrow(pairs)) stop("No eligible tested one-to-one ortholog pairs; inspect mapping audits")
if (nrow(pairs) != 9995L) stop("Eligible tested one-to-one pair count differs from the approved result")
plot <- ggplot(pairs, aes(x = human_delta_log2_rpkm_plus1, y = mouse_delta_log2_rpkm_plus1,
                          color = shared_deg_class)) +
  geom_hline(yintercept = 0, linewidth = 0.35, color = "#B0B0B0") +
  geom_vline(xintercept = 0, linewidth = 0.35, color = "#B0B0B0") +
  geom_point(alpha = 0.68, size = 1.35) +
  scale_color_manual(values = c(
    "primary_shared_direction_concordant" = "#1B9E77",
    "direction_discordant_significant" = "#D95F02",
    "significant_both_indeterminate_sign" = "#7570B3",
    "other_tested_one_to_one_pair" = "#BDBDBD"),
    breaks = c("primary_shared_direction_concordant", "direction_discordant_significant",
               "significant_both_indeterminate_sign", "other_tested_one_to_one_pair"),
    labels = c("Shared DEG, concordant", "Significant both, opposite signs",
               "Significant both, zero effect", "Other tested pairs")) +
  labs(title = "Human and mouse one-to-one ortholog expression differences",
       subtitle = paste0("Ensembl Compara release ", ensembl_release,
                         "; all eligible tested pairs; BH-adjusted p < 0.05 in both species for shared classes"),
       x = expression("Human DCM minus NF: " * Delta * log[2](RPKM + 1)),
       y = expression("Mouse combined Day 7/Day 21 TAC minus Sham: " * Delta * log[2](RPKM + 1)),
       color = NULL) +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom")
ggsave(file.path(figure_dir, "human_mouse_one_to_one_ortholog_effects_combined_day7_day21.png"), plot,
       width = 9, height = 7, dpi = 240)

# Fail-fast integrity checks and a saved record of key invariants. These checks
# ensure there is no duplicated pair, lost source ID in the feature audit, or
# inconsistent class/count total.
# Check fixed release-116 known-answer orthology examples as well as a missing
# symbol fixture. These IDs and relationships are specified independently of
# the tested-pair output above.
known_one_to_one <- unique(compara[
  compara$human_ensembl_gene_id == "ENSG00000184985" &
    compara$mouse_ensembl_gene_id == "ENSMUSG00000029093" &
    compara$orthology_type == "ortholog_one2one", , drop = FALSE
])
known_non_one_to_one <- unique(compara[
  compara$human_ensembl_gene_id == "ENSG00000165572" &
    compara$orthology_type == "ortholog_many2many", , drop = FALSE
])
unmatched_fixture_symbol <- "ZZZ_codex_validation_symbol_not_in_ensembl"
mapping_fixture_passed <- nrow(known_one_to_one) == 1L &&
  length(unique(known_non_one_to_one$mouse_ensembl_gene_id)) == 2L &&
  !any(mouse_map_raw$GEO_feature_ID == unmatched_fixture_symbol)
shared_significant_n <- sum(pairs$human_DEG_BH_lt_0_05 & pairs$mouse_DEG_BH_lt_0_05)
expected_class_counts <- c(
  primary_shared_direction_concordant = 503L,
  direction_discordant_significant = 298L,
  significant_both_indeterminate_sign = 0L,
  other_tested_one_to_one_pair = 9194L
)
observed_class_counts <- as.integer(class_counts[names(expected_class_counts)])
names(observed_class_counts) <- names(expected_class_counts)
classification_reconciles <- shared_significant_n == 801L &&
  unname(expected_class_counts["primary_shared_direction_concordant"] +
           expected_class_counts["direction_discordant_significant"]) == shared_significant_n &&
  identical(observed_class_counts, expected_class_counts) &&
  all(pairs$shared_deg_class == classify_shared_deg(
    pairs$human_adjusted_p_value_BH, pairs$mouse_adjusted_p_value_BH,
    pairs$human_delta_log2_rpkm_plus1, pairs$mouse_delta_log2_rpkm_plus1))
checks <- data.frame(
  check = c("Ensembl Compara release pinned to 116", "all human tested features audited",
            "all mouse tested features audited", "one row per eligible ortholog pair",
            "both species effects and adjusted p-values present", "pair class counts sum to eligible pairs",
            "mapping status counts reconcile to tested features", "human and mouse source feature IDs preserved",
            "fixed shared-DEG classification fixture", "fixed release-116 orthology mapping fixture",
            "approved eligible-pair and shared class counts match", "503 + 298 reconciles to 801 shared significant pairs",
            "scatterplot classes exactly match the underlying pair table"),
  passed = c(ensembl_release == 116L, sum(feature_audit$species == "Homo sapiens") == nrow(human),
             sum(feature_audit$species == "Mus musculus") == nrow(mouse),
             !anyDuplicated(paste(pairs$human_ensembl_gene_id, pairs$mouse_ensembl_gene_id, sep = "|")),
             all(is.finite(pairs$human_delta_log2_rpkm_plus1)) && all(is.finite(pairs$mouse_delta_log2_rpkm_plus1)) &&
               all(is.finite(pairs$human_adjusted_p_value_BH)) && all(is.finite(pairs$mouse_adjusted_p_value_BH)),
             sum(class_counts) == nrow(pairs),
             all(rowSums(mapping_summary[, c("unambiguous_stable_ID_mapped", "unmatched_to_stable_ID", "ambiguously_mapped")]) ==
                   mapping_summary$tested_GEO_features),
             setequal(human$GEO_feature_ID, feature_audit$GEO_feature_ID[feature_audit$species == "Homo sapiens"]) &&
               setequal(mouse$GEO_feature_ID, feature_audit$GEO_feature_ID[feature_audit$species == "Mus musculus"]),
             classification_fixture_passed, mapping_fixture_passed,
             nrow(pairs) == 9995L && sum(human$adjusted_p_value_BH < 0.05) == 8497L &&
               sum(mouse$adjusted_p_value_BH < 0.05) == 2438L &&
               identical(observed_class_counts, expected_class_counts),
             shared_significant_n == 801L && 503L + 298L == shared_significant_n,
             classification_reconciles),
  stringsAsFactors = FALSE
)
if (any(!checks$passed)) stop("An ortholog-analysis validation check failed")
write.csv(checks, file.path(table_dir, "ortholog_validation_checks_combined_day7_day21.csv"), row.names = FALSE)
capture.output(sessionInfo(), file = file.path(table_dir, "ortholog_analysis_session_info_combined_day7_day21.txt"))

message("Combined Day 7/Day 21 ortholog mapping and shared DEG comparison complete. GO BP enrichment was not run.")
