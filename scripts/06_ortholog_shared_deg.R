# Purpose: map human and mouse Script 05 results through Ensembl Compara
#   Release 116 and classify shared DEGs by direction.
# Inputs:
#   results/tables/ensembl_compara_release116_human_mouse_records.csv
#   results/tables/ensembl_compara_source_provenance.csv
#   results/tables/GSE116250_limma_all_tested.csv
#   results/tables/GSE116250_limma_DEGs_BH_lt_0.05.csv
#   results/tables/GSE101977_combined_day7_day21_limma_all_tested.csv
#   results/tables/GSE101977_combined_day7_day21_limma_DEGs_BH_lt_0.05.csv
# Outputs:
#   results/tables/GSE116250_GSE101977_release116_feature_mapping_audit.csv
#   results/tables/GSE116250_GSE101977_release116_feature_mapping_summary.csv
#   results/tables/GSE116250_GSE101977_release116_unmatched_ambiguous_mappings.csv
#   results/tables/GSE116250_GSE101977_release116_eligible_one2one_tested_pairs.csv
#   results/tables/GSE116250_GSE101977_release116_shared_DEGs.csv
#   results/tables/GSE116250_GSE101977_release116_shared_DEG_summary.csv
#   results/tables/GSE116250_GSE101977_release116_validation_checks.csv
#   results/tables/GSE116250_GSE101977_release116_session_info.txt
#   results/figures/GSE116250_GSE101977_release116_ortholog_effect_scatter.png
# Main steps: validate reference provenance; map GEO features to stable IDs;
#   retain unique one-to-one pairs tested in both datasets; classify
#   concordant, discordant, and other pairs; plot signed effects.
#   The active mouse results combine Day 7 and Day 21 TAC/Sham without a
#   time-point covariate. This script does not query Ensembl or regenerate
#   reference data.
# Dependencies: R packages data.table, ggplot2, and digest.
# Run from the project root: Rscript scripts/06_ortholog_shared_deg.R

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

project_root <- normalizePath(".", mustWork = TRUE)
table_dir <- file.path(project_root, "results", "tables")
figure_dir <- file.path(project_root, "results", "figures")
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

# Read only the active standalone reference and approved Script 05 results.
inputs <- list(
  reference = file.path(table_dir, "ensembl_compara_release116_human_mouse_records.csv"),
  provenance = file.path(table_dir, "ensembl_compara_source_provenance.csv"),
  human_all = file.path(table_dir, "GSE116250_limma_all_tested.csv"),
  human_sig = file.path(table_dir, "GSE116250_limma_DEGs_BH_lt_0.05.csv"),
  mouse_all = file.path(table_dir, "GSE101977_combined_day7_day21_limma_all_tested.csv"),
  mouse_sig = file.path(table_dir, "GSE101977_combined_day7_day21_limma_DEGs_BH_lt_0.05.csv")
)
missing_inputs <- names(inputs)[!file.exists(unlist(inputs))]
if (length(missing_inputs)) stop("Missing required inputs: ", paste(missing_inputs, collapse = ", "))
reference <- fread(inputs$reference, na.strings = c("", "NA"), check.names = FALSE)
provenance <- fread(inputs$provenance, na.strings = c("", "NA"), check.names = FALSE)
human <- fread(inputs$human_all, na.strings = c("", "NA"), check.names = FALSE)
human_sig_file <- fread(inputs$human_sig, na.strings = c("", "NA"), check.names = FALSE)
mouse <- fread(inputs$mouse_all, na.strings = c("", "NA"), check.names = FALSE)
mouse_sig_file <- fread(inputs$mouse_sig, na.strings = c("", "NA"), check.names = FALSE)

# Record each internal validation and stop immediately if an invariant fails.
validation <- data.table(check = character(), passed = logical(), details = character())
check <- function(name, ok, details) {
  ok <- isTRUE(ok)
  validation <<- rbind(validation, data.table(check = name, passed = ok, details = details))
  if (!ok) stop("Validation failed: ", name, " — ", details)
}

reference_cols <- c("human_ensembl_gene_id", "human_symbol_ensembl",
  "mouse_ensembl_gene_id", "mouse_symbol_ensembl", "orthology_type")
result_cols <- c("GEO_feature_ID", "symbol", "delta_log2_rpkm_plus1",
  "adjusted_p_value_BH", "DEG_BH_lt_0_05")
prov_cols <- c("record_type", "artifact", "ensembl_release", "status", "sha256")
check("reference_required_columns", all(reference_cols %in% names(reference)),
  paste("Required:", paste(reference_cols, collapse = ", ")))
check("provenance_required_columns", all(prov_cols %in% names(provenance)),
  paste("Required:", paste(prov_cols, collapse = ", ")))
check("release_116_provenance", all(provenance$ensembl_release[!is.na(provenance$ensembl_release)] == "116") &&
  any(provenance$record_type == "release_verification" & provenance$status == "verified"),
  "Source provenance identifies Release 116 and verified archive registry")
check("human_result_columns", all(result_cols %in% names(human)) && all(result_cols %in% names(human_sig_file)),
  "Script 05 human result tables have the required columns")
check("mouse_result_columns", all(result_cols %in% names(mouse)) && all(result_cols %in% names(mouse_sig_file)),
  "Script 05 combined-mouse result tables have the required columns")

# Confirm these are the generated reference bytes whose SHA-256 was recorded by
# the standalone retrieval step; no retrieval or historical comparison occurs.
ref_hash <- digest::digest(file = inputs$reference, algo = "sha256", serialize = FALSE)
recorded_hash <- provenance[record_type == "generated_output" &
  artifact == basename(inputs$reference), unique(sha256)]
check("reference_sha256_matches_provenance", length(recorded_hash) == 1L &&
  identical(recorded_hash, ref_hash), paste("SHA-256:", ref_hash))

# Verify reference IDs, classes, pair structure, and duplicate status.
official_types <- c("ortholog_one2one", "ortholog_one2many", "ortholog_many2many")
unmatched_types <- c("unmatched_no_mouse_ortholog", "unmatched_no_human_ortholog")
check("reference_orthology_classes", all(reference$orthology_type %in% c(official_types, unmatched_types)),
  paste("Observed:", paste(sort(unique(reference$orthology_type)), collapse = ", ")))
check("reference_human_id_format", all(grepl("^ENSG[0-9]{11}$", na.omit(reference$human_ensembl_gene_id))),
  "All nonmissing human IDs use the stable ENSG format")
check("reference_mouse_id_format", all(grepl("^ENSMUSG[0-9]{11}$", na.omit(reference$mouse_ensembl_gene_id))),
  "All nonmissing mouse IDs use the stable ENSMUSG format")
check("reference_no_duplicate_records", !anyDuplicated(reference[, .(
  human_ensembl_gene_id, mouse_ensembl_gene_id, orthology_type)]),
  "No duplicate species-pair/classification records")
paired_ref <- reference[orthology_type %in% official_types]
unmatched_ref <- reference[orthology_type %in% unmatched_types]
check("paired_reference_has_both_ids", all(!is.na(paired_ref$human_ensembl_gene_id) &
  !is.na(paired_ref$mouse_ensembl_gene_id)), "Official orthology pairs have both IDs")
check("unmatched_reference_is_one_sided", all(xor(is.na(unmatched_ref$human_ensembl_gene_id),
  is.na(unmatched_ref$mouse_ensembl_gene_id))), "Each unmatched record has exactly one species ID")

# Verify the expected tested/significant totals and BH flags in Script 05 files.
validate_result <- function(all_result, sig_result, n_tested, n_sig, label) {
  check(paste0(label, "_tested_count"), nrow(all_result) == n_tested,
    paste("Expected", n_tested, "tested; observed", nrow(all_result)))
  check(paste0(label, "_feature_ids_unique"), !anyNA(all_result$GEO_feature_ID) &&
    all(nzchar(all_result$GEO_feature_ID)) && !anyDuplicated(all_result$GEO_feature_ID),
    "Tested feature IDs are nonmissing and unique")
  check(paste0(label, "_bh_flags_match_adjusted_p"),
    all(as.logical(all_result$DEG_BH_lt_0_05) == (all_result$adjusted_p_value_BH < 0.05)),
    "BH flags match adjusted p-value < 0.05")
  actual_sig <- all_result[adjusted_p_value_BH < 0.05]
  check(paste0(label, "_significant_count"), nrow(actual_sig) == n_sig && nrow(sig_result) == n_sig,
    paste("Expected", n_sig, "significant; all-tested and DEG files contain",
      nrow(actual_sig), "and", nrow(sig_result)))
  check(paste0(label, "_deg_file_matches_all_tested"),
    !anyDuplicated(sig_result$GEO_feature_ID) && setequal(actual_sig$GEO_feature_ID, sig_result$GEO_feature_ID),
    "BH-significant file matches exactly the all-tested table subset")
}
validate_result(human, human_sig_file, 21910L, 8497L, "human")
validate_result(mouse, mouse_sig_file, 12905L, 2438L, "mouse_combined_day7_day21")
check("human_features_are_stable_ensembl_ids", all(grepl("^ENSG[0-9]{11}$", human$GEO_feature_ID)),
  "Human GEO feature IDs are stable Ensembl gene IDs")

# Build the mouse symbol dictionary from the new Release 116 table. Multiple
# stable IDs for one symbol remain explicitly ambiguous in the audit.
mouse_dictionary <- unique(reference[!is.na(mouse_ensembl_gene_id) &
  !is.na(mouse_symbol_ensembl) & nzchar(mouse_symbol_ensembl),
  .(feature_key = mouse_symbol_ensembl, candidate_id = mouse_ensembl_gene_id)])
mouse_candidates <- mouse_dictionary[, .(
  candidate_count = uniqueN(candidate_id),
  candidate_ensembl_gene_ids = paste(sort(unique(candidate_id)), collapse = ";")
), by = feature_key]

# Human features are stable IDs; mouse GEO features are symbols. Keep every
# tested feature in the audit, including unmatched and ambiguous cases.
human_map <- data.table(species = "Human", GEO_feature_ID = human$GEO_feature_ID,
  display_symbol = human$symbol, mapping_method = "direct_stable_ensembl_id")
human_ids <- unique(reference[!is.na(human_ensembl_gene_id), human_ensembl_gene_id])
human_map[, candidate_count := as.integer(GEO_feature_ID %in% human_ids)]
human_map[, candidate_ensembl_gene_ids := fifelse(candidate_count == 1L, GEO_feature_ID, NA_character_)]
human_map[, `:=`(mapped_ensembl_gene_id = NA_character_, mapping_status = "unmatched_not_in_reference")]
human_map[candidate_count == 1L, `:=`(mapped_ensembl_gene_id = GEO_feature_ID,
  mapping_status = "mapped_unique")]

mouse_map <- data.table(species = "Mouse", GEO_feature_ID = mouse$GEO_feature_ID,
  display_symbol = mouse$symbol, mapping_method = "exact_Ensembl_Release_116_symbol")
mouse_map <- merge(mouse_map, mouse_candidates, by.x = "GEO_feature_ID", by.y = "feature_key",
  all.x = TRUE, sort = FALSE)
mouse_map <- mouse_map[match(mouse$GEO_feature_ID, mouse_map$GEO_feature_ID)]
mouse_map[is.na(candidate_count), candidate_count := 0L]
mouse_map[, `:=`(mapped_ensembl_gene_id = NA_character_, mapping_status = "unmatched_symbol")]
mouse_map[candidate_count == 1L, `:=`(mapped_ensembl_gene_id = candidate_ensembl_gene_ids,
  mapping_status = "mapped_unique")]
mouse_map[candidate_count > 1L, mapping_status := "ambiguous_symbol_multiple_gene_ids"]

# If multiple tested symbols resolve to the same stable ID, mark each as
# ambiguous and withhold it from ortholog matching.
mouse_collisions <- mouse_map[mapping_status == "mapped_unique",
  .N, by = mapped_ensembl_gene_id][N > 1L, mapped_ensembl_gene_id]
mouse_map[mapped_ensembl_gene_id %in% mouse_collisions,
  `:=`(mapped_ensembl_gene_id = NA_character_,
       mapping_status = "ambiguous_multiple_features_same_gene_id")]
mapping_audit <- rbindlist(list(human_map, mouse_map), use.names = TRUE, fill = TRUE)
check("mapping_audit_one_row_per_feature", !anyDuplicated(mapping_audit[, .(species, GEO_feature_ID)]),
  "Each tested feature has exactly one audit row")
check("mapping_status_explicit", all(mapping_audit$mapping_status %in% c(
  "mapped_unique", "unmatched_not_in_reference", "unmatched_symbol",
  "ambiguous_symbol_multiple_gene_ids", "ambiguous_multiple_features_same_gene_id")),
  "All mapping outcomes have an explicit status")
check("mapped_gene_id_formats", all(grepl("^ENSG[0-9]{11}$",
  mapping_audit[species == "Human" & mapping_status == "mapped_unique", mapped_ensembl_gene_id])) &&
  all(grepl("^ENSMUSG[0-9]{11}$",
  mapping_audit[species == "Mouse" & mapping_status == "mapped_unique", mapped_ensembl_gene_id])),
  "Unique mappings use species-appropriate stable IDs")
check("mapped_ids_unique_per_species", !anyDuplicated(mapping_audit[
  mapping_status == "mapped_unique", .(species, mapped_ensembl_gene_id)]),
  "No stable ID is assigned to multiple tested features within a species")

# Eligible pairs are Release 116 one-to-one orthologs with both genes tested and
# mapped uniquely. Join signed Script 05 effects and BH-adjusted p-values.
one2one <- unique(reference[orthology_type == "ortholog_one2one",
  .(human_ensembl_gene_id, mouse_ensembl_gene_id)])
human_unique <- human_map[mapping_status == "mapped_unique",
  .(human_ensembl_gene_id = mapped_ensembl_gene_id, human_feature_id = GEO_feature_ID)]
mouse_unique <- mouse_map[mapping_status == "mapped_unique",
  .(mouse_ensembl_gene_id = mapped_ensembl_gene_id, mouse_feature_id = GEO_feature_ID)]
eligible <- merge(one2one, human_unique, by = "human_ensembl_gene_id")
eligible <- merge(eligible, mouse_unique, by = "mouse_ensembl_gene_id")
hres <- human[, .(human_feature_id = GEO_feature_ID, human_symbol = symbol,
  human_delta_log2_rpkm_plus1 = delta_log2_rpkm_plus1,
  human_adjusted_p_value_BH = adjusted_p_value_BH,
  human_significant_BH_lt_0_05 = as.logical(DEG_BH_lt_0_05))]
mres <- mouse[, .(mouse_feature_id = GEO_feature_ID, mouse_symbol = symbol,
  mouse_delta_log2_rpkm_plus1 = delta_log2_rpkm_plus1,
  mouse_adjusted_p_value_BH = adjusted_p_value_BH,
  mouse_significant_BH_lt_0_05 = as.logical(DEG_BH_lt_0_05))]
eligible <- merge(eligible, hres, by = "human_feature_id")
eligible <- merge(eligible, mres, by = "mouse_feature_id")
check("eligible_pairs_unique", !anyDuplicated(eligible[, .(human_ensembl_gene_id,
  mouse_ensembl_gene_id)]) && !anyDuplicated(eligible$human_ensembl_gene_id) &&
  !anyDuplicated(eligible$mouse_ensembl_gene_id),
  paste(nrow(eligible), "eligible pairs; both stable IDs are unique"))
check("eligible_pairs_match_reference", nrow(fsetdiff(
  eligible[, .(human_ensembl_gene_id, mouse_ensembl_gene_id)], one2one)) == 0L,
  "Every eligible pair is classified ortholog_one2one in Release 116")
check("eligible_statistics_present", all(is.finite(eligible$human_delta_log2_rpkm_plus1)) &&
  all(is.finite(eligible$mouse_delta_log2_rpkm_plus1)) &&
  all(is.finite(eligible$human_adjusted_p_value_BH)) &&
  all(is.finite(eligible$mouse_adjusted_p_value_BH)),
  "Every eligible pair has finite effects and adjusted p-values in both species")

# Classify every eligible pair and preserve indeterminate signs separately.
eligible[, classification := "not_significant_both"]
eligible[human_significant_BH_lt_0_05 & !mouse_significant_BH_lt_0_05,
  classification := "human_only_significant"]
eligible[!human_significant_BH_lt_0_05 & mouse_significant_BH_lt_0_05,
  classification := "mouse_only_significant"]
both_sig <- eligible$human_significant_BH_lt_0_05 & eligible$mouse_significant_BH_lt_0_05
indeterminate <- both_sig & (eligible$human_delta_log2_rpkm_plus1 == 0 |
  eligible$mouse_delta_log2_rpkm_plus1 == 0)
eligible[indeterminate, classification := "shared_sign_indeterminate"]
eligible[both_sig & !indeterminate &
  sign(human_delta_log2_rpkm_plus1) == sign(mouse_delta_log2_rpkm_plus1),
  classification := "shared_concordant"]
eligible[both_sig & !indeterminate &
  sign(human_delta_log2_rpkm_plus1) != sign(mouse_delta_log2_rpkm_plus1),
  classification := "shared_discordant"]
shared <- eligible[startsWith(classification, "shared_")]
class_counts <- eligible[, .N, by = classification][order(classification)]
shared_n <- nrow(shared)
concordant_n <- shared[classification == "shared_concordant", .N]
discordant_n <- shared[classification == "shared_discordant", .N]
indeterminate_n <- shared[classification == "shared_sign_indeterminate", .N]
check("shared_classifications_reconcile", concordant_n + discordant_n + indeterminate_n == shared_n,
  paste(shared_n, "shared =", concordant_n, "concordant +", discordant_n,
    "discordant +", indeterminate_n, "sign-indeterminate"))
check("shared_classification_matches_effect_signs",
  all(shared[classification == "shared_concordant",
    sign(human_delta_log2_rpkm_plus1) == sign(mouse_delta_log2_rpkm_plus1)]) &&
  all(shared[classification == "shared_discordant",
    sign(human_delta_log2_rpkm_plus1) != sign(mouse_delta_log2_rpkm_plus1)]) &&
  all(shared[classification == "shared_sign_indeterminate",
    human_delta_log2_rpkm_plus1 == 0 | mouse_delta_log2_rpkm_plus1 == 0]),
  "Shared direction labels agree with observed effect signs")
check("shared_rows_significant_in_both", all(shared$human_significant_BH_lt_0_05 &
  shared$mouse_significant_BH_lt_0_05 & shared$human_adjusted_p_value_BH < 0.05 &
  shared$mouse_adjusted_p_value_BH < 0.05), "All shared rows pass BH < 0.05 in both species")

# Create reviewable mapping summaries, including rows with unmatched/ambiguous IDs.
mapping_summary <- mapping_audit[, .N, by = .(species, mapping_status)][order(species, mapping_status)]
mapping_issues <- mapping_audit[mapping_status != "mapped_unique"]
summary <- data.table(
  metric = c("human_tested_genes", "human_significant_DEGs_BH_lt_0.05",
    "mouse_combined_day7_day21_tested_genes", "mouse_combined_day7_day21_significant_DEGs_BH_lt_0.05",
    "human_mapped_unique", "human_unmatched", "human_ambiguous",
    "mouse_mapped_unique", "mouse_unmatched", "mouse_ambiguous",
    "eligible_tested_one_to_one_pairs", "shared_significant_both_species",
    "shared_concordant", "shared_discordant", "shared_sign_indeterminate"),
  value = c(nrow(human), nrow(human_sig_file), nrow(mouse), nrow(mouse_sig_file),
    human_map[mapping_status == "mapped_unique", .N],
    human_map[mapping_status == "unmatched_not_in_reference", .N], 0L,
    mouse_map[mapping_status == "mapped_unique", .N],
    mouse_map[mapping_status == "unmatched_symbol", .N],
    mouse_map[startsWith(mapping_status, "ambiguous"), .N],
    nrow(eligible), shared_n, concordant_n, discordant_n, indeterminate_n),
  details = c("GSE116250; DCM vs NF", "BH-adjusted p < 0.05",
    "GSE101977; Day 7/Day 21 pooled TAC vs pooled Sham; no time-point covariate",
    "BH-adjusted p < 0.05", "Direct stable Ensembl ID match",
    "Human feature ID absent from the Release 116 reference catalog",
    "Stable human feature IDs are direct and unique; duplicate IDs are rejected",
    "Mouse symbol maps to one Ensembl stable ID without a tested-feature collision",
    "Mouse symbol absent from Release 116 reference symbols",
    "Mouse symbol has multiple IDs or multiple features collide on one ID",
    "Both species tested and uniquely mapped; reference class ortholog_one2one",
    "BH-adjusted p < 0.05 in both species", "Same nonzero effect sign",
    "Opposite effect signs", "Both significant with an effect estimate equal to zero")
)

# Write new Script 06 outputs under release-specific names; no archived outputs
# are inputs and no existing Script 05 or reference outputs are modified.
outputs <- list(
  mapping_audit = file.path(table_dir, "GSE116250_GSE101977_release116_feature_mapping_audit.csv"),
  mapping_summary = file.path(table_dir, "GSE116250_GSE101977_release116_feature_mapping_summary.csv"),
  mapping_issues = file.path(table_dir, "GSE116250_GSE101977_release116_unmatched_ambiguous_mappings.csv"),
  eligible_pairs = file.path(table_dir, "GSE116250_GSE101977_release116_eligible_one2one_tested_pairs.csv"),
  shared = file.path(table_dir, "GSE116250_GSE101977_release116_shared_DEGs.csv"),
  shared_summary = file.path(table_dir, "GSE116250_GSE101977_release116_shared_DEG_summary.csv"),
  checks = file.path(table_dir, "GSE116250_GSE101977_release116_validation_checks.csv"),
  figure = file.path(figure_dir, "GSE116250_GSE101977_release116_ortholog_effect_scatter.png"),
  session = file.path(table_dir, "GSE116250_GSE101977_release116_session_info.txt")
)
fwrite(mapping_audit, outputs$mapping_audit, na = "")
fwrite(mapping_summary, outputs$mapping_summary, na = "")
fwrite(mapping_issues, outputs$mapping_issues, na = "")
fwrite(eligible, outputs$eligible_pairs, na = "")
fwrite(shared, outputs$shared, na = "")
fwrite(summary, outputs$shared_summary, na = "")

# Plot all eligible tested one-to-one pairs and distinguish shared DEG classes.
plot_data <- copy(eligible)
plot_data[, plot_class := factor(classification, levels = c(
  "not_significant_both", "human_only_significant", "mouse_only_significant",
  "shared_concordant", "shared_discordant", "shared_sign_indeterminate"))]
effect_plot <- ggplot(plot_data, aes(x = human_delta_log2_rpkm_plus1,
  y = mouse_delta_log2_rpkm_plus1, color = plot_class)) +
  geom_hline(yintercept = 0, linewidth = 0.25, color = "grey75") +
  geom_vline(xintercept = 0, linewidth = 0.25, color = "grey75") +
  geom_point(alpha = 0.55, size = 1.1) +
  scale_color_manual(values = c(not_significant_both = "grey75",
    human_only_significant = "#4C78A8", mouse_only_significant = "#F58518",
    shared_concordant = "#2E8B57", shared_discordant = "#C23B22",
    shared_sign_indeterminate = "#9467BD"), drop = FALSE) +
  labs(title = "Human-mouse effects for tested one-to-one orthologs",
    subtitle = "GSE116250 DCM vs NF; GSE101977 combined Day 7/Day 21 TAC vs Sham",
    x = expression(Delta * log[2](RPKM + 1)~"(human)"),
    y = expression(Delta * log[2](RPKM + 1)~"(mouse)"),
    color = "Pair classification") +
  theme_bw(base_size = 11) + theme(legend.position = "bottom")
ggsave(outputs$figure, effect_plot, width = 8.5, height = 6.5, dpi = 300)
writeLines(capture.output(sessionInfo()), outputs$session)

# Read back deliverables and save the complete successful validation audit.
written_paths <- unlist(outputs[c("mapping_audit", "mapping_summary", "mapping_issues",
  "eligible_pairs", "shared", "shared_summary", "figure", "session")])
check("all_expected_outputs_written", all(file.exists(written_paths)) &&
  all(file.info(written_paths)$size > 0), paste("Verified", length(written_paths), "nonempty outputs"))
check("saved_table_row_counts", nrow(fread(outputs$mapping_audit)) == nrow(mapping_audit) &&
  nrow(fread(outputs$eligible_pairs)) == nrow(eligible) &&
  nrow(fread(outputs$shared)) == shared_n, "Saved table row counts match in-memory results")
fwrite(validation, outputs$checks, na = "")
saved_checks <- fread(outputs$checks)
if (nrow(saved_checks) != nrow(validation) || any(!saved_checks$passed)) {
  stop("Saved validation audit did not pass read-back validation")
}

cat("Script 06 completed successfully.\n")
cat("Eligible tested one-to-one pairs:", nrow(eligible), "\n")
cat("Shared significant pairs:", shared_n, "(concordant", concordant_n,
  ", discordant", discordant_n, ", sign-indeterminate", indeterminate_n, ")\n")
cat("Unmatched/ambiguous feature mapping rows:\n")
print(mapping_summary[mapping_status != "mapped_unique"])
cat("Validation checks passed:", sum(validation$passed), "of", nrow(validation), "\n")
cat("Outputs:\n", paste(unlist(outputs), collapse = "\n"), "\n")
