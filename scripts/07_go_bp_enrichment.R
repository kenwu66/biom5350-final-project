#!/usr/bin/env Rscript

# Purpose: exploratory GO Biological Process over-representation analysis
#   using concordant shared DEGs from the current Release 116 comparison.
# Inputs:
#   results/tables/GSE116250_GSE101977_release116_shared_DEGs.csv
#   results/tables/GSE116250_GSE101977_release116_eligible_one2one_tested_pairs.csv
# Outputs:
#   results/tables/GO_BP_identifier_mapping_audit_release116.csv
#   results/tables/GO_BP_unmapped_primary_genes_release116.csv
#   results/tables/GO_BP_unmapped_background_pairs_release116.csv
#   results/tables/GO_BP_enrichment_release116.csv
#   results/tables/GO_BP_annotation_mapping_summary_release116.csv
#   results/tables/GO_BP_analysis_parameters_release116.csv
#   results/tables/GO_BP_input_provenance_release116.csv
#   results/tables/GO_BP_validation_checks_release116.csv
#   results/tables/GO_BP_analysis_summary_release116.csv
#   results/tables/GO_BP_package_versions_release116.csv
#   results/tables/GO_BP_session_info_release116.txt
#   results/figures/GO_BP_dotplot_release116.png
# Main steps: map human Ensembl IDs with org.Hs.eg.db; use concordant shared
#   DEGs as foreground and GO-annotated eligible tested one-to-one pairs as
#   background; run exploratory ORA with BH adjustment and save audits/plot.
#   The mouse comparison combines Day 7 and Day 21 TAC/Sham without a
#   time-point covariate. Archived results are not read.
# Dependencies: R packages AnnotationDbi, org.Hs.eg.db, clusterProfiler,
#   and ggplot2.
# Run from the project root: Rscript scripts/07_go_bp_enrichment.R

suppressPackageStartupMessages({
  library(AnnotationDbi)
  library(org.Hs.eg.db)
  library(clusterProfiler)
  library(ggplot2)
})

# Resolve paths relative to this script so it can be run from any directory.
args <- commandArgs(trailingOnly = FALSE)
script_arg <- sub("^--file=", "", args[grepl("^--file=", args)])
if (length(script_arg) != 1L) stop("Run with Rscript scripts/07_go_bp_enrichment.R")
script_path <- normalizePath(script_arg, winslash = "/", mustWork = TRUE)
project_root <- dirname(dirname(script_path))
table_dir <- file.path(project_root, "results", "tables")
figure_dir <- file.path(project_root, "results", "figures")
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

# Read the current Script 06 concordant-result and tested-pair universe tables.
primary_file <- file.path(table_dir, "GSE116250_GSE101977_release116_shared_DEGs.csv")
universe_file <- file.path(table_dir, "GSE116250_GSE101977_release116_eligible_one2one_tested_pairs.csv")
if (!file.exists(primary_file) || !file.exists(universe_file)) {
  stop("Current Release 116 Script 06 input tables are missing")
}
primary_all <- read.csv(primary_file, stringsAsFactors = FALSE, check.names = FALSE)
universe <- read.csv(universe_file, stringsAsFactors = FALSE, check.names = FALSE)
required_columns <- c("human_ensembl_gene_id", "human_symbol",
                      "mouse_ensembl_gene_id", "mouse_symbol")
if (!all(required_columns %in% names(primary_all)) ||
    !"classification" %in% names(primary_all) ||
    !all(required_columns %in% names(universe))) {
  stop("Script 06 tables do not contain the expected human/mouse identifier columns")
}

# Select concordant shared DEGs and validate counts, stable IDs, and uniqueness.
primary <- primary_all[primary_all$classification == "shared_concordant", , drop = FALSE]
foreground_ids_initial <- unique(as.character(primary$human_ensembl_gene_id))
background_ids_initial <- unique(as.character(universe$human_ensembl_gene_id))
if (nrow(primary) != 504L || length(foreground_ids_initial) != 504L ||
    anyNA(foreground_ids_initial) || any(!nzchar(foreground_ids_initial))) {
  stop("Foreground must contain exactly 504 unique concordant shared DEG pairs")
}
if (nrow(universe) != 10007L || length(background_ids_initial) != 10007L ||
    anyNA(background_ids_initial) || any(!nzchar(background_ids_initial))) {
  stop("Background must contain exactly 10,007 unique eligible ortholog pairs")
}
if (!all(grepl("^ENSG[0-9]{11}$", c(foreground_ids_initial, background_ids_initial))) ||
    anyDuplicated(universe$human_ensembl_gene_id) ||
    anyDuplicated(paste(universe$human_ensembl_gene_id,
                        universe$mouse_ensembl_gene_id, sep = "|"))) {
  stop("Input identifiers or ortholog pair uniqueness validation failed")
}
if (!all(foreground_ids_initial %in% background_ids_initial)) {
  stop("Foreground human IDs are not a subset of the eligible background")
}

# Ensembl IDs are already the required OrgDb key type. Use propagated GO BP
# annotations (GOALL/ONTOLOGYALL), consistent with clusterProfiler::enrichGO.
orgdb_keys <- unique(as.character(AnnotationDbi::keys(org.Hs.eg.db, keytype = "ENSEMBL")))
orgdb_key_mapped <- background_ids_initial %in% orgdb_keys
go_annotation <- suppressMessages(AnnotationDbi::select(
  org.Hs.eg.db,
  keys = background_ids_initial[orgdb_key_mapped],
  columns = c("GOALL", "ONTOLOGYALL"),
  keytype = "ENSEMBL"
))
go_bp_rows <- go_annotation[!is.na(go_annotation$GOALL) &
                              !is.na(go_annotation$ONTOLOGYALL) &
                              go_annotation$ONTOLOGYALL == "BP", , drop = FALSE]
go_bp_rows <- unique(go_bp_rows[, c("ENSEMBL", "GOALL"), drop = FALSE])
bp_annotated_ids <- unique(as.character(go_bp_rows$ENSEMBL))
foreground_ids_effective <- intersect(foreground_ids_initial, bp_annotated_ids)
background_ids_effective <- intersect(background_ids_initial, bp_annotated_ids)
foreground_ids_unmapped <- setdiff(foreground_ids_initial, foreground_ids_effective)
background_ids_unmapped <- setdiff(background_ids_initial, background_ids_effective)

# Audit every background pair, distinguishing an unavailable OrgDb key from
# a recognized Ensembl ID that has no GO BP annotation.
mapping_audit <- universe
mapping_audit$foreground_concordant <- mapping_audit$human_ensembl_gene_id %in% foreground_ids_initial
mapping_audit$orgdb_ensembl_key_found <- mapping_audit$human_ensembl_gene_id %in% orgdb_keys
mapping_audit$has_go_bp_annotation <- mapping_audit$human_ensembl_gene_id %in% bp_annotated_ids
mapping_audit$included_in_effective_ora_universe <- mapping_audit$has_go_bp_annotation
mapping_audit$mapping_status <- ifelse(
  !mapping_audit$orgdb_ensembl_key_found, "not_found_as_orgdb_ensembl_key",
  ifelse(mapping_audit$has_go_bp_annotation, "mapped_with_go_bp_annotation",
         "orgdb_key_found_no_go_bp_annotation")
)
write.csv(mapping_audit,
          file.path(table_dir, "GO_BP_identifier_mapping_audit_release116.csv"),
          row.names = FALSE, na = "")

# Save excluded foreground genes and background pairs with their reason.
primary_unmapped <- primary[primary$human_ensembl_gene_id %in% foreground_ids_unmapped, , drop = FALSE]
background_unmapped <- universe[universe$human_ensembl_gene_id %in% background_ids_unmapped, , drop = FALSE]
primary_unmapped$mapping_status <- ifelse(
  primary_unmapped$human_ensembl_gene_id %in% orgdb_keys,
  "orgdb_key_found_no_go_bp_annotation", "not_found_as_orgdb_ensembl_key"
)
background_unmapped$mapping_status <- ifelse(
  background_unmapped$human_ensembl_gene_id %in% orgdb_keys,
  "orgdb_key_found_no_go_bp_annotation", "not_found_as_orgdb_ensembl_key"
)
write.csv(primary_unmapped,
          file.path(table_dir, "GO_BP_unmapped_primary_genes_release116.csv"),
          row.names = FALSE, na = "")
write.csv(background_unmapped,
          file.path(table_dir, "GO_BP_unmapped_background_pairs_release116.csv"),
          row.names = FALSE, na = "")

# Run the approved hypergeometric ORA with GO BP, human Ensembl IDs, and
# Benjamini-Hochberg adjustment. Permissive cutoffs retain all returned terms.
if (!length(foreground_ids_effective) || !length(background_ids_effective)) {
  stop("No GO BP-annotated foreground/background genes remain")
}
ego <- clusterProfiler::enrichGO(
  gene = foreground_ids_effective,
  universe = background_ids_effective,
  OrgDb = org.Hs.eg.db,
  keyType = "ENSEMBL",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 1,
  qvalueCutoff = 1,
  minGSSize = 1,
  maxGSSize = 5000,
  readable = FALSE
)
enrichment <- as.data.frame(ego)
if (nrow(enrichment) > 0L) {
  enrichment$adjusted_p_value_BH <- enrichment$p.adjust
  enrichment$significant_BH_lt_0_05 <- enrichment$p.adjust < 0.05
  enrichment <- enrichment[, c("ID", "Description", "GeneRatio", "BgRatio", "Count",
                               "pvalue", "adjusted_p_value_BH", "qvalue",
                               "significant_BH_lt_0_05", "geneID"), drop = FALSE]
} else {
  enrichment <- data.frame(ID = character(), Description = character(), GeneRatio = character(),
                           BgRatio = character(), Count = integer(), pvalue = numeric(),
                           adjusted_p_value_BH = numeric(), qvalue = numeric(),
                           significant_BH_lt_0_05 = logical(), geneID = character(),
                           stringsAsFactors = FALSE)
}
enrichment_file <- file.path(table_dir, "GO_BP_enrichment_release116.csv")
write.csv(enrichment, enrichment_file, row.names = FALSE, na = "")

# Count BP terms whose effective-universe size satisfies the approved term bounds.
term_gene <- unique(go_bp_rows[go_bp_rows$ENSEMBL %in% background_ids_effective, , drop = FALSE])
term_gene_counts <- table(term_gene$GOALL)
eligible_bp_term_count <- sum(term_gene_counts >= 1L & term_gene_counts <= 5000L)

# Regenerate a dot plot of up to 20 terms ordered by BH-adjusted p-value.
plot_file <- file.path(figure_dir, "GO_BP_dotplot_release116.png")
if (nrow(enrichment) > 0L) {
  plot_data <- enrichment[order(enrichment$adjusted_p_value_BH,
                                enrichment$pvalue, enrichment$ID), , drop = FALSE]
  plot_data <- head(plot_data, 20L)
  ratio_parts <- strsplit(as.character(plot_data$GeneRatio), "/", fixed = TRUE)
  plot_data$GeneRatio_numeric <- vapply(ratio_parts, function(x) {
    as.numeric(x[1]) / as.numeric(x[2])
  }, numeric(1))
  plot_data$Description <- factor(plot_data$Description, levels = rev(plot_data$Description))
  dotplot <- ggplot(plot_data, aes(x = GeneRatio_numeric, y = Description)) +
    geom_point(aes(size = Count, color = adjusted_p_value_BH), alpha = 0.9) +
    scale_color_viridis_c(option = "C", direction = -1, name = "BH-adjusted p-value") +
    scale_size_continuous(name = "Concordant genes") +
    labs(title = "GO Biological Process enrichment",
         subtitle = paste0("Release 116; combined Day 7/Day 21 TAC vs Sham; ",
                           length(foreground_ids_initial), " input genes, ",
                           length(foreground_ids_effective), " with GO BP annotation"),
         x = "Gene ratio (foreground / GO BP term genes)", y = NULL) +
    theme_bw(base_size = 10) +
    theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank())
  ggsave(plot_file, dotplot, width = 10,
         height = max(6, 0.32 * nrow(plot_data) + 2), dpi = 240)
} else {
  empty_plot <- ggplot() +
    annotate("text", x = 0, y = 0, label = "No GO BP terms were returned for testing") +
    labs(title = "GO Biological Process enrichment") +
    xlim(-1, 1) + ylim(-1, 1) + theme_void()
  ggsave(plot_file, empty_plot, width = 8, height = 4, dpi = 240)
}

# Summarize ID key recognition separately from BP annotation coverage.
mapping_summary <- data.frame(
  gene_set = c("concordant_shared_DEG_foreground", "eligible_tested_ortholog_background"),
  initial_unique_human_ensembl_ids = c(length(foreground_ids_initial), length(background_ids_initial)),
  found_as_orgdb_ensembl_key = c(sum(foreground_ids_initial %in% orgdb_keys),
                                 sum(background_ids_initial %in% orgdb_keys)),
  missing_orgdb_ensembl_key = c(sum(!foreground_ids_initial %in% orgdb_keys),
                                sum(!background_ids_initial %in% orgdb_keys)),
  with_go_bp_annotation = c(length(foreground_ids_effective), length(background_ids_effective)),
  without_go_bp_annotation = c(length(foreground_ids_unmapped), length(background_ids_unmapped)),
  effective_unique_ids_submitted_to_ora = c(length(foreground_ids_effective),
                                            length(background_ids_effective)),
  stringsAsFactors = FALSE
)
write.csv(mapping_summary,
          file.path(table_dir, "GO_BP_annotation_mapping_summary_release116.csv"),
          row.names = FALSE)

# Save approved methods and record that the mouse result pools both time points.
analysis_parameters <- data.frame(
  parameter = c("foreground", "background universe", "initial foreground size",
                "effective foreground size", "initial background size", "effective background size",
                "identifier type", "annotation source", "ontology", "test",
                "multiple-testing method", "significance threshold", "package pvalueCutoff",
                "package qvalueCutoff", "minimum term size", "maximum term size",
                "Ensembl Compara release", "mouse comparison", "time-point handling"),
  value = c("shared_concordant classification from Script 06",
            "eligible tested one-to-one pairs from Script 06",
            length(foreground_ids_initial), length(foreground_ids_effective),
            length(background_ids_initial), length(background_ids_effective),
            "human Ensembl gene IDs (ENSEMBL)", "org.Hs.eg.db", "GO Biological Process",
            "hypergeometric over-representation analysis", "Benjamini-Hochberg",
            "adjusted p-value < 0.05", "1 (retain complete returned table)",
            "1 (retain complete returned table)", "1", "5000", "116",
            "GSE101977 combined Day 7 and Day 21 TAC vs combined Sham; group-only limma model",
            "combined-time-point estimate; no time-point covariate"),
  stringsAsFactors = FALSE
)
write.csv(analysis_parameters,
          file.path(table_dir, "GO_BP_analysis_parameters_release116.csv"),
          row.names = FALSE)

# Record SHA-256 checksums of the two active Script 06 input tables.
sha256_file <- function(path) {
  result <- system2("sha256sum", args = path, stdout = TRUE, stderr = TRUE)
  status <- attr(result, "status")
  if (!is.null(status) && status != 0L) stop("sha256sum failed for: ", path)
  sub("[[:space:]].*$", "", result[1])
}
input_provenance <- data.frame(
  input_file = c(primary_file, universe_file),
  sha256 = c(sha256_file(primary_file), sha256_file(universe_file)),
  analysis_date = as.character(Sys.Date()),
  stringsAsFactors = FALSE
)
write.csv(input_provenance,
          file.path(table_dir, "GO_BP_input_provenance_release116.csv"),
          row.names = FALSE)

# Independently check term ratios, gene membership, and BH adjustment.
parse_ratio <- function(x) lapply(strsplit(as.character(x), "/", fixed = TRUE), as.numeric)
ratio_checks <- if (nrow(enrichment) > 0L) {
  gr <- parse_ratio(enrichment$GeneRatio)
  br <- parse_ratio(enrichment$BgRatio)
  all(vapply(seq_along(gr), function(i) {
    length(gr[[i]]) == 2L && gr[[i]][1] == enrichment$Count[i] &&
      gr[[i]][2] == length(foreground_ids_effective) &&
      length(br[[i]]) == 2L && br[[i]][2] == length(background_ids_effective)
  }, logical(1)))
} else TRUE
geneid_checks <- if (nrow(enrichment) > 0L) {
  vapply(seq_len(nrow(enrichment)), function(i) {
    ids <- strsplit(as.character(enrichment$geneID[i]), "/", fixed = TRUE)[[1]]
    length(ids) == enrichment$Count[i] && all(ids %in% foreground_ids_effective)
  }, logical(1))
} else logical()
bh_matches <- if (nrow(enrichment) > 0L) {
  isTRUE(all.equal(as.numeric(enrichment$adjusted_p_value_BH),
                   as.numeric(p.adjust(enrichment$pvalue, method = "BH")),
                   tolerance = 1e-12, check.attributes = FALSE))
} else TRUE
hypergeometric_matches <- if (nrow(enrichment) > 0L) {
  br <- parse_ratio(enrichment$BgRatio)
  independent_p <- vapply(seq_len(nrow(enrichment)), function(i) {
    observed <- as.numeric(enrichment$Count[i])
    term_background <- as.numeric(br[[i]][1])
    total_background <- as.numeric(br[[i]][2])
    stats::phyper(observed - 1, term_background,
                  total_background - term_background,
                  length(foreground_ids_effective), lower.tail = FALSE)
  }, numeric(1))
  isTRUE(all.equal(as.numeric(enrichment$pvalue), independent_p,
                   tolerance = 1e-12, check.attributes = FALSE))
} else TRUE
bp_term_ids <- unique(as.character(go_bp_rows$GOALL))
checks <- data.frame(
  check = c("foreground has 504 unique concordant pairs",
            "background has 10,007 unique eligible ortholog pairs",
            "input human Ensembl IDs use stable ENSG format",
            "human-mouse background pairs are unique",
            "foreground is a subset of the background",
            "OrgDb key mapping losses reconcile to input sets",
            "mapped plus unmapped foreground reconciles",
            "mapped plus unmapped background reconciles",
            "effective foreground/background identifiers are unique",
            "effective foreground is a subset of effective background",
            "all returned terms are GO BP terms",
            "returned term gene IDs belong to effective foreground",
            "term counts and GeneRatio/BgRatio denominators are consistent",
            "hypergeometric p-values match independent phyper calculation",
            "BH values match independent p.adjust calculation",
            "all returned BH-adjusted p-values are within [0,1]",
            "complete enrichment table was saved",
            "mapping audits, summaries, parameters, and input provenance were saved",
            "dot plot was generated"),
  passed = c(nrow(primary) == 504L && length(foreground_ids_initial) == 504L,
             nrow(universe) == 10007L && length(background_ids_initial) == 10007L,
             all(grepl("^ENSG[0-9]{11}$", c(foreground_ids_initial, background_ids_initial))),
             !anyDuplicated(paste(universe$human_ensembl_gene_id,
                                  universe$mouse_ensembl_gene_id, sep = "|")),
             all(foreground_ids_initial %in% background_ids_initial),
             sum(foreground_ids_initial %in% orgdb_keys) +
               sum(!foreground_ids_initial %in% orgdb_keys) == length(foreground_ids_initial) &&
               sum(background_ids_initial %in% orgdb_keys) +
               sum(!background_ids_initial %in% orgdb_keys) == length(background_ids_initial),
             length(foreground_ids_effective) + length(foreground_ids_unmapped) ==
               length(foreground_ids_initial),
             length(background_ids_effective) + length(background_ids_unmapped) ==
               length(background_ids_initial),
             !anyDuplicated(foreground_ids_effective) && !anyDuplicated(background_ids_effective),
             all(foreground_ids_effective %in% background_ids_effective),
             nrow(enrichment) == 0L || all(enrichment$ID %in% bp_term_ids),
             nrow(enrichment) == 0L || all(geneid_checks),
             ratio_checks,
             hypergeometric_matches,
             bh_matches,
             nrow(enrichment) == 0L ||
               all(is.finite(enrichment$adjusted_p_value_BH) &
                     enrichment$adjusted_p_value_BH >= 0 & enrichment$adjusted_p_value_BH <= 1),
             file.exists(enrichment_file) &&
               nrow(read.csv(enrichment_file, stringsAsFactors = FALSE, check.names = FALSE)) ==
                 nrow(enrichment),
             all(file.exists(file.path(table_dir, c(
               "GO_BP_identifier_mapping_audit_release116.csv",
               "GO_BP_unmapped_primary_genes_release116.csv",
               "GO_BP_unmapped_background_pairs_release116.csv",
               "GO_BP_annotation_mapping_summary_release116.csv",
               "GO_BP_analysis_parameters_release116.csv",
               "GO_BP_input_provenance_release116.csv")))),
             file.exists(plot_file) && file.info(plot_file)$size > 0),
  stringsAsFactors = FALSE
)
write.csv(checks, file.path(table_dir, "GO_BP_validation_checks_release116.csv"),
          row.names = FALSE)
if (any(!checks$passed)) stop("A GO BP enrichment validation check failed")

# Save counts, including eligible term sizes and terms returned by enrichGO.
analysis_summary <- data.frame(
  metric = c("initial_foreground_unique_genes", "effective_foreground_genes_with_GO_BP",
             "foreground_lost_no_OrgDb_key", "foreground_lost_no_GO_BP_annotation",
             "initial_background_unique_genes", "effective_background_genes_with_GO_BP",
             "background_lost_no_OrgDb_key", "background_lost_no_GO_BP_annotation",
             "GO_BP_terms_eligible_by_universe_and_size", "GO_BP_terms_returned_and_tested",
             "GO_BP_terms_significant_BH_lt_0.05"),
  value = c(length(foreground_ids_initial), length(foreground_ids_effective),
            sum(!foreground_ids_initial %in% orgdb_keys),
            sum(foreground_ids_initial %in% orgdb_keys) - length(foreground_ids_effective),
            length(background_ids_initial), length(background_ids_effective),
            sum(!background_ids_initial %in% orgdb_keys),
            sum(background_ids_initial %in% orgdb_keys) - length(background_ids_effective),
            eligible_bp_term_count, nrow(enrichment),
            sum(enrichment$significant_BH_lt_0_05, na.rm = TRUE)),
  stringsAsFactors = FALSE
)
write.csv(analysis_summary,
          file.path(table_dir, "GO_BP_analysis_summary_release116.csv"),
          row.names = FALSE)

# Capture package versions and full R session details.
version_packages <- c("AnnotationDbi", "org.Hs.eg.db", "clusterProfiler", "ggplot2")
package_versions <- data.frame(
  package = c("R", version_packages),
  version = c(as.character(getRversion()),
              vapply(version_packages, function(pkg) as.character(packageVersion(pkg)), character(1))),
  stringsAsFactors = FALSE
)
write.csv(package_versions,
          file.path(table_dir, "GO_BP_package_versions_release116.csv"),
          row.names = FALSE)
capture.output(sessionInfo(),
               file = file.path(table_dir, "GO_BP_session_info_release116.txt"))

message("GO BP ORA complete: foreground ", length(foreground_ids_initial), " initial / ",
        length(foreground_ids_effective), " effective; background ",
        length(background_ids_initial), " initial / ", length(background_ids_effective),
        " effective; ", nrow(enrichment), " returned/tested terms; ",
        sum(enrichment$significant_BH_lt_0_05, na.rm = TRUE),
        " significant at BH < 0.05; validation checks passed: ",
        sum(checks$passed), "/", nrow(checks), ".")
