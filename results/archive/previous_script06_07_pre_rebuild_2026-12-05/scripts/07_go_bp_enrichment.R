#!/usr/bin/env Rscript

# Purpose: run exploratory GO Biological Process ORA on concordant shared DEGs.
# Inputs: results/tables/shared_DEGs_direction_concordant_combined_day7_day21.csv;
#   results/tables/human_mouse_one_to_one_ortholog_tested_pairs_combined_day7_day21.csv.
# Outputs (results/tables/): GO_BP_unmapped_primary_genes_combined_day7_day21.csv;
#   GO_BP_unmapped_background_pairs_combined_day7_day21.csv;
#   GO_BP_enrichment_combined_day7_day21.csv;
#   GO_BP_annotation_mapping_summary_combined_day7_day21.csv;
#   GO_BP_analysis_parameters_combined_day7_day21.csv;
#   GO_BP_validation_checks_combined_day7_day21.csv;
#   GO_BP_package_versions_combined_day7_day21.csv;
#   GO_BP_session_info_combined_day7_day21.txt;
#   results/figures/GO_BP_dotplot_combined_day7_day21.png.
# Main steps: use human Ensembl IDs and the 9,995 eligible ortholog-pair universe,
#   audit genes without BP annotations, run BH-adjusted GO BP ORA, and plot top terms.

suppressPackageStartupMessages({
  library(AnnotationDbi)
  library(org.Hs.eg.db)
  library(clusterProfiler)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = FALSE)
script_arg <- sub("^--file=", "", args[grepl("^--file=", args)])
if (length(script_arg) != 1L) stop("Run with Rscript scripts/07_go_bp_enrichment.R")
project_root <- normalizePath(file.path(dirname(script_arg), ".."), mustWork = TRUE)
table_dir <- file.path(project_root, "results", "tables")
figure_dir <- file.path(project_root, "results", "figures")
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

# Read only the reviewed active combined-time-point pair outputs. Human
# Ensembl IDs are used as the ORA identifiers and symbols remain display data.
primary_file <- file.path(table_dir, "shared_DEGs_direction_concordant_combined_day7_day21.csv")
universe_file <- file.path(table_dir, "human_mouse_one_to_one_ortholog_tested_pairs_combined_day7_day21.csv")
if (!file.exists(primary_file) || !file.exists(universe_file)) {
  stop("Required saved combined Day 7/Day 21 ortholog result tables are missing")
}
primary <- read.csv(primary_file, stringsAsFactors = FALSE, check.names = FALSE)
universe <- read.csv(universe_file, stringsAsFactors = FALSE, check.names = FALSE)
required_pair_columns <- c("human_ensembl_gene_id", "human_symbol", "shared_deg_class")
if (!all(required_pair_columns %in% names(primary)) ||
    !all(required_pair_columns %in% names(universe))) {
  stop("A pair table is missing required human Ensembl ID or classification columns")
}

# Validate approved set sizes, membership, uniqueness, identifier format, and
# class labels before sending IDs to the GO annotation package.
primary_ids <- unique(as.character(primary$human_ensembl_gene_id))
universe_ids <- unique(as.character(universe$human_ensembl_gene_id))
if (nrow(primary) != 503L || length(primary_ids) != 503L ||
    anyNA(primary_ids) || any(!nzchar(primary_ids)) ||
    any(primary$shared_deg_class != "primary_shared_direction_concordant")) {
  stop("Primary input must be exactly 503 unique concordant shared DEG pairs")
}
if (nrow(universe) != 9995L || length(universe_ids) != 9995L ||
    anyNA(universe_ids) || any(!nzchar(universe_ids)) ||
    anyDuplicated(universe$human_ensembl_gene_id)) {
  stop("Background input must be exactly 9,995 unique eligible ortholog pairs")
}
if (!all(grepl("^ENSG[0-9]{11}$", c(primary_ids, universe_ids)))) {
  stop("ORA inputs contain human IDs that are not stable Ensembl gene IDs")
}
if (!all(primary_ids %in% universe_ids)) stop("Primary genes are not a subset of the background universe")

# Resolve GO annotations to the human Ensembl key type and identify every
# input/background gene with at least one Biological Process annotation.
# Genes without a BP annotation are retained in explicit audit tables; the
# enrichment package accounts for annotation availability when testing terms.
go_map <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = universe_ids,
  columns = c("GO", "ONTOLOGY"),
  keytype = "ENSEMBL"
)
go_map <- unique(go_map[!is.na(go_map$GO) & go_map$ONTOLOGY == "BP", , drop = FALSE])
bp_annotated_ids <- unique(as.character(go_map$ENSEMBL))
primary_annotated_ids <- intersect(primary_ids, bp_annotated_ids)
universe_annotated_ids <- intersect(universe_ids, bp_annotated_ids)
primary_unmapped_ids <- setdiff(primary_ids, primary_annotated_ids)
universe_unmapped_ids <- setdiff(universe_ids, universe_annotated_ids)

primary_unmapped <- primary[match(primary_unmapped_ids, primary$human_ensembl_gene_id),
                            c("human_ensembl_gene_id", "human_symbol"), drop = FALSE]
universe_unmapped <- universe[match(universe_unmapped_ids, universe$human_ensembl_gene_id),
                              c("human_ensembl_gene_id", "human_symbol", "mouse_ensembl_gene_id",
                                "mouse_symbol"), drop = FALSE]
write.csv(primary_unmapped,
          file.path(table_dir, "GO_BP_unmapped_primary_genes_combined_day7_day21.csv"),
          row.names = FALSE, na = "")
write.csv(universe_unmapped,
          file.path(table_dir, "GO_BP_unmapped_background_pairs_combined_day7_day21.csv"),
          row.names = FALSE, na = "")

# Run one GO Biological Process ORA using all 9,995 eligible tested human
# ortholog IDs as the supplied universe. BH is used across tested GO BP terms;
# permissive package cutoffs preserve the complete returned results table.
ego <- clusterProfiler::enrichGO(
  gene = primary_ids,
  universe = universe_ids,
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
if (nrow(enrichment)) {
  enrichment$adjusted_p_value_BH <- enrichment$p.adjust
  enrichment$significant_BH_lt_0_05 <- enrichment$p.adjust < 0.05
  enrichment <- enrichment[, c("ID", "Description", "GeneRatio", "BgRatio", "Count",
                               "pvalue", "adjusted_p_value_BH", "qvalue",
                               "significant_BH_lt_0_05", "geneID"), drop = FALSE]
}
write.csv(enrichment,
          file.path(table_dir, "GO_BP_enrichment_combined_day7_day21.csv"),
          row.names = FALSE, na = "")

# Save a focused dot plot of the 20 GO BP terms with the smallest BH-adjusted
# p-values (or fewer when fewer terms are returned). A zero-result fallback
# figure makes the absence of tested terms explicit without fabricating data.
plot_file <- file.path(figure_dir, "GO_BP_dotplot_combined_day7_day21.png")
if (nrow(enrichment)) {
  plot_data <- enrichment[order(enrichment$adjusted_p_value_BH,
                                enrichment$pvalue, enrichment$ID), , drop = FALSE]
  plot_data <- head(plot_data, 20L)
  ratio_parts <- strsplit(as.character(plot_data$GeneRatio), "/", fixed = TRUE)
  plot_data$GeneRatio_numeric <- vapply(ratio_parts, function(x) as.numeric(x[1]) / as.numeric(x[2]), numeric(1))
  plot_data$Description <- factor(plot_data$Description, levels = rev(plot_data$Description))
  dotplot <- ggplot(plot_data, aes(x = GeneRatio_numeric, y = Description)) +
    geom_point(aes(size = Count, color = adjusted_p_value_BH), alpha = 0.9) +
    scale_color_viridis_c(option = "C", direction = -1, name = "BH-adjusted p-value") +
    scale_size_continuous(name = "Primary genes") +
    labs(title = "GO Biological Process enrichment",
         subtitle = "Top 20 terms by BH-adjusted p-value; 503 concordant shared DEGs",
         x = "Gene ratio (primary genes / tested term genes)", y = NULL) +
    theme_bw(base_size = 10) +
    theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank())
  ggsave(plot_file, dotplot, width = 10, height = max(6, 0.32 * nrow(plot_data) + 2), dpi = 240)
} else {
  empty_plot <- ggplot() +
    annotate("text", x = 0, y = 0, label = "No GO BP terms were returned for testing") +
    labs(title = "GO Biological Process enrichment") +
    xlim(-1, 1) + ylim(-1, 1) + theme_void()
  ggsave(plot_file, empty_plot, width = 8, height = 4, dpi = 240)
}

# Record analysis inputs, GO annotation coverage, parameters, versions, and
# validation checks so that the result can be reproduced and reviewed.
annotation_summary <- data.frame(
  set = c("primary_concordant_shared_DEGs", "eligible_tested_one_to_one_background"),
  input_gene_count = c(length(primary_ids), length(universe_ids)),
  genes_with_GO_BP_annotation = c(length(primary_annotated_ids), length(universe_annotated_ids)),
  genes_without_GO_BP_annotation = c(length(primary_unmapped_ids), length(universe_unmapped_ids)),
  identifiers_submitted_to_ORA = c(length(primary_ids), length(universe_ids)),
  stringsAsFactors = FALSE
)
write.csv(annotation_summary,
          file.path(table_dir, "GO_BP_annotation_mapping_summary_combined_day7_day21.csv"),
          row.names = FALSE)

analysis_parameters <- data.frame(
  parameter = c("primary gene set", "background universe", "identifier type", "annotation source",
                "ontology", "test", "multiple-testing method", "significance threshold",
                "package pvalueCutoff", "package qvalueCutoff", "minimum term size",
                "maximum term size", "Ensembl Compara release", "mouse comparison"),
  value = c("503 concordant shared DEGs", "9,995 eligible tested one-to-one ortholog pairs",
            "human Ensembl gene IDs", "org.Hs.eg.db", "GO Biological Process", "over-representation analysis",
            "Benjamini-Hochberg", "adjusted p-value < 0.05", "1 (retain complete result table)",
            "1 (retain complete result table)", "1", "5000", "116", "combined Day 7 and Day 21 TAC vs Sham; group-only"),
  stringsAsFactors = FALSE
)
write.csv(analysis_parameters,
          file.path(table_dir, "GO_BP_analysis_parameters_combined_day7_day21.csv"),
          row.names = FALSE)

checks <- data.frame(
  check = c("primary input contains 503 unique concordant human Ensembl IDs",
            "background contains 9,995 unique eligible tested pairs",
            "all primary IDs are included in the background universe",
            "input IDs use stable human Ensembl gene ID format",
            "GO BP annotation mappings are within the declared background",
            "mapped plus unmapped primary genes reconcile to 503",
            "mapped plus unmapped background genes reconcile to 9,995",
            "complete enrichment table saved without significance filtering",
            "all returned enrichment terms are GO BP and have BH-adjusted p-values",
            "dot plot file was generated"),
  passed = c(nrow(primary) == 503L && length(primary_ids) == 503L &&
               all(primary$shared_deg_class == "primary_shared_direction_concordant"),
             nrow(universe) == 9995L && length(universe_ids) == 9995L,
             all(primary_ids %in% universe_ids),
             all(grepl("^ENSG[0-9]{11}$", c(primary_ids, universe_ids))),
             all(bp_annotated_ids %in% universe_ids),
             length(primary_annotated_ids) + length(primary_unmapped_ids) == 503L,
             length(universe_annotated_ids) + length(universe_unmapped_ids) == 9995L,
             file.exists(file.path(table_dir, "GO_BP_enrichment_combined_day7_day21.csv")) &&
               nrow(read.csv(file.path(table_dir, "GO_BP_enrichment_combined_day7_day21.csv"),
                             stringsAsFactors = FALSE, check.names = FALSE)) == nrow(enrichment),
             !nrow(enrichment) || (all(grepl("^GO:", enrichment$ID)) &&
               all(is.finite(enrichment$adjusted_p_value_BH)) &&
               all(enrichment$adjusted_p_value_BH >= 0 & enrichment$adjusted_p_value_BH <= 1)),
             file.exists(plot_file) && file.info(plot_file)$size > 0),
  stringsAsFactors = FALSE
)
if (any(!checks$passed)) stop("A GO BP enrichment validation check failed")
write.csv(checks, file.path(table_dir, "GO_BP_validation_checks_combined_day7_day21.csv"), row.names = FALSE)

package_versions <- data.frame(
  package = c("R", "AnnotationDbi", "org.Hs.eg.db", "clusterProfiler", "ggplot2"),
  version = c(as.character(getRversion()), as.character(packageVersion("AnnotationDbi")),
              as.character(packageVersion("org.Hs.eg.db")), as.character(packageVersion("clusterProfiler")),
              as.character(packageVersion("ggplot2"))),
  stringsAsFactors = FALSE
)
write.csv(package_versions,
          file.path(table_dir, "GO_BP_package_versions_combined_day7_day21.csv"),
          row.names = FALSE)
capture.output(sessionInfo(), file = file.path(table_dir, "GO_BP_session_info_combined_day7_day21.txt"))

message("GO BP ORA complete: ", length(primary_annotated_ids), "/", length(primary_ids),
        " primary genes have BP annotations; ", sum(enrichment$significant_BH_lt_0_05),
        " terms meet BH-adjusted p < 0.05.")
