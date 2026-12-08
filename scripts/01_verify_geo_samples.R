# Purpose: reconcile GEO sample metadata, accessions, matrix columns, and groups.
# Inputs: data/raw/GSE116250_family.soft.gz; data/raw/GSE101977_family.soft.gz;
#   data/raw/GSE116250_rpkm.txt.gz; data/raw/GSE101977_RNA-seq_RPKM.txt.gz.
# Output: results/tables/sample_manifest.csv.
# Main steps: read SOFT metadata, match sample titles to matrix columns, classify
#   human DCM/NF/ICM and mouse Day 7/Day 21 TAC/Sham, and verify replicate counts.
#   Run from the project root: Rscript scripts/01_verify_geo_samples.R

project_root <- normalizePath(".")
raw_dir <- file.path(project_root, "data", "raw")
table_dir <- file.path(project_root, "results", "tables")
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

read_soft_samples <- function(path, dataset) {
  con <- gzfile(path, open = "rt")
  lines <- readLines(con, warn = FALSE)
  close(con)
  starts <- grep("^\\^SAMPLE = ", lines)
  if (!length(starts)) stop("No ^SAMPLE blocks found in ", path)
  ends <- c(starts[-1L] - 1L, length(lines))
  records <- lapply(seq_along(starts), function(i) {
    block <- lines[starts[[i]]:ends[[i]]]
    values <- function(key) sub(paste0("^!Sample_", key, " = "), "", grep(
      paste0("^!Sample_", key, " = "), block, value = TRUE
    ))
    title <- values("title")
    accession <- values("geo_accession")
    source <- values("source_name_ch1")
    characteristics <- values("characteristics_ch1")
    if (length(title) != 1L || length(accession) != 1L) stop("Missing/nonunique title or GSM in ", path)
    char_value <- function(key) {
      hit <- characteristics[grepl(paste0("^", key, "\\s*:"), characteristics, ignore.case = TRUE)]
      if (!length(hit)) return(NA_character_)
      trimws(sub("^[^:]+:", "", hit[[1]]))
    }
    if (dataset == "GSE116250") {
      disease <- char_value("disease")
      condition <- if (identical(tolower(disease), "non-failing")) "NF" else
        if (grepl("dilated cardiomyopathy", disease, ignore.case = TRUE)) "DCM" else
          if (grepl("ischemic cardiomyopathy", disease, ignore.case = TRUE)) "ICM" else NA_character_
      day <- NA_character_
      role <- if (condition == "DCM") "Experiment" else if (condition == "NF") "Control" else "Excluded"
      include <- if (condition %in% c("DCM", "NF")) "yes" else "no"
      exclusion <- if (condition == "ICM") "ICM excluded per scope" else ""
      tissue <- source
    } else {
      condition <- if (grepl("\\btac\\b", source, ignore.case = TRUE)) "TAC" else
        if (grepl("\\bsham\\b", source, ignore.case = TRUE)) "Sham" else NA_character_
      day_match <- regmatches(tolower(source), regexpr("day\\s*[0-9]+", tolower(source)))
      day <- if (length(day_match) && nzchar(day_match)) gsub("[^0-9]", "", day_match) else NA_character_
      if (is.na(condition) || is.na(day)) stop("Could not infer mouse condition/day from GEO source: ", source)
      # The active mouse comparison pools the approved Day 7 and Day 21
      # samples within TAC and Sham; other time points remain excluded.
      in_scope <- day %in% c("7", "21")
      role <- if (!in_scope) "Excluded" else if (condition == "TAC") "Experiment" else "Control"
      include <- if (in_scope) "yes" else "no"
      exclusion <- if (in_scope) "" else "Day outside combined Day 7/Day 21 scope"
      disease <- NA_character_
      tissue <- source
    }
    data.frame(dataset = dataset, GEO_accession = accession, matrix_column = title,
               sample_title = title, condition = condition, day = day,
               analysis_role = role, include_in_planned_comparison = include,
               exclusion_reason = exclusion, tissue_or_source = tissue,
               disease_characteristic = disease, age = char_value("age"),
               sex = char_value("sex"), stringsAsFactors = FALSE)
  })
  do.call(rbind, records)
}

human_md <- read_soft_samples(file.path(raw_dir, "GSE116250_family.soft.gz"), "GSE116250")
mouse_md <- read_soft_samples(file.path(raw_dir, "GSE101977_family.soft.gz"), "GSE101977")

matrix_columns <- function(path, feature_column_count) {
  header <- names(read.delim(gzfile(path), nrows = 0L, check.names = FALSE,
                             stringsAsFactors = FALSE))
  header[-seq_len(feature_column_count)]
}
human_cols <- matrix_columns(file.path(raw_dir, "GSE116250_rpkm.txt.gz"), 2L)
mouse_cols <- matrix_columns(file.path(raw_dir, "GSE101977_RNA-seq_RPKM.txt.gz"), 1L)
if (!setequal(human_md$matrix_column, human_cols)) stop("Human SOFT titles and matrix columns do not reconcile exactly")
if (!setequal(mouse_md$matrix_column, mouse_cols)) stop("Mouse SOFT titles and matrix columns do not reconcile exactly")
if (anyDuplicated(c(human_md$GEO_accession, mouse_md$GEO_accession))) stop("GEO accessions are not unique")

# Put each sample's metadata in the same order as its expression-matrix columns.
human_md <- human_md[match(human_cols, human_md$matrix_column), , drop = FALSE]
mouse_md <- mouse_md[match(mouse_cols, mouse_md$matrix_column), , drop = FALSE]
manifest <- rbind(human_md, mouse_md)
stopifnot(sum(manifest$dataset == "GSE116250" & manifest$condition == "DCM") == 37L,
          sum(manifest$dataset == "GSE116250" & manifest$condition == "NF") == 14L,
          sum(manifest$dataset == "GSE116250" & manifest$condition == "ICM") == 13L,
          sum(manifest$dataset == "GSE101977" & manifest$day == "7" & manifest$condition == "TAC" &
                manifest$include_in_planned_comparison == "yes") == 3L,
          sum(manifest$dataset == "GSE101977" & manifest$day == "7" & manifest$condition == "Sham" &
                manifest$include_in_planned_comparison == "yes") == 3L,
          sum(manifest$dataset == "GSE101977" & manifest$day == "21" & manifest$condition == "TAC" &
                manifest$include_in_planned_comparison == "yes") == 3L,
          sum(manifest$dataset == "GSE101977" & manifest$day == "21" & manifest$condition == "Sham" &
                manifest$include_in_planned_comparison == "yes") == 3L,
          sum(manifest$dataset == "GSE101977" & manifest$include_in_planned_comparison == "yes") == 12L)
write.csv(manifest, file.path(table_dir, "sample_manifest.csv"), row.names = FALSE, na = "")
cat("Sample metadata verified: human 37 DCM, 14 NF, 13 ICM; mouse Day 7 and Day 21 each have 3 TAC and 3 Sham replicates (6 per combined group).\n")
