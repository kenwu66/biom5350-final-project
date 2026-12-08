# Purpose: retrieve and validate the Ensembl Compara Release 116 human–mouse
#   orthology reference independently of prior local analysis outputs.
# Inputs: no project files; public BioMart registry, human dataset attributes,
#   human–mouse homology query, and mouse gene catalog from
#   https://jun2026.archive.ensembl.org/biomart/martservice.
# Outputs:
#   results/tables/ensembl_compara_release116_human_mouse_records.csv
#   results/tables/ensembl_compara_source_provenance.csv
# Main steps: verify the release-116 registry and requested fields; retrieve
#   human homology and mouse catalog TSVs; record exact URLs, response sizes,
#   and local SHA-256 fingerprints; preserve official orthology categories,
#   deduplicate exact records only, add unmatched genes, and validate IDs,
#   one-to-one cardinality, completeness, and written files.
# Dependencies: R packages data.table and digest; network access to Ensembl.
# Run from the project root: Rscript scripts/ensembl_release116_reference.R
#   (an optional first argument supplies the project root). Sourcing this file
#   defines the retrieval function without running it.

retrieve_ensembl_release116_reference <- function(project_root = ".") {
  required_packages <- c("data.table", "digest")
  missing_packages <- required_packages[!vapply(required_packages, requireNamespace,
                                                logical(1), quietly = TRUE)]
  if (length(missing_packages)) {
    stop("Install required R packages first: ", paste(missing_packages, collapse = ", "))
  }

  base_url <- "https://jun2026.archive.ensembl.org/biomart/martservice"
  release <- "116"
  retrieved_utc <- format(Sys.time(), tz = "UTC", usetz = TRUE)
  project_root <- normalizePath(project_root, mustWork = TRUE)
  table_dir <- file.path(project_root, "results", "tables")
  dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

  # Keep every HTTP response in a temporary directory; the outputs remain fully
  # reproducible from this code and the fixed public archive endpoint.
  work_dir <- tempfile("ensembl116-biomart-")
  dir.create(work_dir)
  on.exit(unlink(work_dir, recursive = TRUE), add = TRUE)
  sources <- list()

  # Download bytes, require a nonempty successful response, and hash the exact
  # response bytes before parsing. BioMart query responses do not have official
  # sidecar checksums, so SHA-256 is recorded as a local integrity fingerprint.
  fetch <- function(filename, url) {
    destination <- file.path(work_dir, filename)
    status <- utils::download.file(url, destination, mode = "wb", quiet = TRUE,
                                   method = "libcurl")
    if (!identical(status, 0L) || !file.exists(destination) ||
        is.na(file.info(destination)$size) || file.info(destination)$size == 0) {
      stop("Could not retrieve a nonempty source response: ", filename)
    }
    bytes <- as.numeric(file.info(destination)$size)
    sha <- digest::digest(file = destination, algo = "sha256", serialize = FALSE)
    sources[[length(sources) + 1L]] <<- list(
      filename = filename, url = url, path = destination, bytes = bytes, sha256 = sha
    )
    destination
  }

  # Verify the archive identity using its own registry before requesting data.
  registry_url <- paste0(base_url, "?type=registry")
  registry_path <- fetch("ensembl_biomart_registry.xml", registry_url)
  registry_text <- paste(readLines(registry_path, warn = FALSE, encoding = "UTF-8"),
                         collapse = "\n")
  if (!grepl('database="ensembl_mart_116"', registry_text, fixed = TRUE) ||
      !grepl("Ensembl Genes 116", registry_text, fixed = TRUE) ||
      !grepl("jun2026.archive.ensembl.org", registry_text, fixed = TRUE)) {
    stop("BioMart registry did not verify the requested Ensembl Release 116 archive")
  }

  # Confirm that every requested field exists in the Release 116 human dataset.
  attributes_url <- paste0(base_url, "?type=attributes&dataset=hsapiens_gene_ensembl")
  attributes_path <- fetch("hsapiens_gene_ensembl_attributes.tsv", attributes_url)
  attributes_text <- paste(readLines(attributes_path, warn = FALSE, encoding = "UTF-8"),
                           collapse = "\n")
  required_attributes <- c(
    "ensembl_gene_id", "external_gene_name",
    "mmusculus_homolog_ensembl_gene",
    "mmusculus_homolog_associated_gene_name",
    "mmusculus_homolog_orthology_type"
  )
  if (!all(vapply(required_attributes, grepl, logical(1), x = attributes_text,
                  fixed = TRUE))) {
    stop("One or more required human-mouse attributes are absent from Release 116")
  }

  # Build direct BioMart TSV queries. The homology query also returns human
  # genes with blank mouse fields, allowing explicit human unmatched records.
  make_query <- function(dataset, attributes) {
    attr_xml <- paste0('          <Attribute name="', attributes, '"/>', collapse = "\n")
    paste0('<?xml version="1.0" encoding="UTF-8"?>\n',
           '<!DOCTYPE Query>\n',
           '<Query virtualSchemaName="default" formatter="TSV" header="1" ',
           'uniqueRows="1" count="" datasetConfigVersion="0.6">\n',
           '  <Dataset name="', dataset, '" interface="default">\n',
           attr_xml, '\n',
           '  </Dataset>\n',
           '</Query>')
  }
  query_url <- function(xml) paste0(base_url, "?query=", utils::URLencode(xml, reserved = TRUE))

  homology_query <- make_query("hsapiens_gene_ensembl", c(
    "ensembl_gene_id", "external_gene_name",
    "mmusculus_homolog_ensembl_gene",
    "mmusculus_homolog_associated_gene_name",
    "mmusculus_homolog_orthology_type"
  ))
  homology_url <- query_url(homology_query)
  homology_path <- fetch("hsapiens_to_mmusculus_homology.tsv", homology_url)

  # A full mouse gene catalog lets the output explicitly retain mouse genes
  # without a human ortholog, rather than silently omitting them.
  mouse_query <- make_query("mmusculus_gene_ensembl",
                            c("ensembl_gene_id", "external_gene_name"))
  mouse_url <- query_url(mouse_query)
  mouse_path <- fetch("mmusculus_gene_catalog.tsv", mouse_url)

  read_biomart <- function(path, expected_names) {
    x <- data.table::fread(path, sep = "\t", header = TRUE,
                           colClasses = "character", na.strings = c("", "NA"),
                           check.names = FALSE, quote = "", data.table = TRUE)
    if (!identical(names(x), expected_names)) {
      stop("Unexpected BioMart response columns in ", basename(path), ": ",
           paste(names(x), collapse = " | "))
    }
    x
  }
  h <- read_biomart(homology_path, c("Gene stable ID", "Gene name",
                                      "Mouse gene stable ID", "Mouse gene name",
                                      "Mouse homology type"))
  m <- read_biomart(mouse_path, c("Gene stable ID", "Gene name"))
  data.table::setnames(h, c("Gene stable ID", "Gene name", "Mouse gene stable ID",
                            "Mouse gene name", "Mouse homology type"),
                       c("human_ensembl_gene_id", "human_symbol_ensembl",
                         "mouse_ensembl_gene_id", "mouse_symbol_ensembl",
                         "orthology_type"))
  data.table::setnames(m, c("Gene stable ID", "Gene name"),
                       c("mouse_ensembl_gene_id", "mouse_symbol_ensembl"))
  h[, `:=`(human_ensembl_gene_id = trimws(human_ensembl_gene_id),
           human_symbol_ensembl = trimws(human_symbol_ensembl),
           mouse_ensembl_gene_id = trimws(mouse_ensembl_gene_id),
           mouse_symbol_ensembl = trimws(mouse_symbol_ensembl),
           orthology_type = trimws(orthology_type))]
  m[, `:=`(mouse_ensembl_gene_id = trimws(mouse_ensembl_gene_id),
           mouse_symbol_ensembl = trimws(mouse_symbol_ensembl))]
  h[human_symbol_ensembl == "", human_symbol_ensembl := NA_character_]
  h[mouse_symbol_ensembl == "", mouse_symbol_ensembl := NA_character_]
  h[mouse_ensembl_gene_id == "", mouse_ensembl_gene_id := NA_character_]
  h[orthology_type == "", orthology_type := NA_character_]
  m[mouse_symbol_ensembl == "", mouse_symbol_ensembl := NA_character_]

  official_types <- c("ortholog_one2one", "ortholog_one2many", "ortholog_many2many")
  human_ids <- unique(h[!is.na(human_ensembl_gene_id), human_ensembl_gene_id])
  mouse_ids <- unique(m[!is.na(mouse_ensembl_gene_id), mouse_ensembl_gene_id])
  if (!length(human_ids) || !length(mouse_ids) ||
      any(!grepl("^ENSG[0-9]{11}$", human_ids)) ||
      any(!grepl("^ENSMUSG[0-9]{11}$", mouse_ids))) {
    stop("Gene catalogs contain missing or malformed Ensembl stable gene IDs")
  }

  paired <- h[!is.na(mouse_ensembl_gene_id)]
  if (anyNA(paired$orthology_type) || any(!paired$orthology_type %in% official_types)) {
    stop("Paired records contain an unknown or missing official orthology type")
  }
  if (any(!paired$human_ensembl_gene_id %in% human_ids) ||
      any(!paired$mouse_ensembl_gene_id %in% mouse_ids)) {
    stop("A returned orthology ID is absent from its corresponding gene catalog")
  }

  # Preserve every official pair category and deduplicate only exact records.
  records <- unique(paired[, .(human_ensembl_gene_id, human_symbol_ensembl,
                                mouse_ensembl_gene_id, mouse_symbol_ensembl,
                                orthology_type)])
  if (nrow(records) != nrow(paired)) {
    stop("BioMart returned duplicate exact orthology records; inspect before proceeding")
  }
  human_unmatched <- unique(h[is.na(mouse_ensembl_gene_id),
    .(human_ensembl_gene_id, human_symbol_ensembl)])
  human_unmatched[, `:=`(mouse_ensembl_gene_id = NA_character_,
                          mouse_symbol_ensembl = NA_character_,
                          orthology_type = "unmatched_no_mouse_ortholog")]
  mouse_unmatched <- m[!mouse_ensembl_gene_id %in% paired$mouse_ensembl_gene_id,
    .(mouse_ensembl_gene_id, mouse_symbol_ensembl)]
  mouse_unmatched[, `:=`(human_ensembl_gene_id = NA_character_,
                          human_symbol_ensembl = NA_character_,
                          orthology_type = "unmatched_no_human_ortholog")]
  data.table::setcolorder(human_unmatched, names(records))
  data.table::setcolorder(mouse_unmatched, names(records))
  records <- data.table::rbindlist(list(records, human_unmatched, mouse_unmatched),
                                   use.names = TRUE, fill = TRUE)
  data.table::setorder(records, orthology_type, human_ensembl_gene_id,
                       mouse_ensembl_gene_id, na.last = TRUE)

  # Validate category semantics, uniqueness, complete human/mouse coverage, and
  # the one-to-one cardinality rule before writing any deliverable.
  unmatched <- grepl("^unmatched_", records$orthology_type)
  if (any(unmatched & (is.na(records$human_ensembl_gene_id) ==
                       is.na(records$mouse_ensembl_gene_id))) ||
      any(!unmatched & (is.na(records$human_ensembl_gene_id) |
                        is.na(records$mouse_ensembl_gene_id)))) {
    stop("Unmatched and paired record structures are inconsistent")
  }
  if (any(!records$orthology_type %in% c(official_types,
      "unmatched_no_mouse_ortholog", "unmatched_no_human_ortholog"))) {
    stop("Unexpected orthology classification in output")
  }
  if (anyDuplicated(records[, .(human_ensembl_gene_id, mouse_ensembl_gene_id,
                                 orthology_type)])) {
    stop("Output contains duplicate species-pair/classification records")
  }
  one2one <- records[orthology_type == "ortholog_one2one"]
  if (anyDuplicated(one2one$human_ensembl_gene_id) ||
      anyDuplicated(one2one$mouse_ensembl_gene_id)) {
    stop("One-to-one classification violates one-to-one ID cardinality")
  }
  if (!setequal(human_ids, records[!is.na(human_ensembl_gene_id),
                                    unique(human_ensembl_gene_id)]) ||
      !setequal(mouse_ids, records[!is.na(mouse_ensembl_gene_id),
                                    unique(mouse_ensembl_gene_id)])) {
    stop("Output does not account for every gene in the queried human/mouse catalogs")
  }
  if (any(!grepl("^ENSG[0-9]{11}$", na.omit(records$human_ensembl_gene_id))) ||
      any(!grepl("^ENSMUSG[0-9]{11}$", na.omit(records$mouse_ensembl_gene_id)))) {
    stop("Malformed stable Ensembl IDs found in output records")
  }

  # Prepare machine-readable provenance, including the exact source URLs,
  # response names/hashes, release evidence, dependencies, decisions and checks.
  category_counts <- records[, .N, by = orthology_type][order(orthology_type)]
  count_text <- paste(paste0(category_counts$orthology_type, "=", category_counts$N),
                      collapse = "; ")
  provenance <- data.table::rbindlist(lapply(sources, function(src) data.table::data.table(
    record_type = "downloaded_source", artifact = src$filename, source_url = src$url,
    source_filename = src$filename, ensembl_release = release,
    retrieved_at_utc = retrieved_utc, bytes = src$bytes, sha256 = src$sha256,
    official_checksum_status = "No official per-response checksum published for BioMart response",
    status = "downloaded_and_parsed", details = "SHA-256 is a locally computed response fingerprint"
  )), fill = TRUE)
  provenance <- data.table::rbindlist(list(provenance, data.table::data.table(
    record_type = c("release_verification", "processing", "dependency", "validation"),
    artifact = c("BioMart registry", "orthology records", "R runtime/packages", "internal checks"),
    source_url = c(registry_url, NA_character_, NA_character_, NA_character_),
    source_filename = c("ensembl_biomart_registry.xml", NA_character_, NA_character_, NA_character_),
    ensembl_release = release, retrieved_at_utc = retrieved_utc,
    bytes = NA_real_, sha256 = NA_character_,
    official_checksum_status = c(NA_character_, NA_character_, NA_character_, NA_character_),
    status = c("verified", "completed", "recorded", "passed"),
    details = c(
      'Registry matched database="ensembl_mart_116", display name Ensembl Genes 116, and jun2026 archive host.',
      paste0("BioMart TSV; exact-pair deduplication only; unmatched rows are derived against complete gene catalogs. Counts: ", count_text,
             "; human_catalog_genes=", length(human_ids), "; mouse_catalog_genes=", length(mouse_ids),
             "; paired_records=", nrow(paired), ". No historical reference files read."),
      paste0("R ", getRversion(), "; data.table ", as.character(utils::packageVersion("data.table")),
             "; digest ", as.character(utils::packageVersion("digest"))),
      "Required columns; stable ID formats; known classes; exact-pair uniqueness; unmatched structure; one-to-one cardinality; complete catalog coverage; response hashes recorded."
    )
  )), fill = TRUE)

  records_path <- file.path(table_dir, "ensembl_compara_release116_human_mouse_records.csv")
  provenance_path <- file.path(table_dir, "ensembl_compara_source_provenance.csv")
  utils::write.csv(records, records_path, row.names = FALSE, na = "")

  # Read the written records back to confirm the deliverable is intact and hash it.
  readback <- data.table::fread(records_path, colClasses = "character", na.strings = "",
                                check.names = FALSE)
  if (!identical(names(readback), names(records)) || nrow(readback) != nrow(records)) {
    stop("Written records CSV failed read-back structural validation")
  }
  records_sha <- digest::digest(file = records_path, algo = "sha256", serialize = FALSE)
  records_row <- data.table::data.table(
    record_type = "generated_output", artifact = basename(records_path), source_url = NA_character_,
    source_filename = basename(records_path), ensembl_release = release,
    retrieved_at_utc = retrieved_utc, bytes = as.numeric(file.info(records_path)$size),
    sha256 = records_sha, official_checksum_status = "Not applicable; generated output",
    status = "written_and_readback_validated",
    details = paste0("Rows=", nrow(records), "; SHA-256=", records_sha)
  )
  provenance <- data.table::rbindlist(list(provenance, records_row), fill = TRUE)
  utils::write.csv(provenance, provenance_path, row.names = FALSE, na = "")

  # Final read-back of the provenance artifact and nonempty checks.
  prov_back <- data.table::fread(provenance_path, colClasses = "character", na.strings = "",
                                 check.names = FALSE)
  if (!nrow(prov_back) || !all(c("record_type", "artifact", "source_url",
                                  "source_filename", "ensembl_release",
                                  "retrieved_at_utc", "sha256", "status", "details") %in%
                                names(prov_back))) {
    stop("Provenance CSV failed read-back validation")
  }
  message("Release 116 reference retrieval and internal validation passed.")
  message("Records: ", nrow(records), " total; ", count_text)
  message("Human catalog genes: ", length(human_ids), "; mouse catalog genes: ", length(mouse_ids))
  message("Records: ", records_path)
  message("Provenance: ", provenance_path)
  invisible(list(records = records, provenance = provenance,
                 records_path = records_path, provenance_path = provenance_path,
                 category_counts = category_counts))
}

# Running this file directly retrieves the reference; sourcing it only defines
# the function for a future Script 06 call.
if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  root <- if (length(args)) args[[1L]] else "."
  retrieve_ensembl_release116_reference(root)
}
