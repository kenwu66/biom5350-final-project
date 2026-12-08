# Purpose: acquire and checksum-verify the four GEO source files.
# Inputs: none; existing data/raw/ copies are checked against pinned SHA-256 values.
# Outputs: data/raw/GSE116250_rpkm.txt.gz; data/raw/GSE116250_family.soft.gz;
#   data/raw/GSE101977_RNA-seq_RPKM.txt.gz; data/raw/GSE101977_family.soft.gz.
# Main steps: download only missing files, verify checksums and gzip readability,
#   and leave valid existing GEO files unchanged. Run from the project root:
#   Rscript scripts/00_download_geo_sources.R

project_root <- normalizePath(".")
raw_dir <- file.path(project_root, "data", "raw")
dir.create(raw_dir, recursive = TRUE, showWarnings = FALSE)

sha256 <- function(path) {
  result <- system2("sha256sum", shQuote(path), stdout = TRUE, stderr = TRUE)
  if (!length(result) || !grepl("^[0-9a-f]{64}\\s", result[[1]])) {
    stop("Could not calculate SHA-256 for ", path,
         ". Install sha256sum or adapt this helper to an available SHA-256 tool.")
  }
  sub("\\s+.*$", "", result[[1]])
}

sources <- data.frame(
  file = c("GSE116250_rpkm.txt.gz", "GSE116250_family.soft.gz",
           "GSE101977_RNA-seq_RPKM.txt.gz", "GSE101977_family.soft.gz"),
  url = c(
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE116nnn/GSE116250/suppl/GSE116250_rpkm.txt.gz",
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE116nnn/GSE116250/soft/GSE116250_family.soft.gz",
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE101nnn/GSE101977/suppl/GSE101977_RNA-seq_RPKM.txt.gz",
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE101nnn/GSE101977/soft/GSE101977_family.soft.gz"
  ),
  sha256 = c(
    "b99e4d9d53f0835ceb0885365f43d4a4329f6e5aee6709abc823e94b4ca21cda",
    "81d2cdabb7bd9ed831da8e0ba77085eac3734480caa8c5b1b142d96a634a3dbf",
    "6b935dd814e6ec0f4706e55f47d8cd92a8e4e6f940f002c50311d810ae64deee",
    "2b0ac8e52b4fe47c3e3ec82c4a69dca2a128a73c555f9d92c588a809270a783b"
  ), stringsAsFactors = FALSE
)

for (i in seq_len(nrow(sources))) {
    destination <- file.path(raw_dir, sources$file[[i]])
  if (file.exists(destination)) {
    observed <- sha256(destination)
    if (!identical(observed, sources$sha256[[i]])) {
      stop("Existing source file has a checksum mismatch; left unchanged: ", destination)
    }
    message("Verified existing GEO source: ", sources$file[[i]])
  } else {
    temporary <- tempfile(pattern = paste0(sources$file[[i]], "."), tmpdir = raw_dir)
    utils::download.file(sources$url[[i]], temporary, mode = "wb", method = "libcurl", quiet = FALSE)
    observed <- sha256(temporary)
    if (!identical(observed, sources$sha256[[i]])) {
      stop("Downloaded checksum mismatch for ", sources$file[[i]], "; file not installed")
    }
    # Opening the gzip stream checks that the downloaded archive is readable.
    con <- gzfile(temporary, open = "rt")
    first_line <- readLines(con, n = 1L, warn = FALSE)
    close(con)
    if (!length(first_line)) stop("Downloaded archive is empty: ", sources$file[[i]])
    if (!file.rename(temporary, destination)) stop("Could not install verified download: ", destination)
    message("Downloaded and verified GEO source: ", sources$file[[i]])
  }
}

cat("All four GEO files are present, gzip-readable, and match their recorded SHA-256 values.\n")
