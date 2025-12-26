# =============================================================================
# Ensure datasets exist (auto-download + prepare)
# - Downloads from NCBI GEO FTP if files are missing
# - Extracts *_RAW.tar supplementary archives into data/<GSE>/raw
# - Generates/normalizes sample metadata when missing
# - Prepares derived inputs (e.g., GSE249195 D0/D14 subset)
#
# Designed to run in Docker/Linux (but avoids Windows-only methods).
# =============================================================================

options(stringsAsFactors = FALSE)

get_project_root <- function() {
  # When run via Rscript, commandArgs() contains --file=<path>
  ca <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", ca[grepl("^--file=", ca)])[1]
  if (!is.na(f) && nzchar(f)) {
    return(normalizePath(file.path(dirname(f), ".."), mustWork = TRUE))
  }
  # Fallback: current working directory
  normalizePath(getwd(), mustWork = TRUE)
}

root <- get_project_root()
setwd(root)

cat("Project root:", root, "\n")

path_basename_any <- function(x) {
  # Works for both Windows (\\) and Unix (/) paths
  sub("^.*[\\\\/]", "", x)
}

geo_series_prefix <- function(gse) {
  n <- suppressWarnings(as.integer(sub("^GSE", "", gse)))
  if (is.na(n)) stop("Invalid GSE: ", gse)
  paste0("GSE", floor(n / 1000), "nnn")
}

geo_base_url <- function(gse) {
  paste0(
    "https://ftp.ncbi.nlm.nih.gov/geo/series/",
    geo_series_prefix(gse), "/", gse
  )
}

download_with_retries <- function(url, dest, retries = 3) {
  dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)

  if (file.exists(dest) && file.info(dest)$size > 0) {
    return(invisible(TRUE))
  }

  for (i in seq_len(retries)) {
    cat("Downloading (", i, "/", retries, "): ", url, "\n", sep = "")
    ok <- tryCatch({
      utils::download.file(url, destfile = dest, mode = "wb", quiet = FALSE)
      TRUE
    }, error = function(e) {
      message("Download failed: ", conditionMessage(e))
      FALSE
    })
    if (ok && file.exists(dest) && file.info(dest)$size > 0) {
      return(invisible(TRUE))
    }
    Sys.sleep(2)
  }

  stop("Failed to download after ", retries, " attempts: ", url)
}

ensure_series_matrix <- function(gse, dest_dir) {
  f <- paste0(gse, "_series_matrix.txt.gz")
  url <- paste0(geo_base_url(gse), "/matrix/", f)
  dest <- file.path(dest_dir, f)
  if (!file.exists(dest)) {
    download_with_retries(url, dest)
  }
  dest
}

ensure_supp_file <- function(gse, filename, dest_dir) {
  url <- paste0(geo_base_url(gse), "/suppl/", filename)
  dest <- file.path(dest_dir, filename)
  if (!file.exists(dest)) {
    download_with_retries(url, dest)
  }
  dest
}

extract_raw_tar <- function(tar_path, out_raw_dir, keep_pattern = NULL) {
  dir.create(out_raw_dir, recursive = TRUE, showWarnings = FALSE)

  existing <- list.files(out_raw_dir, recursive = TRUE, full.names = TRUE)
  if (length(existing) > 0) {
    # If already populated, do not re-extract.
    return(invisible(TRUE))
  }

  tmp <- tempfile("geo_untar_")
  dir.create(tmp, recursive = TRUE, showWarnings = FALSE)

  cat("Extracting: ", tar_path, "\n -> ", out_raw_dir, "\n", sep = "")
  utils::untar(tar_path, exdir = tmp)

  files <- list.files(tmp, recursive = TRUE, full.names = TRUE)
  if (!is.null(keep_pattern)) {
    files <- files[grepl(keep_pattern, files, ignore.case = TRUE)]
  }

  if (length(files) == 0) {
    stop("No files extracted from tar (pattern=", keep_pattern, ")")
  }

  for (f in files) {
    dest <- file.path(out_raw_dir, basename(f))
    ok <- file.copy(f, dest, overwrite = TRUE)
    if (!ok) warning("Failed to copy: ", f)
  }

  unlink(tmp, recursive = TRUE, force = TRUE)
  invisible(TRUE)
}

write_meta_from_series_matrix_titles <- function(matrix_gz, out_tsv) {
  con <- gzfile(matrix_gz, open = "rt")
  on.exit(close(con), add = TRUE)

  geo_accession <- character()
  title <- character()

  repeat {
    line <- readLines(con, n = 1)
    if (length(line) == 0) break

    if (startsWith(line, "!Sample_geo_accession")) {
      geo_accession <- sub("^!Sample_geo_accession\\t", "", line)
      geo_accession <- gsub('"', "", geo_accession)
      geo_accession <- strsplit(geo_accession, "\\t", fixed = FALSE)[[1]]
    } else if (startsWith(line, "!Sample_title")) {
      title <- sub("^!Sample_title\\t", "", line)
      title <- gsub('"', "", title)
      title <- strsplit(title, "\\t", fixed = FALSE)[[1]]
    } else if (startsWith(line, "!series_matrix_table_begin")) {
      break
    }
  }

  if (length(geo_accession) == 0 || length(title) == 0) {
    stop("Failed to parse sample metadata from series matrix: ", matrix_gz)
  }

  n <- length(geo_accession)
  title <- title[seq_len(min(length(title), n))]
  geo_accession <- geo_accession[seq_len(min(length(geo_accession), length(title)))]

  groups <- ifelse(grepl("Nonobese", title, ignore.case = FALSE), "lean",
                   ifelse(grepl("Obese", title, ignore.case = FALSE) & !grepl("Nonobese", title, ignore.case = FALSE), "obese", "unknown"))

  df <- data.frame(sample = geo_accession, group = groups, title = title, stringsAsFactors = FALSE)

  dir.create(dirname(out_tsv), recursive = TRUE, showWarnings = FALSE)
  write.table(df, out_tsv, sep = "\t", quote = FALSE, row.names = FALSE)
  cat("Wrote meta: ", out_tsv, "\n", sep = "")
}

prepare_gse249195_d0_d14 <- function(raw_counts_gz, out_counts_tsv, out_meta_tsv) {
  if (file.exists(out_counts_tsv) && file.exists(out_meta_tsv)) {
    return(invisible(TRUE))
  }

  cat("Preparing GSE249195 D0/D14 subset...\n")

  df <- read.delim(
    gzfile(raw_counts_gz),
    sep = "\t",
    header = TRUE,
    check.names = FALSE,
    quote = "",
    stringsAsFactors = FALSE
  )

  if (ncol(df) < 3) stop("Unexpected GSE249195 raw counts format: ", raw_counts_gz)

  # Normalize first column name
  colnames(df)[1] <- "gene_id"

  sample_cols <- colnames(df)[-1]
  keep <- sample_cols[grepl("_D0_", sample_cols, fixed = TRUE) | grepl("_D14_", sample_cols, fixed = TRUE)]

  if (length(keep) == 0) {
    stop("Failed to detect D0/D14 sample columns in: ", raw_counts_gz)
  }

  df_out <- df[, c("gene_id", keep), drop = FALSE]

  dir.create(dirname(out_counts_tsv), recursive = TRUE, showWarnings = FALSE)
  write.table(df_out, out_counts_tsv, sep = "\t", quote = FALSE, row.names = FALSE)
  cat("Wrote: ", out_counts_tsv, "\n", sep = "")

  meta <- data.frame(
    sample = keep,
    day = ifelse(grepl("_D0_", keep, fixed = TRUE), "D0", "D14"),
    stringsAsFactors = FALSE
  )
  write.table(meta, out_meta_tsv, sep = "\t", quote = FALSE, row.names = FALSE)
  cat("Wrote: ", out_meta_tsv, "\n", sep = "")
}

normalize_gse155960_sample_meta <- function(meta_path, raw_dir_rel = file.path("data", "GSE155960", "raw")) {
  if (!file.exists(meta_path)) return(invisible(FALSE))

  df <- read.delim(meta_path, sep = "\t", header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
  if (!"file" %in% colnames(df)) return(invisible(FALSE))

  # Convert any absolute paths to project-relative paths
  df$file <- file.path(raw_dir_rel, vapply(df$file, path_basename_any, character(1)))

  write.table(df, meta_path, sep = "\t", quote = FALSE, row.names = FALSE)
  cat("Normalized paths in: ", meta_path, "\n", sep = "")
  invisible(TRUE)
}

# -----------------------------------------------------------------------------
# Ensure datasets
# -----------------------------------------------------------------------------

dir.create("data", recursive = TRUE, showWarnings = FALSE)

# GSE155960 (scRNA)
cat("\n=== Ensure GSE155960 ===\n")
gse <- "GSE155960"
gse_dir <- file.path("data", gse)
raw_dir <- file.path(gse_dir, "raw")
dir.create(raw_dir, recursive = TRUE, showWarnings = FALSE)

ensure_series_matrix(gse, gse_dir)
tar_155960 <- ensure_supp_file(gse, "GSE155960_RAW.tar", gse_dir)

# Extract only if raw dir is empty
if (length(list.files(raw_dir, pattern = "\\.csv\\.gz$", full.names = TRUE)) == 0) {
  extract_raw_tar(tar_155960, raw_dir, keep_pattern = "\\.csv\\.gz$")
}

normalize_gse155960_sample_meta(file.path(gse_dir, "GSE155960_sample_meta.tsv"))

# GSE25401 (bulk train)
cat("\n=== Ensure GSE25401 ===\n")
gse <- "GSE25401"
gse_dir <- file.path("data", gse)
dir.create(gse_dir, recursive = TRUE, showWarnings = FALSE)

mat_25401 <- ensure_series_matrix(gse, gse_dir)
meta_25401 <- file.path(gse_dir, "GSE25401_sample_meta.tsv")
if (!file.exists(meta_25401)) {
  write_meta_from_series_matrix_titles(mat_25401, meta_25401)
}

# GSE249195 (bulk train 2)
cat("\n=== Ensure GSE249195 ===\n")
gse <- "GSE249195"
gse_dir <- file.path("data", gse)
dir.create(gse_dir, recursive = TRUE, showWarnings = FALSE)

ensure_series_matrix(gse, gse_dir)
raw_counts <- ensure_supp_file(gse, "GSE249195_raw_counts.txt.gz", gse_dir)

prepare_gse249195_d0_d14(
  raw_counts_gz = raw_counts,
  out_counts_tsv = file.path(gse_dir, "GSE249195_D0_D14_counts.tsv"),
  out_meta_tsv = file.path(gse_dir, "GSE249195_D0_D14_sample_meta.tsv")
)

# GSE110729 (bulk validate)
cat("\n=== Ensure GSE110729 ===\n")
gse <- "GSE110729"
gse_dir <- file.path("data", gse)
raw_dir <- file.path(gse_dir, "raw")
dir.create(raw_dir, recursive = TRUE, showWarnings = FALSE)

ensure_series_matrix(gse, gse_dir)
tar_110729 <- ensure_supp_file(gse, "GSE110729_RAW.tar", gse_dir)

if (length(list.files(raw_dir, pattern = "\\.tsv\\.gz$", full.names = TRUE)) == 0) {
  extract_raw_tar(tar_110729, raw_dir, keep_pattern = "\\.tsv\\.gz$")
}

# If meta missing, attempt to create a minimal one from filenames
meta_110729 <- file.path(gse_dir, "GSE110729_sample_meta.tsv")
if (!file.exists(meta_110729)) {
  samples <- sub("\\.tsv\\.gz$", "", list.files(raw_dir, pattern = "\\.tsv\\.gz$", full.names = FALSE))
  grp <- ifelse(grepl("obese", samples, ignore.case = TRUE), "obese",
                ifelse(grepl("lean", samples, ignore.case = TRUE), "lean", "unknown"))
  df <- data.frame(sample = samples, group = grp, stringsAsFactors = FALSE)
  write.table(df, meta_110729, sep = "\t", quote = FALSE, row.names = FALSE)
  cat("Wrote meta: ", meta_110729, " (from raw filenames)\n", sep = "")
}

cat("\nAll datasets ensured.\n")
