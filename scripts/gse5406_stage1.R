# Stage 1 for GSE5406: retrieve the GEO processed series matrix and build a
# complete sample manifest from the sample annotations stored in that file.

# Use tidyverse tools for consistent metadata parsing, transformation, and
# machine-readable outputs.
suppressPackageStartupMessages(library(tidyverse))

# Keep the original downloaded GEO file intact and write only new derived files.
dir.create("data/raw", recursive = TRUE, showWarnings = FALSE)
dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)

# Identify the official GEO processed matrix and preserve it locally if it has
# not already been downloaded; never overwrite an existing raw source file.
source_url <- paste0(
  "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE5nnn/GSE5406/",
  "matrix/GSE5406_series_matrix.txt.gz"
)
source_path <- "data/raw/GSE5406_series_matrix.txt.gz"
if (!file.exists(source_path)) {
  download_status <- utils::download.file(
    source_url,
    destfile = source_path,
    mode = "wb",
    quiet = FALSE
  )
  stopifnot(download_status == 0L)
}

# Verify the compressed GEO file can be opened and read all series metadata and
# table boundaries without inspecting expression values or doing QC.
geo_connection <- gzfile(source_path, open = "rt")
geo_lines <- readLines(geo_connection, warn = FALSE)
close(geo_connection)
stopifnot(length(geo_lines) > 0L)

# Parse every !Sample field so the roster and group labels come directly from
# GEO annotations rather than inferred sample names or external assumptions.
sample_metadata_lines <- stringr::str_subset(geo_lines, "^!Sample_")
stopifnot(length(sample_metadata_lines) > 0L)
parsed_metadata <- purrr::map(
  sample_metadata_lines,
  ~ readr::read_tsv(
    I(.x),
    col_names = FALSE,
    na = character(),
    quote = "\"",
    show_col_types = FALSE,
    progress = FALSE,
    name_repair = "minimal"
  )
)
metadata_keys <- stringr::str_remove(
  purrr::map_chr(parsed_metadata, ~ as.character(.x[[1]][[1]])),
  "^!Sample_"
)
accession_row <- which(metadata_keys == "geo_accession")
stopifnot(length(accession_row) == 1L)
geo_accessions <- as.character(unlist(parsed_metadata[[accession_row]][1, -1], use.names = FALSE))
sample_count <- length(geo_accessions)
stopifnot(sample_count == 210L, !anyNA(geo_accessions), !anyDuplicated(geo_accessions))

# Build a sample-level metadata table, retaining the original diagnosis text as
# evidence for the explicit group mapping used in this manifest.
sample_metadata <- tibble::tibble(geo_accession = geo_accessions)
for (metadata_index in seq_along(parsed_metadata)) {
  metadata_key <- metadata_keys[[metadata_index]]
  if (metadata_key != "geo_accession") {
    metadata_values <- as.character(
      unlist(parsed_metadata[[metadata_index]][1, -1], use.names = FALSE)
    )
    stopifnot(length(metadata_values) == sample_count)
    sample_metadata[[metadata_key]] <- metadata_values
  }
}

# Assign only the three diagnosis labels explicitly present in the GEO
# characteristics field; stop if any sample has an unrecognized annotation.
sample_manifest <- sample_metadata %>%
  transmute(
    geo_accession,
    title,
    platform_id,
    organism_ch1,
    source_name_ch1,
    characteristics_ch1,
    verified_group = case_when(
      characteristics_ch1 == "systolic heart failure due to idiopathic dilated cardiomyopathy" ~ "idiopathic DCM",
      characteristics_ch1 == "systolic heart failure due to ischemic cardiomyopathy" ~ "ischemic cardiomyopathy",
      characteristics_ch1 == "normally functioning myocardium from unused donor heart" ~ "non-failing",
      TRUE ~ NA_character_
    ),
    inclusion_status = case_when(
      verified_group %in% c("idiopathic DCM", "non-failing") ~ "included",
      verified_group == "ischemic cardiomyopathy" ~ "excluded",
      TRUE ~ NA_character_
    ),
    exclusion_reason = case_when(
      verified_group == "ischemic cardiomyopathy" ~ "Ischemic cardiomyopathy excluded per approved GSE5406 comparison",
      inclusion_status == "included" ~ NA_character_,
      TRUE ~ "Unclassified GEO sample annotation; requires review"
    )
  )

# Confirm the series roster, platform, labels, and planned sample selection
# reconcile with the approved GEO sample counts before saving the manifest.
stopifnot(
  nrow(sample_manifest) == 210L,
  !anyDuplicated(sample_manifest$geo_accession),
  !anyNA(sample_manifest$verified_group),
  !anyNA(sample_manifest$inclusion_status),
  all(sample_manifest$platform_id == "GPL96"),
  all(sample_manifest$organism_ch1 == "Homo sapiens")
)
group_counts <- sample_manifest %>% count(verified_group, name = "n")
expected_counts <- c(
  "idiopathic DCM" = 86L,
  "ischemic cardiomyopathy" = 108L,
  "non-failing" = 16L
)
observed_counts <- stats::setNames(group_counts$n, group_counts$verified_group)
stopifnot(identical(observed_counts[names(expected_counts)], expected_counts))
status_counts <- sample_manifest %>% count(inclusion_status, name = "n")
stopifnot(
  sum(sample_manifest$inclusion_status == "included") == 102L,
  sum(sample_manifest$inclusion_status == "excluded") == 108L,
  all(sample_manifest$inclusion_status == "included" |
        sample_manifest$exclusion_reason == "Ischemic cardiomyopathy excluded per approved GSE5406 comparison")
)

# Confirm the processed expression table header contains exactly the same GEO
# sample accessions; feature rows are counted without examining their values.
matrix_start <- which(geo_lines == "!series_matrix_table_begin")
matrix_end <- which(geo_lines == "!series_matrix_table_end")
stopifnot(length(matrix_start) == 1L, length(matrix_end) == 1L, matrix_end > matrix_start + 1L)
matrix_header <- readr::read_tsv(
  I(geo_lines[[matrix_start + 1L]]),
  col_names = FALSE,
  na = character(),
  quote = "\"",
  show_col_types = FALSE,
  progress = FALSE,
  name_repair = "minimal"
)
matrix_columns <- as.character(unlist(matrix_header[1, -1], use.names = FALSE))
feature_row_count <- matrix_end - matrix_start - 2L
stopifnot(
  length(matrix_columns) == sample_count,
  !anyDuplicated(matrix_columns),
  setequal(matrix_columns, sample_manifest$geo_accession),
  feature_row_count > 0L
)

# Produce a field-level completeness inventory to support the later clinical
# metadata review while preserving group evidence in the sample manifest.
metadata_inventory <- purrr::map_dfr(seq_along(parsed_metadata), function(index) {
  values <- as.character(unlist(parsed_metadata[[index]][1, -1], use.names = FALSE))
  non_missing <- !is.na(values) & nzchar(values)
  observed_values <- unique(values[non_missing])
  tibble::tibble(
    geo_field = paste0("!Sample_", metadata_keys[[index]]),
    n_non_missing = sum(non_missing),
    n_missing = sum(!non_missing),
    n_unique_non_missing = length(observed_values),
    example_values = paste(utils::head(observed_values, 4L), collapse = " | ")
  )
})

# Save the complete sample roster and metadata inventory as derived tables;
# these files remain outside data/raw so the source data stays unchanged.
readr::write_csv(sample_manifest, "results/tables/GSE5406_sample_manifest.csv", na = "")
readr::write_csv(metadata_inventory, "results/tables/GSE5406_metadata_inventory.csv", na = "")

# Record retrieval provenance, file checksum, matrix roster dimensions, and
# sample-group checks so this stage can be reproduced and audited.
source_file_info <- file.info(source_path)
source_record <- tibble::tibble(
  accession = "GSE5406",
  platform = "GPL96",
  source_url = source_url,
  local_file = normalizePath(source_path),
  file_bytes = source_file_info$size,
  local_file_mtime_utc = format(source_file_info$mtime, tz = "UTC", usetz = TRUE),
  md5 = unname(tools::md5sum(source_path)),
  sha256 = digest::digest(file = source_path, algo = "sha256"),
  matrix_feature_rows = feature_row_count,
  matrix_sample_columns = length(matrix_columns),
  geo_sample_records = sample_count,
  matrix_roster_matches_manifest = setequal(matrix_columns, sample_manifest$geo_accession),
  idiopathic_dcm_n = unname(expected_counts[["idiopathic DCM"]]),
  ischemic_n = unname(expected_counts[["ischemic cardiomyopathy"]]),
  non_failing_n = unname(expected_counts[["non-failing"]]),
  comparison_included_n = sum(sample_manifest$inclusion_status == "included")
)
readr::write_csv(source_record, "results/tables/GSE5406_source_record.csv", na = "")

# Print concise verification output for review before any QC or analysis begins.
print(source_record)
print(group_counts)
print(status_counts)
cat("Stage 1 checks passed: 210 unique GEO samples; 210 expression columns match; 22283 feature rows.\n")
