# Stage 1 for GSE42955: retrieve the GEO processed series matrix and build a
# complete sample manifest and metadata inventory from the GEO sample records.

# Use tidyverse tools for consistent metadata parsing, transformation, and
# machine-readable outputs that match the GSE5406 Stage 1 workflow.
suppressPackageStartupMessages(library(tidyverse))

# Keep the downloaded source data intact and write derived records outside the
# raw-data directory; never overwrite an existing source file.
dir.create("data/raw", recursive = TRUE, showWarnings = FALSE)
dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)
source_url <- paste0(
  "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE42nnn/GSE42955/",
  "matrix/GSE42955_series_matrix.txt.gz"
)
source_path <- "data/raw/GSE42955_series_matrix.txt.gz"
if (!file.exists(source_path)) {
  download_status <- utils::download.file(
    source_url,
    destfile = source_path,
    mode = "wb",
    quiet = FALSE
  )
  stopifnot(download_status == 0L)
}

# Read the GEO series-matrix record so metadata, matrix boundaries, and sample
# accessions are verified against the same submitted source file.
geo_connection <- gzfile(source_path, open = "rt")
geo_lines <- readLines(geo_connection, warn = FALSE)
close(geo_connection)
stopifnot(length(geo_lines) > 0L)

# Parse each sample metadata row independently so duplicate GEO fields such as
# repeated characteristics remain available for the later covariate review.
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
accession_rows <- which(metadata_keys == "geo_accession")
stopifnot(length(accession_rows) == 1L)
geo_accessions <- as.character(
  unlist(parsed_metadata[[accession_rows]][1, -1], use.names = FALSE)
)
sample_count <- length(geo_accessions)
stopifnot(
  sample_count == 29L,
  !anyNA(geo_accessions),
  !anyDuplicated(geo_accessions)
)

# Assemble all GEO sample fields into one row per accession and give repeated
# keys explicit suffixes rather than dropping potentially useful covariates.
sample_metadata <- tibble::tibble(geo_accession = geo_accessions)
unique_metadata_keys <- make.unique(metadata_keys, sep = "_")
for (metadata_index in seq_along(parsed_metadata)) {
  if (metadata_keys[[metadata_index]] != "geo_accession") {
    metadata_values <- as.character(
      unlist(parsed_metadata[[metadata_index]][1, -1], use.names = FALSE)
    )
    stopifnot(length(metadata_values) == sample_count)
    sample_metadata[[unique_metadata_keys[[metadata_index]]]] <- metadata_values
  }
}

# Use GEO's explicit source-name diagnosis field to classify each sample; any
# unfamiliar label stops the build so no sample group is guessed.
sample_manifest <- sample_metadata %>%
  transmute(
    geo_accession,
    title,
    platform_id,
    organism_ch1,
    source_name_ch1,
    description,
    verified_group = case_when(
      source_name_ch1 == "Dilated cardiomyopathy" ~ "DCM",
      source_name_ch1 == "Ischemic cardiomyopathy" ~ "ischemic cardiomyopathy",
      source_name_ch1 == "Normal heart" ~ "control",
      TRUE ~ NA_character_
    ),
    inclusion_status = case_when(
      verified_group %in% c("DCM", "control") ~ "included",
      verified_group == "ischemic cardiomyopathy" ~ "excluded",
      TRUE ~ NA_character_
    ),
    exclusion_reason = case_when(
      verified_group == "ischemic cardiomyopathy" ~
        "Ischemic cardiomyopathy excluded per approved GSE42955 comparison",
      inclusion_status == "included" ~ NA_character_,
      TRUE ~ "Unclassified GEO sample annotation; requires review"
    ),
    dplyr::across(dplyr::starts_with("characteristics_ch1"))
  )

# Reconcile all samples, platforms, diagnoses, and planned inclusion counts to
# the approved study facts before writing a manifest or moving to QC.
stopifnot(
  nrow(sample_manifest) == 29L,
  !anyDuplicated(sample_manifest$geo_accession),
  !anyNA(sample_manifest$verified_group),
  !anyNA(sample_manifest$inclusion_status),
  all(sample_manifest$platform_id == "GPL6244"),
  all(sample_manifest$organism_ch1 == "Homo sapiens")
)
group_counts <- sample_manifest %>% count(verified_group, name = "n")
expected_counts <- c(
  "DCM" = 12L,
  "ischemic cardiomyopathy" = 12L,
  "control" = 5L
)
observed_counts <- stats::setNames(group_counts$n, group_counts$verified_group)
stopifnot(identical(observed_counts[names(expected_counts)], expected_counts))
stopifnot(
  sum(sample_manifest$inclusion_status == "included") == 17L,
  sum(sample_manifest$inclusion_status == "excluded") == 12L
)

# Verify the processed matrix header against every GEO accession and count its
# feature rows without inspecting expression values; Stage 2 will assess scale.
matrix_start <- which(geo_lines == "!series_matrix_table_begin")
matrix_end <- which(geo_lines == "!series_matrix_table_end")
stopifnot(
  length(matrix_start) == 1L,
  length(matrix_end) == 1L,
  matrix_end > matrix_start + 1L
)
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

# Inventory every GEO sample field, including repeated characteristics, and
# count available values now so later model covariates can be discussed using
# observed metadata completeness rather than assumptions.
metadata_inventory <- purrr::map_dfr(seq_along(parsed_metadata), function(index) {
  values <- as.character(unlist(parsed_metadata[[index]][1, -1], use.names = FALSE))
  non_missing <- !is.na(values) & nzchar(values)
  observed_values <- unique(values[non_missing])
  repeated_index <- sum(metadata_keys[seq_len(index)] == metadata_keys[[index]])
  field_label <- paste0(
    "!Sample_", metadata_keys[[index]],
    if (sum(metadata_keys == metadata_keys[[index]]) > 1L) {
      paste0(" [", repeated_index, "]")
    } else {
      ""
    }
  )
  tibble::tibble(
    geo_field = field_label,
    n_non_missing = sum(non_missing),
    n_missing = sum(!non_missing),
    n_unique_non_missing = length(observed_values),
    example_values = paste(utils::head(observed_values, 4L), collapse = " | ")
  )
})

# Save the complete sample roster and field inventory as derived outputs while
# leaving the downloaded compressed source unchanged.
readr::write_csv(sample_manifest, "results/tables/GSE42955_sample_manifest.csv", na = "")
readr::write_csv(metadata_inventory, "results/tables/GSE42955_metadata_inventory.csv", na = "")

# Record retrieval provenance, checksums, matrix dimensions, and group checks
# so the Stage 1 inputs and verification can be reproduced and audited.
source_file_info <- file.info(source_path)
source_record <- tibble::tibble(
  accession = "GSE42955",
  platform = "GPL6244",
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
  dcm_n = unname(expected_counts[["DCM"]]),
  ischemic_n = unname(expected_counts[["ischemic cardiomyopathy"]]),
  control_n = unname(expected_counts[["control"]]),
  comparison_included_n = sum(sample_manifest$inclusion_status == "included")
)
readr::write_csv(source_record, "results/tables/GSE42955_source_record.csv", na = "")

# Print concise Stage 1 verification results; expression scale, QC, and limma
# are deliberately deferred to their separately approved stages.
print(source_record)
print(group_counts)
print(sample_manifest %>% count(inclusion_status, name = "n"))
print(metadata_inventory %>% filter(stringr::str_detect(geo_field, "characteristics")))
cat("Stage 1 checks passed: 29 unique GEO samples; 29 expression columns match; ",
    feature_row_count, " feature rows.\n", sep = "")
