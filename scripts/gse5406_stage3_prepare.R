# Stage 3 preparation for GSE5406: map GPL96 probes to Entrez Gene IDs,
# summarize eligible-sample expression by gene, and verify model inputs.

# Add the user package library so the versioned GPL96 annotation package can
# be loaded consistently from shell R and the live notebook kernel.
user_library <- Sys.getenv("R_LIBS_USER")
if (nzchar(user_library) && dir.exists(user_library)) {
  .libPaths(unique(c(user_library, .libPaths())))
}

# Use tidyverse for the data joins and output tables specified by the project.
suppressPackageStartupMessages(library(tidyverse))

# Use versioned Bioconductor annotation databases for probe-to-Entrez and
# Entrez-to-current-symbol mappings; this script does not fit limma.
suppressPackageStartupMessages(library(AnnotationDbi))
suppressPackageStartupMessages(library(hgu133a.db))
suppressPackageStartupMessages(library(org.Hs.eg.db))

# Record output locations for reproducible mapping, exclusions, and the
# summarized matrix, while leaving the downloaded source in data/raw untouched.
dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)
matrix_path <- "data/raw/GSE5406_series_matrix.txt.gz"
manifest_path <- "results/tables/GSE5406_sample_manifest.csv"
stopifnot(file.exists(matrix_path), file.exists(manifest_path))

# Read GEO's processed matrix block and retain its original RMA values without
# normalization or log transformation.
geo_connection <- gzfile(matrix_path, open = "rt")
geo_lines <- readLines(geo_connection, warn = FALSE)
close(geo_connection)
table_start <- which(geo_lines == "!series_matrix_table_begin")
table_end <- which(geo_lines == "!series_matrix_table_end")
stopifnot(length(table_start) == 1L, length(table_end) == 1L)
expression_tbl <- readr::read_tsv(
  I(paste(geo_lines[(table_start + 1L):(table_end - 1L)], collapse = "\n")),
  show_col_types = FALSE,
  progress = FALSE,
  name_repair = "minimal"
)
probe_ids <- as.character(expression_tbl[[1]])
sample_ids_all <- names(expression_tbl)[-1]
expression_all <- as.matrix(expression_tbl[, -1, drop = FALSE])
storage.mode(expression_all) <- "double"
rownames(expression_all) <- probe_ids
stopifnot(
  nrow(expression_all) == 22283L,
  ncol(expression_all) == 210L,
  !anyNA(probe_ids), !anyDuplicated(probe_ids),
  !anyDuplicated(sample_ids_all), all(is.finite(expression_all))
)

# Select the user-approved cohort by accession and retain all 86 DCM and 16
# non-failing samples; this is the only expression subset used downstream.
manifest <- readr::read_csv(manifest_path, show_col_types = FALSE)
eligible_metadata <- manifest %>%
  filter(
    inclusion_status == "included",
    verified_group %in% c("non-failing", "idiopathic DCM")
  ) %>%
  mutate(verified_group = factor(
    verified_group,
    levels = c("non-failing", "idiopathic DCM")
  )) %>%
  dplyr::slice(match(sample_ids_all[sample_ids_all %in% geo_accession], geo_accession))
stopifnot(
  nrow(manifest) == 210L,
  !anyDuplicated(manifest$geo_accession),
  setequal(sample_ids_all, manifest$geo_accession),
  nrow(eligible_metadata) == 102L,
  sum(eligible_metadata$verified_group == "idiopathic DCM") == 86L,
  sum(eligible_metadata$verified_group == "non-failing") == 16L,
  all(eligible_metadata$inclusion_status == "included"),
  !anyNA(eligible_metadata$verified_group)
)
eligible_ids <- eligible_metadata$geo_accession
expression <- expression_all[, eligible_ids, drop = FALSE]
stopifnot(identical(colnames(expression), eligible_ids), ncol(expression) == 102L)

# Query the GPL96 Bioconductor annotation package using probe-set IDs and keep
# all returned mapping rows so unmapped and multi-Entrez cases remain auditable.
raw_probe_mapping <- AnnotationDbi::select(
  hgu133a.db,
  keys = probe_ids,
  keytype = "PROBEID",
  columns = "ENTREZID"
) %>%
  as_tibble() %>%
  mutate(
    PROBEID = as.character(PROBEID),
    ENTREZID = as.character(ENTREZID)
  )
probe_mapping_summary <- raw_probe_mapping %>%
  group_by(PROBEID) %>%
  summarize(
    entrez_ids = list(sort(unique(ENTREZID[!is.na(ENTREZID) & nzchar(ENTREZID)]))),
    .groups = "drop"
  ) %>%
  mutate(n_entrez = map_int(entrez_ids, length))

# Classify every platform probe by the number of non-missing Entrez mappings;
# only probes with exactly one Entrez ID may contribute to gene summaries.
probe_status <- probe_mapping_summary %>%
  transmute(
    PROBEID,
    n_entrez,
    mapping_status = case_when(
      n_entrez == 0L ~ "unmapped_entrez",
      n_entrez == 1L ~ "unique_entrez",
      n_entrez > 1L ~ "ambiguous_multiple_entrez"
    ),
    ENTREZID = map_chr(entrez_ids, ~ if (length(.x) == 1L) .x[[1]] else NA_character_)
  )
stopifnot(
  nrow(probe_status) == length(probe_ids),
  !anyDuplicated(probe_status$PROBEID),
  setequal(probe_status$PROBEID, probe_ids)
)

# Resolve official current gene symbols by Entrez ID and mark missing or
# multiple-symbol cases without changing the Entrez-based tested gene set.
unique_entrez <- sort(unique(stats::na.omit(probe_status$ENTREZID)))
raw_symbol_mapping <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = unique_entrez,
  keytype = "ENTREZID",
  columns = "SYMBOL"
) %>%
  as_tibble() %>%
  mutate(ENTREZID = as.character(ENTREZID), SYMBOL = as.character(SYMBOL))
symbol_status <- raw_symbol_mapping %>%
  group_by(ENTREZID) %>%
  summarize(
    symbols = list(sort(unique(SYMBOL[!is.na(SYMBOL) & nzchar(SYMBOL)]))),
    .groups = "drop"
  ) %>%
  mutate(
    n_symbols = map_int(symbols, length),
    official_symbol = map_chr(symbols, ~ if (length(.x) == 1L) .x[[1]] else NA_character_),
    symbol_status = case_when(
      n_symbols == 0L ~ "missing_official_symbol",
      n_symbols == 1L ~ "unique_official_symbol",
      n_symbols > 1L ~ "ambiguous_official_symbol"
    )
  ) %>%
  dplyr::select(ENTREZID, official_symbol, n_symbols, symbol_status)

# Save a complete probe-to-gene record and a separate exclusion table, including
# every unmapped or ambiguous probe and the reason it cannot enter analysis.
probe_mapping <- raw_probe_mapping %>%
  left_join(probe_status, by = "PROBEID", suffix = c("_raw", "")) %>%
  left_join(symbol_status, by = "ENTREZID") %>%
  arrange(PROBEID, ENTREZID_raw)
mapping_exclusions <- probe_status %>%
  filter(mapping_status != "unique_entrez") %>%
  transmute(
    probe_id = PROBEID,
    mapping_status,
    exclusion_reason = case_when(
      mapping_status == "unmapped_entrez" ~ "No non-missing Entrez Gene ID in hgu133a.db",
      mapping_status == "ambiguous_multiple_entrez" ~ "Probe maps to more than one Entrez Gene ID",
      TRUE ~ "Unexpected mapping status"
    )
  ) %>%
  arrange(probe_id)
readr::write_csv(probe_mapping, "results/tables/GSE5406_probe_to_gene_mapping.csv", na = "")
readr::write_csv(mapping_exclusions, "results/tables/GSE5406_probe_mapping_exclusions.csv", na = "")

# Average unchanged RMA values across uniquely mapped probe sets for each
# Entrez Gene ID; no expression filter is applied before the planned limma fit.
unique_probe_map <- probe_status %>%
  filter(mapping_status == "unique_entrez") %>%
  arrange(PROBEID)
probe_expression <- expression[unique_probe_map$PROBEID, , drop = FALSE]
gene_expression <- limma::avereps(probe_expression, ID = unique_probe_map$ENTREZID)
gene_expression <- as.matrix(gene_expression)
storage.mode(gene_expression) <- "double"
stopifnot(
  !anyDuplicated(rownames(gene_expression)),
  all(is.finite(gene_expression)),
  identical(colnames(gene_expression), eligible_ids),
  nrow(gene_expression) == length(unique(unique_probe_map$ENTREZID))
)

# Preserve the tested gene matrix and a per-gene probe count for transparent
# reproduction of the eventual all-gene limma result table.
gene_probe_counts <- unique_probe_map %>%
  count(ENTREZID, name = "n_probe_sets") %>%
  arrange(as.integer(ENTREZID)) %>%
  left_join(symbol_status, by = "ENTREZID")
gene_annotation <- gene_probe_counts %>%
  dplyr::select(ENTREZID, official_symbol, n_probe_sets, n_symbols, symbol_status)
saveRDS(gene_expression, "results/tables/GSE5406_gene_level_expression.rds")
readr::write_csv(gene_annotation, "results/tables/GSE5406_gene_level_annotation.csv", na = "")

# Build and verify the proposed reference-coded design and positive contrast,
# but do not call lmFit or eBayes until the user confirms this model.
model_metadata <- eligible_metadata %>%
  mutate(
    model_group = factor(
      as.character(verified_group),
      levels = c("non-failing", "idiopathic DCM"),
      labels = c("non_failing", "idiopathic_DCM")
    )
  ) %>%
  arrange(match(geo_accession, colnames(gene_expression)))
design <- stats::model.matrix(~ model_group, data = model_metadata)
contrast_formula <- "model_groupidiopathic_DCM"
contrast_matrix <- limma::makeContrasts(
  DCM_vs_non_failing = model_groupidiopathic_DCM,
  levels = design
)
stopifnot(
  identical(model_metadata$geo_accession, colnames(gene_expression)),
  identical(colnames(design), c("(Intercept)", contrast_formula)),
  identical(as.numeric(contrast_matrix[, 1]), c(0, 1)),
  qr(design)$rank == ncol(design),
  nrow(design) == 102L
)

# Record mapping coverage, genes available for testing, NPPB annotation and
# group means, and the proposed model dimensions without fitting limma.
nppb_entrez <- "4879"
nppb_annotation <- gene_annotation %>% filter(ENTREZID == nppb_entrez)
stopifnot(nrow(nppb_annotation) == 1L, nppb_annotation$official_symbol == "NPPB")
nppb_group_means <- tibble::tibble(
  ENTREZID = nppb_entrez,
  non_failing_mean = mean(gene_expression[nppb_entrez, model_metadata$verified_group == "non-failing"]),
  idiopathic_dcm_mean = mean(gene_expression[nppb_entrez, model_metadata$verified_group == "idiopathic DCM"])
)
mapping_audit <- tibble::tibble(
  platform = "GPL96",
  probe_annotation_package = "hgu133a.db",
  probe_annotation_version = as.character(packageVersion("hgu133a.db")),
  symbol_annotation_package = "org.Hs.eg.db",
  symbol_annotation_version = as.character(packageVersion("org.Hs.eg.db")),
  input_probe_sets = length(probe_ids),
  uniquely_mapped_probe_sets = sum(probe_status$mapping_status == "unique_entrez"),
  unmapped_probe_sets = sum(probe_status$mapping_status == "unmapped_entrez"),
  ambiguous_probe_sets = sum(probe_status$mapping_status == "ambiguous_multiple_entrez"),
  unique_entrez_genes_summarized = nrow(gene_expression),
  genes_with_unique_official_symbol = sum(gene_annotation$symbol_status == "unique_official_symbol"),
  genes_with_missing_or_ambiguous_symbol = sum(gene_annotation$symbol_status != "unique_official_symbol"),
  genes_entering_testing_no_expression_filter = nrow(gene_expression),
  included_samples = ncol(gene_expression),
  dcm_samples = sum(model_metadata$verified_group == "idiopathic DCM"),
  non_failing_samples = sum(model_metadata$verified_group == "non-failing"),
  design_columns = paste(colnames(design), collapse = ";"),
  reference_group = "non-failing",
  contrast_definition = "idiopathic DCM minus non-failing"
)
readr::write_csv(mapping_audit, "results/tables/GSE5406_mapping_audit.csv", na = "")
readr::write_csv(nppb_group_means, "results/tables/GSE5406_NPPB_prefit_check.csv", na = "")

# Print concise preparation checks for review before the user approves limma fit.
print(mapping_audit)
print(nppb_annotation)
print(nppb_group_means)
cat("Preparation complete; no limma model has been fitted.\n")
