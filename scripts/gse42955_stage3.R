# Stage 3 for GSE42955: map GPL6244 probe sets, average expression by Entrez ID,
# fit the confirmed group-only limma contrast, and write auditable results.

# Add the user package library so shell and notebook R sessions use the same
# installed Bioconductor annotation databases.
user_library <- Sys.getenv("R_LIBS_USER")
if (nzchar(user_library) && dir.exists(user_library)) {
  .libPaths(unique(c(user_library, .libPaths())))
}

# Use tidyverse for checked data joins, result tables, and plotting, and use
# Bioconductor packages for platform-specific annotation and limma analysis.
suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(AnnotationDbi))
suppressPackageStartupMessages(library(hugene10sttranscriptcluster.db))
suppressPackageStartupMessages(library(org.Hs.eg.db))
suppressPackageStartupMessages(library(limma))
suppressPackageStartupMessages(library(ggrepel))

# Define approved inputs and derived output locations without modifying raw data.
matrix_path <- "data/raw/GSE42955_series_matrix.txt.gz"
manifest_path <- "results/tables/GSE42955_sample_manifest.csv"
source_record_path <- "results/tables/GSE42955_source_record.csv"
outlier_path <- "results/tables/GSE42955_QC_outlier_review.csv"
probe_mapping_path <- "results/tables/GSE42955_probe_to_gene_mapping.csv"
mapping_exclusions_path <- "results/tables/GSE42955_probe_mapping_exclusions.csv"
gene_expression_path <- "results/tables/GSE42955_gene_level_expression.rds"
gene_annotation_path <- "results/tables/GSE42955_gene_level_annotation.csv"
mapping_audit_path <- "results/tables/GSE42955_mapping_audit.csv"
result_path <- "results/tables/GSE42955_differential_expression_complete.csv"
nppb_path <- "results/tables/GSE42955_NPPB_limma_check.csv"
audit_path <- "results/tables/GSE42955_differential_expression_audit.csv"
volcano_path <- "results/figures/GSE42955_volcano.png"
stopifnot(
  file.exists(matrix_path), file.exists(manifest_path),
  file.exists(source_record_path), file.exists(outlier_path)
)
dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)

# Read the GEO processed matrix without changing supplied RMA log2 values and
# verify its full roster, feature IDs, finite values, and Stage 1 checksum.
geo_connection <- gzfile(matrix_path, open = "rt")
geo_lines <- readLines(geo_connection, warn = FALSE)
close(geo_connection)
matrix_start <- which(geo_lines == "!series_matrix_table_begin")
matrix_end <- which(geo_lines == "!series_matrix_table_end")
stopifnot(length(matrix_start) == 1L, length(matrix_end) == 1L)
expression_tbl <- readr::read_tsv(
  I(paste(geo_lines[(matrix_start + 1L):(matrix_end - 1L)], collapse = "\n")),
  show_col_types = FALSE,
  progress = FALSE,
  name_repair = "minimal"
)
probe_ids <- as.character(expression_tbl[[1]])
all_sample_ids <- names(expression_tbl)[-1]
expression_all <- as.matrix(expression_tbl[, -1, drop = FALSE])
storage.mode(expression_all) <- "double"
rownames(expression_all) <- probe_ids
source_record <- readr::read_csv(source_record_path, show_col_types = FALSE)
stopifnot(
  nrow(expression_all) == 33297L, ncol(expression_all) == 29L,
  !anyNA(probe_ids), !anyDuplicated(probe_ids),
  !anyDuplicated(all_sample_ids), all(is.finite(expression_all)),
  isTRUE(source_record$matrix_roster_matches_manifest),
  source_record$matrix_feature_rows == nrow(expression_all),
  source_record$matrix_sample_columns == ncol(expression_all),
  identical(unname(digest::digest(file = matrix_path, algo = "sha256")), source_record$sha256)
)

# Select the complete approved DCM/control cohort by accession and verify all
# Stage 2 QC flags remain review-only with the 12 ICM samples excluded.
manifest <- readr::read_csv(manifest_path, show_col_types = FALSE)
outlier_review <- readr::read_csv(outlier_path, show_col_types = FALSE)
stopifnot(
  nrow(manifest) == 29L, !anyDuplicated(manifest$geo_accession),
  setequal(all_sample_ids, manifest$geo_accession),
  sum(manifest$verified_group == "DCM" & manifest$inclusion_status == "included") == 12L,
  sum(manifest$verified_group == "control" & manifest$inclusion_status == "included") == 5L,
  sum(manifest$verified_group == "ischemic cardiomyopathy" & manifest$inclusion_status == "excluded") == 12L,
  nrow(outlier_review) == 17L,
  setequal(outlier_review$geo_accession,
           manifest$geo_accession[manifest$inclusion_status == "included"]),
  all(outlier_review$inclusion_status == "included")
)
sample_ids <- all_sample_ids[all_sample_ids %in% manifest$geo_accession[
  manifest$inclusion_status == "included" & manifest$verified_group %in% c("control", "DCM")
]]
model_metadata <- manifest %>%
  dplyr::filter(geo_accession %in% sample_ids) %>%
  mutate(
    model_group = factor(verified_group, levels = c("control", "DCM")),
    qc_flagged = geo_accession %in% outlier_review$geo_accession[
      outlier_review$potential_outlier_review
    ]
  ) %>%
  dplyr::slice(match(sample_ids, geo_accession))
expression <- expression_all[, sample_ids, drop = FALSE]
stopifnot(
  length(sample_ids) == 17L, ncol(expression) == 17L,
  identical(colnames(expression), model_metadata$geo_accession),
  sum(model_metadata$model_group == "DCM") == 12L,
  sum(model_metadata$model_group == "control") == 5L,
  all(model_metadata$inclusion_status == "included"),
  all(model_metadata$characteristics_ch1 == "gender: male"),
  all(vapply(model_metadata[grep("^characteristics_ch1", names(model_metadata))],
             function(x) dplyr::n_distinct(x) == 1L, logical(1)))
)

# Map every GPL6244 transcript-cluster feature ID using its matching versioned
# Bioconductor database; keep multiple Entrez hits visible for exclusion checks.
stopifnot("PROBEID" %in% AnnotationDbi::keytypes(hugene10sttranscriptcluster.db))
annotation_probe_keys <- AnnotationDbi::keys(
  hugene10sttranscriptcluster.db,
  keytype = "PROBEID"
)
stopifnot(all(probe_ids %in% annotation_probe_keys))
raw_probe_mapping <- suppressMessages(AnnotationDbi::select(
  hugene10sttranscriptcluster.db,
  keys = probe_ids,
  keytype = "PROBEID",
  columns = "ENTREZID"
)) %>%
  as_tibble() %>%
  mutate(PROBEID = as.character(PROBEID), ENTREZID = as.character(ENTREZID))
probe_mapping_summary <- raw_probe_mapping %>%
  group_by(PROBEID) %>%
  summarize(
    entrez_ids = list(sort(unique(ENTREZID[!is.na(ENTREZID) & nzchar(ENTREZID)]))),
    .groups = "drop"
  ) %>%
  mutate(n_entrez = map_int(entrez_ids, length))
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
  setequal(probe_status$PROBEID, probe_ids),
  sum(probe_status$mapping_status == "unique_entrez") +
    sum(probe_status$mapping_status == "unmapped_entrez") +
    sum(probe_status$mapping_status == "ambiguous_multiple_entrez") == length(probe_ids)
)

# Resolve current official symbols by Entrez ID through org.Hs.eg.db, keeping
# Entrez Gene ID as the primary gene key even when a symbol is unavailable.
unique_entrez <- sort(unique(stats::na.omit(probe_status$ENTREZID)))
raw_symbol_mapping <- suppressMessages(AnnotationDbi::select(
  org.Hs.eg.db,
  keys = unique_entrez,
  keytype = "ENTREZID",
  columns = "SYMBOL"
)) %>%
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

# Save full probe mapping and a separate reason-coded exclusion roster so every
# platform feature is accounted for before Entrez-level averaging.
probe_mapping <- raw_probe_mapping %>%
  dplyr::rename(ENTREZID_raw = ENTREZID) %>%
  left_join(probe_status, by = "PROBEID") %>%
  left_join(symbol_status, by = "ENTREZID") %>%
  arrange(PROBEID, ENTREZID_raw)
mapping_exclusions <- probe_status %>%
  dplyr::filter(mapping_status != "unique_entrez") %>%
  transmute(
    probe_id = PROBEID,
    n_entrez,
    mapping_status,
    exclusion_reason = case_when(
      mapping_status == "unmapped_entrez" ~
        "No non-missing Entrez Gene ID in hugene10sttranscriptcluster.db",
      mapping_status == "ambiguous_multiple_entrez" ~
        "GPL6244 probe set maps to more than one Entrez Gene ID",
      TRUE ~ "Unexpected mapping status"
    )
  ) %>%
  arrange(probe_id)
readr::write_csv(probe_mapping, probe_mapping_path, na = "")
readr::write_csv(mapping_exclusions, mapping_exclusions_path, na = "")
stopifnot(
  nrow(mapping_exclusions) == sum(probe_status$mapping_status != "unique_entrez"),
  setequal(mapping_exclusions$probe_id,
           probe_status$PROBEID[probe_status$mapping_status != "unique_entrez"])
)

# Average unchanged RMA log2 values across unambiguous probe sets per Entrez ID;
# do not add an expression filter or exclude any eligible sample.
unique_probe_map <- probe_status %>%
  dplyr::filter(mapping_status == "unique_entrez") %>%
  arrange(PROBEID)
probe_expression <- expression[unique_probe_map$PROBEID, , drop = FALSE]
gene_expression <- limma::avereps(probe_expression, ID = unique_probe_map$ENTREZID)
gene_expression <- as.matrix(gene_expression)
storage.mode(gene_expression) <- "double"
gene_probe_counts <- unique_probe_map %>%
  count(ENTREZID, name = "n_probe_sets") %>%
  arrange(as.integer(ENTREZID)) %>%
  left_join(symbol_status, by = "ENTREZID")
gene_annotation <- gene_probe_counts %>%
  dplyr::select(ENTREZID, official_symbol, n_probe_sets, n_symbols, symbol_status)
stopifnot(
  !anyDuplicated(rownames(gene_expression)), all(is.finite(gene_expression)),
  identical(colnames(gene_expression), sample_ids),
  nrow(gene_expression) == nrow(gene_annotation),
  !anyDuplicated(gene_annotation$ENTREZID),
  setequal(rownames(gene_expression), gene_annotation$ENTREZID),
  sum(gene_annotation$n_probe_sets) == sum(probe_status$mapping_status == "unique_entrez")
)
saveRDS(gene_expression, gene_expression_path)
readr::write_csv(gene_annotation, gene_annotation_path, na = "")

# Check gene and mapping counts plus the NPPB annotation before fitting so the
# tested universe is fully described and independently reproducible.
nppb_annotation <- gene_annotation %>%
  dplyr::filter(ENTREZID == "4879", official_symbol == "NPPB")
stopifnot(nrow(nppb_annotation) == 1L)
mapping_audit <- tibble(
  dataset = "GSE42955",
  platform = "GPL6244",
  probe_annotation_package = "hugene10sttranscriptcluster.db",
  probe_annotation_version = as.character(packageVersion("hugene10sttranscriptcluster.db")),
  symbol_annotation_package = "org.Hs.eg.db",
  symbol_annotation_version = as.character(packageVersion("org.Hs.eg.db")),
  annotation_keytype = "PROBEID",
  input_probe_sets = length(probe_ids),
  uniquely_mapped_probe_sets = sum(probe_status$mapping_status == "unique_entrez"),
  unmapped_probe_sets = sum(probe_status$mapping_status == "unmapped_entrez"),
  ambiguous_probe_sets = sum(probe_status$mapping_status == "ambiguous_multiple_entrez"),
  unique_entrez_genes_summarized = nrow(gene_expression),
  genes_with_unique_official_symbol = sum(gene_annotation$symbol_status == "unique_official_symbol"),
  genes_with_missing_or_ambiguous_symbol = sum(gene_annotation$symbol_status != "unique_official_symbol"),
  genes_entering_testing_no_expression_filter = nrow(gene_expression),
  included_samples = ncol(gene_expression),
  dcm_samples = sum(model_metadata$model_group == "DCM"),
  control_samples = sum(model_metadata$model_group == "control"),
  qc_flagged_samples_retained = sum(model_metadata$qc_flagged),
  reference_group = "control",
  contrast_definition = "DCM minus control"
)
readr::write_csv(mapping_audit, mapping_audit_path, na = "")

# Fit the approved group-only design with control as reference and positive
# log2 fold change interpreted as higher expression in DCM.
design <- stats::model.matrix(~ model_group, data = model_metadata)
colnames(design) <- c("Intercept", "model_groupDCM")
contrast_matrix <- limma::makeContrasts(
  DCM_vs_control = model_groupDCM,
  levels = design
)
stopifnot(
  identical(colnames(design), c("Intercept", "model_groupDCM")),
  nrow(design) == 17L, qr(design)$rank == ncol(design),
  identical(as.numeric(contrast_matrix[, "DCM_vs_control"]), c(0, 1)),
  identical(model_metadata$geo_accession, colnames(gene_expression)),
  sum(model_metadata$model_group == "control") == 5L,
  sum(model_metadata$model_group == "DCM") == 12L
)
fit <- limma::lmFit(gene_expression, design)
fit_contrasted <- limma::contrasts.fit(fit, contrast_matrix)
fit_ebayes <- limma::eBayes(fit_contrasted)
limma_results <- limma::topTable(
  fit_ebayes,
  coef = "DCM_vs_control",
  number = Inf,
  sort.by = "none",
  adjust.method = "BH"
) %>%
  tibble::rownames_to_column("ENTREZID") %>%
  mutate(ENTREZID = as.character(ENTREZID))

# Join every tested Entrez ID to its symbol and probe count, then calculate the
# complete all-gene table and DEG flags from the approved BH and fold-change cutoffs.
complete_results <- limma_results %>%
  left_join(gene_annotation, by = "ENTREZID") %>%
  mutate(
    DEG = adj.P.Val < 0.05 & abs(logFC) >= 1,
    direction = case_when(
      logFC > 0 ~ "higher_in_DCM",
      logFC < 0 ~ "lower_in_DCM",
      TRUE ~ "no_change"
    )
  ) %>%
  dplyr::select(
    ENTREZID, official_symbol, n_probe_sets, logFC, AveExpr, t,
    P.Value, adj.P.Val, B, DEG, direction
  )
stopifnot(
  nrow(complete_results) == nrow(gene_expression),
  !anyDuplicated(complete_results$ENTREZID),
  setequal(complete_results$ENTREZID, rownames(gene_expression)),
  !anyNA(complete_results$P.Value), !anyNA(complete_results$adj.P.Val),
  all(is.finite(complete_results$P.Value)),
  all(complete_results$P.Value >= 0 & complete_results$P.Value <= 1),
  all(complete_results$adj.P.Val >= 0 & complete_results$adj.P.Val <= 1),
  identical(complete_results$DEG,
            complete_results$adj.P.Val < 0.05 & abs(complete_results$logFC) >= 1)
)
readr::write_csv(complete_results, result_path, na = "")

# Re-read the saved complete table and independently recalculate every DEG flag
# so exported results are checked rather than relying only on in-memory values.
exported_results <- readr::read_csv(
  result_path,
  col_types = readr::cols(ENTREZID = readr::col_character(), .default = readr::col_guess()),
  show_col_types = FALSE
)
independent_deg <- exported_results$adj.P.Val < 0.05 & abs(exported_results$logFC) >= 1
stopifnot(
  nrow(exported_results) == nrow(gene_expression),
  !anyDuplicated(exported_results$ENTREZID),
  identical(exported_results$DEG, independent_deg),
  identical(exported_results$ENTREZID, complete_results$ENTREZID)
)

# Extract NPPB by its verified Entrez ID and report group means, effect direction,
# p-values, and threshold status as a separate biological sanity check.
nppb_result <- complete_results %>%
  dplyr::filter(ENTREZID == "4879", official_symbol == "NPPB")
stopifnot(nrow(nppb_result) == 1L)
nppb_check <- tibble(
  dataset = "GSE42955",
  ENTREZID = "4879",
  official_symbol = "NPPB",
  annotation_package = "hugene10sttranscriptcluster.db",
  annotation_version = as.character(packageVersion("hugene10sttranscriptcluster.db")),
  n_control = sum(model_metadata$model_group == "control"),
  n_DCM = sum(model_metadata$model_group == "DCM"),
  mean_control = mean(gene_expression["4879", model_metadata$model_group == "control"]),
  mean_DCM = mean(gene_expression["4879", model_metadata$model_group == "DCM"]),
  logFC_DCM_vs_control = nppb_result$logFC,
  P_value = nppb_result$P.Value,
  BH_adjusted_P_value = nppb_result$adj.P.Val,
  DEG = nppb_result$DEG,
  direction = nppb_result$direction
)
readr::write_csv(nppb_check, nppb_path, na = "")

# Plot every tested gene against the approved significance and effect cutoffs;
# label NPPB to make the biological sanity check visible in the figure.
volcano_data <- complete_results %>%
  mutate(
    neg_log10_BH = -log10(pmax(adj.P.Val, .Machine$double.xmin)),
    significance = if_else(DEG, "DEG", "Other")
  )
volcano <- ggplot(volcano_data, aes(x = logFC, y = neg_log10_BH, color = significance)) +
  geom_point(alpha = 0.65, size = 1.1) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "grey45") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey45") +
  ggrepel::geom_text_repel(
    data = dplyr::filter(volcano_data, ENTREZID == "4879"),
    aes(label = official_symbol),
    color = "black", max.overlaps = Inf, min.segment.length = 0
  ) +
  scale_color_manual(values = c(DEG = "#B2182B", Other = "#8C969F")) +
  labs(
    title = "GSE42955: DCM versus control",
    subtitle = paste0("All ", nrow(complete_results),
                      " tested Entrez genes; BH < 0.05 and |log2FC| >= 1 highlighted"),
    x = "log2 fold change (DCM minus control)",
    y = "-log10 Benjamini-Hochberg adjusted p-value",
    color = NULL
  ) +
  theme_bw(base_size = 12) +
  theme(legend.position = "top")
ggsave(volcano_path, volcano, width = 8, height = 6, dpi = 300, bg = "white")
stopifnot(file.exists(volcano_path), file.info(volcano_path)$size > 0)

# Write a compact audit of the approved model, tested universe, threshold calls,
# output checks, and software versions for reproducibility.
audit <- tibble(
  dataset = "GSE42955",
  eligible_samples = nrow(model_metadata),
  DCM_samples = sum(model_metadata$model_group == "DCM"),
  control_reference_samples = sum(model_metadata$model_group == "control"),
  QC_flagged_samples_retained = sum(model_metadata$qc_flagged),
  additional_QC_exclusions = 0L,
  model = "~ model_group",
  clinical_covariates = "none; all male and available tissue fields are constant",
  reference_group = "control",
  contrast = "DCM minus control",
  design_columns = paste(colnames(design), collapse = ";"),
  design_rank = qr(design)$rank,
  design_columns_count = ncol(design),
  input_probe_sets = length(probe_ids),
  uniquely_mapped_probe_sets = sum(probe_status$mapping_status == "unique_entrez"),
  unmapped_probe_sets = sum(probe_status$mapping_status == "unmapped_entrez"),
  ambiguous_probe_sets = sum(probe_status$mapping_status == "ambiguous_multiple_entrez"),
  genes_tested = nrow(complete_results),
  genes_meeting_BH_and_logFC_thresholds = sum(complete_results$DEG),
  higher_in_DCM = sum(complete_results$DEG & complete_results$logFC > 0),
  lower_in_DCM = sum(complete_results$DEG & complete_results$logFC < 0),
  missing_raw_p_values = sum(is.na(complete_results$P.Value)),
  missing_BH_p_values = sum(is.na(complete_results$adj.P.Val)),
  unique_Entrez_rows = !anyDuplicated(complete_results$ENTREZID),
  independent_DEG_recalculation_matches = identical(exported_results$DEG, independent_deg),
  limma_version = as.character(packageVersion("limma")),
  probe_annotation_version = as.character(packageVersion("hugene10sttranscriptcluster.db")),
  symbol_annotation_version = as.character(packageVersion("org.Hs.eg.db")),
  tidyverse_version = as.character(packageVersion("tidyverse")),
  complete_table = result_path,
  NPPB_check = nppb_path,
  volcano_figure = volcano_path
)
readr::write_csv(audit, audit_path, na = "")
stopifnot(
  all(file.exists(c(probe_mapping_path, mapping_exclusions_path, gene_expression_path,
                    gene_annotation_path, mapping_audit_path, result_path,
                    nppb_path, audit_path, volcano_path))),
  all(file.info(c(probe_mapping_path, mapping_exclusions_path, gene_expression_path,
                  gene_annotation_path, mapping_audit_path, result_path,
                  nppb_path, audit_path, volcano_path))$size > 0)
)

# Print essential Stage 3 verification records so the user can review the
# complete gene test and NPPB result before any consensus analysis is considered.
print(mapping_audit)
print(audit)
print(nppb_check)
cat("Stage 3 complete for GSE42955 only; no consensus analysis was run.\n")
