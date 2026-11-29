# Stage 2 for GSE42955: confirm the supplied expression scale, then produce
# the approved QC figures and outlier review using only eligible DCM and control samples.

# Use tidyverse tools for manifest reconciliation, summaries, and plotting.
suppressPackageStartupMessages(library(tidyverse))

# Use pheatmap for the sample-by-sample correlation visualization.
suppressPackageStartupMessages(library(pheatmap))

# Point to the Stage 1 source and manifest; all writes below are derived results.
matrix_path <- "data/raw/GSE42955_series_matrix.txt.gz"
manifest_path <- "results/tables/GSE42955_sample_manifest.csv"
source_record_path <- "results/tables/GSE42955_source_record.csv"
stopifnot(file.exists(matrix_path), file.exists(manifest_path), file.exists(source_record_path))

# Create result directories without touching the immutable raw GEO download.
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)
dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)

# Read the GEO series matrix once so processing notes and the processed values
# are verified directly against the same submitted source.
geo_connection <- gzfile(matrix_path, open = "rt")
geo_lines <- readLines(geo_connection, warn = FALSE)
close(geo_connection)
stopifnot(length(geo_lines) > 0L)

# Capture the sample-level processing description as evidence for RMA and log2.
processing_lines <- stringr::str_subset(geo_lines, "^!Sample_data_processing\\t")
stopifnot(length(processing_lines) == 2L)
processing_records <- purrr::map(processing_lines, ~ readr::read_tsv(
  I(.x),
  col_names = FALSE,
  show_col_types = FALSE,
  progress = FALSE,
  name_repair = "minimal"
))
processing_values <- purrr::map(
  processing_records,
  ~ as.character(unlist(.x[1, -1], use.names = FALSE))
) %>%
  unlist(use.names = FALSE) %>%
  unique()
stopifnot(length(processing_values) == 2L)
processing_text <- paste(
  paste0("!Sample_data_processing: ", processing_values),
  collapse = " | "
)
processing_text_lower <- stringr::str_to_lower(processing_text)
stopifnot(
  stringr::str_detect(processing_text_lower, "rma"),
  stringr::str_detect(processing_text_lower, "log 2")
)

# Parse the tabular expression block while preserving GEO accession column names.
table_start <- which(geo_lines == "!series_matrix_table_begin")
table_end <- which(geo_lines == "!series_matrix_table_end")
stopifnot(length(table_start) == 1L, length(table_end) == 1L, table_end > table_start)
table_text <- paste(geo_lines[(table_start + 1L):(table_end - 1L)], collapse = "\n")
expression_tbl <- readr::read_tsv(
  I(table_text),
  show_col_types = FALSE,
  progress = FALSE,
  name_repair = "minimal"
)
feature_ids <- as.character(expression_tbl[[1]])
all_sample_ids <- names(expression_tbl)[-1]
full_expression_matrix <- as.matrix(expression_tbl[, -1, drop = FALSE])
storage.mode(full_expression_matrix) <- "double"
rownames(full_expression_matrix) <- feature_ids
stopifnot(
  nrow(full_expression_matrix) == 33297L,
  ncol(full_expression_matrix) == 29L,
  !anyNA(feature_ids), !anyDuplicated(feature_ids),
  !anyDuplicated(all_sample_ids),
  all(is.finite(full_expression_matrix))
)

# Reconcile all 29 matrix columns with the full Stage 1 manifest and preserve
# the predeclared exclusion of the 12 ischemic cardiomyopathy samples.
manifest <- readr::read_csv(manifest_path, show_col_types = FALSE)
stopifnot(
  nrow(manifest) == 29L,
  !anyDuplicated(manifest$geo_accession),
  setequal(all_sample_ids, manifest$geo_accession),
  all(c("inclusion_status", "exclusion_reason") %in% names(manifest))
)
all_metadata <- manifest %>%
  select(geo_accession, title, verified_group, inclusion_status, exclusion_reason) %>%
  slice(match(all_sample_ids, geo_accession))
stopifnot(
  identical(all_metadata$geo_accession, all_sample_ids),
  !anyNA(all_metadata$verified_group),
  sum(all_metadata$verified_group == "DCM" & all_metadata$inclusion_status == "included") == 12L,
  sum(all_metadata$verified_group == "control" & all_metadata$inclusion_status == "included") == 5L,
  sum(all_metadata$verified_group == "ischemic cardiomyopathy" & all_metadata$inclusion_status == "excluded") == 12L,
  all(nzchar(all_metadata$exclusion_reason[
    all_metadata$verified_group == "ischemic cardiomyopathy"
  ]))
)
manifest_group_counts <- all_metadata %>%
  count(verified_group, inclusion_status, name = "n")

# Summarize the full submitted matrix range and quantiles to check that the
# processed values are consistent with RMA summarized log2 expression.
scale_quantiles <- stats::quantile(
  as.vector(full_expression_matrix),
  probs = c(0, 0.01, 0.25, 0.5, 0.75, 0.99, 1),
  names = FALSE,
  type = 7
)
scale_check <- tibble::tibble(
  accession = "GSE42955",
  source_processing_note = processing_text,
  matrix_features = nrow(full_expression_matrix),
  matrix_samples = ncol(full_expression_matrix),
  value_min = scale_quantiles[[1]],
  value_p01 = scale_quantiles[[2]],
  value_q1 = scale_quantiles[[3]],
  value_median = scale_quantiles[[4]],
  value_q3 = scale_quantiles[[5]],
  value_p99 = scale_quantiles[[6]],
  value_max = scale_quantiles[[7]],
  inferred_scale = "RMA summarized log2 expression; retained as supplied, no extra log transform"
)
readr::write_csv(scale_check, "results/tables/GSE42955_expression_scale_check.csv")

# Select exactly the manifest-included DCM and controls; the 12 ICM samples stay
# in the manifest and full matrix but are excluded from every Stage 2 QC figure.
eligible_sample_ids <- all_metadata %>%
  filter(inclusion_status == "included", verified_group %in% c("control", "DCM")) %>%
  pull(geo_accession)
sample_ids <- eligible_sample_ids
sample_metadata <- all_metadata %>%
  filter(geo_accession %in% sample_ids) %>%
  mutate(verified_group = factor(verified_group, levels = c("control", "DCM"))) %>%
  slice(match(sample_ids, geo_accession))
expression_matrix <- full_expression_matrix[, sample_ids, drop = FALSE]
stopifnot(
  length(sample_ids) == 17L,
  sum(sample_metadata$verified_group == "DCM") == 12L,
  sum(sample_metadata$verified_group == "control") == 5L,
  identical(sample_metadata$geo_accession, sample_ids),
  ncol(expression_matrix) == 17L,
  all(sample_metadata$inclusion_status == "included"),
  !any(sample_metadata$geo_accession %in%
         all_metadata$geo_accession[all_metadata$verified_group == "ischemic cardiomyopathy"])
)

# Calculate each eligible sample's distribution summaries for boxplots and
# review; these values cover all 33,297 supplied probe sets without transformation.
sample_distribution <- purrr::map_dfr(seq_along(sample_ids), function(index) {
  values <- expression_matrix[, index]
  quartiles <- stats::quantile(values, c(0.25, 0.5, 0.75), names = FALSE)
  lower_fence <- quartiles[[1]] - 1.5 * (quartiles[[3]] - quartiles[[1]])
  upper_fence <- quartiles[[3]] + 1.5 * (quartiles[[3]] - quartiles[[1]])
  tibble::tibble(
    geo_accession = sample_ids[[index]],
    sample_median = quartiles[[2]],
    sample_q1 = quartiles[[1]],
    sample_q3 = quartiles[[3]],
    sample_iqr = quartiles[[3]] - quartiles[[1]],
    whisker_low = min(values[values >= lower_fence]),
    whisker_high = max(values[values <= upper_fence])
  )
}) %>%
  left_join(sample_metadata, by = "geo_accession")
stopifnot(nrow(sample_distribution) == 17L, !anyNA(sample_distribution$verified_group))

# Order accession labels consistently within diagnosis and draw boxplots for all
# eligible samples so shifts or unusual distribution shapes are easy to review.
sample_distribution <- sample_distribution %>%
  arrange(verified_group, geo_accession) %>%
  mutate(geo_accession = factor(geo_accession, levels = geo_accession))
boxplot_figure <- ggplot2::ggplot(
  sample_distribution,
  ggplot2::aes(
    x = geo_accession,
    ymin = whisker_low,
    lower = sample_q1,
    middle = sample_median,
    upper = sample_q3,
    ymax = whisker_high,
    fill = verified_group
  )
) +
  ggplot2::geom_boxplot(stat = "identity", width = 0.72, outlier.shape = NA) +
  ggplot2::facet_grid(. ~ verified_group, scales = "free_x", space = "free_x") +
  ggplot2::scale_fill_brewer(palette = "Set2", guide = "none") +
  ggplot2::labs(
    title = "GSE42955 sample expression distributions",
    subtitle = "17 eligible samples (12 DCM, 5 controls); summaries span 33,297 GPL6244 probe sets",
    x = "GEO sample accession",
    y = "RMA expression (log2 scale)"
  ) +
  ggplot2::theme_bw(base_size = 10) +
  ggplot2::theme(
    axis.text.x = ggplot2::element_text(angle = 90, vjust = 0.5, hjust = 1, size = 7),
    strip.text = ggplot2::element_text(face = "bold")
  )
ggplot2::ggsave(
  "results/figures/GSE42955_expression_boxplots.png",
  boxplot_figure,
  width = 12,
  height = 7,
  dpi = 220
)

# Calculate per-sample density curves over one shared expression grid, then
# average curves within group so the two plotted profiles are directly comparable.
density_from <- min(expression_matrix)
density_to <- max(expression_matrix)
density_curves <- purrr::map_dfr(seq_along(sample_ids), function(index) {
  density_result <- stats::density(
    expression_matrix[, index],
    n = 512L,
    from = density_from,
    to = density_to
  )
  tibble::tibble(
    geo_accession = sample_ids[[index]],
    expression = density_result$x,
    density = density_result$y
  )
}) %>%
  left_join(sample_metadata, by = "geo_accession")
group_density <- density_curves %>%
  group_by(verified_group, expression) %>%
  summarize(density = mean(density), .groups = "drop")
density_figure <- ggplot2::ggplot(
  group_density,
  ggplot2::aes(x = expression, y = density, color = verified_group)
) +
  ggplot2::geom_line(linewidth = 1.05) +
  ggplot2::facet_wrap(~verified_group, ncol = 1) +
  ggplot2::scale_color_brewer(palette = "Set2") +
  ggplot2::labs(
    title = "GSE42955 sample expression densities",
    subtitle = "Eligible DCM/control samples only; group curves summarize supplied RMA values",
    x = "RMA expression (log2 scale)",
    y = "Mean sample density",
    color = "Verified group"
  ) +
  ggplot2::theme_bw(base_size = 11) +
  ggplot2::theme(legend.position = "none")
ggplot2::ggsave(
  "results/figures/GSE42955_expression_densities.png",
  density_figure,
  width = 9,
  height = 7,
  dpi = 220
)

# Run PCA on centered, unscaled eligible sample profiles across all probe sets;
# no additional normalization or transformation is introduced.
pca_fit <- stats::prcomp(t(expression_matrix), center = TRUE, scale. = FALSE, rank. = 10L)
pca_total_variance <- sum(apply(expression_matrix, 1, stats::var))
pca_variance <- (pca_fit$sdev ^ 2) / pca_total_variance
pca_scores <- as.data.frame(pca_fit$x[, 1:2, drop = FALSE]) %>%
  tibble::rownames_to_column("geo_accession") %>%
  as_tibble() %>%
  left_join(sample_metadata, by = "geo_accession")
stopifnot(nrow(pca_scores) == 17L, !anyNA(pca_scores$verified_group))

# Label all 17 PCA points so potential separation and unusual profiles remain
# traceable to the complete sample manifest and correlation review table.
pca_figure <- ggplot2::ggplot(
  pca_scores,
  ggplot2::aes(x = PC1, y = PC2, color = verified_group)
) +
  ggplot2::geom_point(size = 2.8, alpha = 0.9) +
  ggrepel::geom_text_repel(
    ggplot2::aes(label = geo_accession),
    size = 2.6,
    max.overlaps = Inf,
    min.segment.length = 0,
    seed = 42955
  ) +
  ggplot2::scale_color_brewer(palette = "Set2") +
  ggplot2::labs(
    title = "GSE42955 PCA of eligible samples across processed probe sets",
    subtitle = "17 eligible samples colored and labeled by verified group",
    x = paste0("PC1 (", scales::percent(pca_variance[[1]], accuracy = 0.1), ")"),
    y = paste0("PC2 (", scales::percent(pca_variance[[2]], accuracy = 0.1), ")"),
    color = "Verified group"
  ) +
  ggplot2::theme_bw(base_size = 11) +
  ggplot2::theme(legend.position = "bottom")
ggplot2::ggsave(
  "results/figures/GSE42955_PCA.png",
  pca_figure,
  width = 10,
  height = 8,
  dpi = 220
)

# Calculate the eligible-sample Pearson correlation matrix and verify all
# 17 accessions are present with a unit diagonal.
sample_correlation <- stats::cor(expression_matrix, method = "pearson")
stopifnot(
  identical(rownames(sample_correlation), sample_ids),
  identical(colnames(sample_correlation), sample_ids),
  all(is.finite(sample_correlation)),
  max(abs(diag(sample_correlation) - 1)) < 1e-12
)
group_annotation <- data.frame(
  verified_group = sample_metadata$verified_group,
  row.names = sample_ids
)
group_palette <- c("control" = "#66C2A5", "DCM" = "#FC8D62")
correlation_colors <- grDevices::colorRampPalette(c("#313695", "#FFFFBF", "#A50026"))(101)
pheatmap::pheatmap(
  sample_correlation,
  filename = "results/figures/GSE42955_sample_correlation_heatmap.png",
  width = 13.6,
  height = 13.6,
  color = correlation_colors,
  breaks = seq(0.5, 1, length.out = 102),
  annotation_row = group_annotation,
  annotation_col = group_annotation,
  annotation_colors = list(verified_group = group_palette),
  labels_row = sample_ids,
  labels_col = sample_ids,
  show_rownames = TRUE,
  show_colnames = TRUE,
  fontsize = 8,
  border_color = NA,
  clustering_distance_rows = "correlation",
  clustering_distance_cols = "correlation",
  main = "GSE42955 sample Pearson correlations (17 eligible arrays)"
)

# Apply the GSE5406 robust within-group correlation screen; a flag is a review
# prompt only and does not remove any eligible sample from the figures or table.
correlation_long <- as.data.frame(as.table(sample_correlation)) %>%
  as_tibble() %>%
  rename(sample_a = Var1, sample_b = Var2, correlation = Freq) %>%
  filter(sample_a != sample_b) %>%
  left_join(sample_metadata %>% select(geo_accession, group_a = verified_group),
            by = c("sample_a" = "geo_accession")) %>%
  left_join(sample_metadata %>% select(geo_accession, group_b = verified_group),
            by = c("sample_b" = "geo_accession")) %>%
  filter(group_a == group_b)
within_group_similarity <- correlation_long %>%
  group_by(sample_a) %>%
  summarize(
    n_same_group_peers = n(),
    median_same_group_correlation = median(correlation),
    .groups = "drop"
  ) %>%
  rename(geo_accession = sample_a) %>%
  left_join(sample_metadata, by = "geo_accession")
correlation_thresholds <- within_group_similarity %>%
  group_by(verified_group) %>%
  summarize(
    group_median_correlation = median(median_same_group_correlation),
    group_scaled_mad = stats::mad(median_same_group_correlation, constant = 1.4826),
    review_threshold = group_median_correlation - 3 * group_scaled_mad,
    .groups = "drop"
  )

# Combine sample distribution metrics and correlation thresholds in one review
# table while retaining all 17 samples and marking flags without exclusions.
group_sizes <- sample_metadata %>% count(verified_group, name = "group_size")
qc_review <- sample_distribution %>%
  mutate(geo_accession = as.character(geo_accession)) %>%
  left_join(within_group_similarity %>%
              select(geo_accession, n_same_group_peers, median_same_group_correlation),
            by = "geo_accession") %>%
  left_join(correlation_thresholds, by = "verified_group") %>%
  left_join(group_sizes, by = "verified_group") %>%
  mutate(
    potential_outlier_review = median_same_group_correlation < review_threshold,
    review_basis = if_else(
      potential_outlier_review,
      "Within-group median Pearson correlation is below group median minus 3 scaled MADs",
      "No robust lower-tail within-group correlation flag"
    )
  ) %>%
  arrange(desc(potential_outlier_review), median_same_group_correlation)
stopifnot(
  nrow(qc_review) == 17L,
  !anyNA(qc_review$median_same_group_correlation),
  all(qc_review$n_same_group_peers == qc_review$group_size - 1L),
  setequal(qc_review$geo_accession, sample_ids),
  all(qc_review$inclusion_status == "included"),
  !any(qc_review$verified_group == "ischemic cardiomyopathy")
)
readr::write_csv(qc_review, "results/tables/GSE42955_QC_outlier_review.csv")

# Verify all planned figures exist and are non-empty, and confirm the raw input
# still has the Stage 1 SHA-256 recorded before Stage 2 began.
figure_paths <- c(
  "results/figures/GSE42955_expression_boxplots.png",
  "results/figures/GSE42955_expression_densities.png",
  "results/figures/GSE42955_PCA.png",
  "results/figures/GSE42955_sample_correlation_heatmap.png"
)
source_record <- readr::read_csv(source_record_path, show_col_types = FALSE)
stopifnot(
  all(file.exists(figure_paths)),
  all(file.info(figure_paths)$size > 0),
  identical(unname(digest::digest(file = matrix_path, algo = "sha256")), source_record$sha256[[1]])
)

# Print compact scale, roster, PCA, threshold, outlier, and artifact checks for review.
print(scale_check)
print(manifest_group_counts)
print(sample_metadata %>% count(verified_group, inclusion_status, name = "n"))
print(tibble::tibble(
  principal_component = c("PC1", "PC2"),
  variance_explained = pca_variance[1:2]
))
print(correlation_thresholds)
print(qc_review %>% filter(potential_outlier_review) %>%
        select(geo_accession, verified_group, median_same_group_correlation, review_threshold))
print(tibble::tibble(figure = figure_paths, bytes = file.info(figure_paths)$size))
cat(
  "Stage 2 checks passed: full 29-sample manifest retained; QC uses exactly 12 DCM + 5 controls; ",
  sum(qc_review$potential_outlier_review),
  " samples flagged for review; no additional samples excluded.\n",
  sep = ""
)
