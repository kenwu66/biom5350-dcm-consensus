# Revised Stage 2 for GSE5406: verify scale on the full supplied matrix, then
# make QC figures/review only for the 86 idiopathic DCM and 16 control samples.

# Use tidyverse tools for sample joins, summaries, plotting, and output tables.
suppressPackageStartupMessages(library(tidyverse))

# Use pheatmap only for the dense sample-by-sample correlation visualization.
suppressPackageStartupMessages(library(pheatmap))

# Keep the full Stage 1 roster for reconciliation, while selecting only the
# user-approved DCM/control cohort for Stage 2 QC summaries and figures.
matrix_path <- "data/raw/GSE5406_series_matrix.txt.gz"
manifest_path <- "results/tables/GSE5406_sample_manifest.csv"
stopifnot(file.exists(matrix_path), file.exists(manifest_path))

# Ensure only derived QC outputs are created, leaving the raw download intact.
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)
dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)

# Read the compressed GEO record once so its processing description and table
# boundaries can be checked against the processed expression matrix.
geo_connection <- gzfile(matrix_path, open = "rt")
geo_lines <- readLines(geo_connection, warn = FALSE)
close(geo_connection)
stopifnot(length(geo_lines) > 0L)

# Extract the submitter's series-level processing note as direct scale evidence.
processing_lines <- stringr::str_subset(
  geo_lines,
  "^!Series_(overall_design|summary|type)\\t"
)
processing_text <- paste(processing_lines, collapse = " | ")
stopifnot(stringr::str_detect(stringr::str_to_lower(processing_text), "rma"))

# Locate the GEO tabular expression block without altering or re-saving raw data.
table_start <- which(geo_lines == "!series_matrix_table_begin")
table_end <- which(geo_lines == "!series_matrix_table_end")
stopifnot(length(table_start) == 1L, length(table_end) == 1L, table_end > table_start)
table_text <- paste(geo_lines[(table_start + 1L):(table_end - 1L)], collapse = "\n")

# Parse the processed matrix with readr so sample columns retain their GEO IDs.
expression_tbl <- readr::read_tsv(
  I(table_text),
  show_col_types = FALSE,
  progress = FALSE,
  name_repair = "minimal"
)
stopifnot(ncol(expression_tbl) == 211L, nrow(expression_tbl) == 22283L)
feature_ids <- as.character(expression_tbl[[1]])
sample_ids <- names(expression_tbl)[-1]
expression_matrix <- as.matrix(expression_tbl[, -1, drop = FALSE])
storage.mode(expression_matrix) <- "double"
rownames(expression_matrix) <- feature_ids
stopifnot(
  !anyNA(feature_ids), !anyDuplicated(feature_ids),
  !anyDuplicated(sample_ids),
  all(is.finite(expression_matrix))
)

# Join labels by accession and verify the complete GEO sample roster and groups.
manifest <- readr::read_csv(manifest_path, show_col_types = FALSE)
stopifnot(
  nrow(manifest) == 210L,
  !anyDuplicated(manifest$geo_accession),
  setequal(sample_ids, manifest$geo_accession),
  all(c("inclusion_status", "exclusion_reason") %in% names(manifest))
)
sample_metadata <- manifest %>%
  select(geo_accession, title, verified_group, inclusion_status, exclusion_reason) %>%
  mutate(verified_group = factor(
    verified_group,
    levels = c("non-failing", "idiopathic DCM", "ischemic cardiomyopathy")
  )) %>%
  slice(match(sample_ids, geo_accession))
stopifnot(
  identical(sample_metadata$geo_accession, sample_ids),
  !anyNA(sample_metadata$verified_group),
  nrow(sample_metadata) == ncol(expression_matrix)
)
manifest_group_counts <- sample_metadata %>%
  count(verified_group, inclusion_status, name = "n")
stopifnot(
  sum(sample_metadata$verified_group == "ischemic cardiomyopathy" &
        sample_metadata$inclusion_status == "excluded") == 108L,
  sum(sample_metadata$verified_group == "idiopathic DCM" &
        sample_metadata$inclusion_status == "included") == 86L,
  sum(sample_metadata$verified_group == "non-failing" &
        sample_metadata$inclusion_status == "included") == 16L,
  all(nzchar(sample_metadata$exclusion_reason[
    sample_metadata$verified_group == "ischemic cardiomyopathy"
  ]))
)

# Summarize the full value range and quantiles to check the RMA log2 scale.
all_values <- as.vector(expression_matrix)
scale_quantiles <- stats::quantile(
  all_values,
  probs = c(0, 0.01, 0.25, 0.5, 0.75, 0.99, 1),
  names = FALSE,
  type = 7
)
scale_check <- tibble::tibble(
  accession = "GSE5406",
  source_processing_note = processing_text,
  matrix_features = nrow(expression_matrix),
  matrix_samples = ncol(expression_matrix),
  value_min = scale_quantiles[[1]],
  value_p01 = scale_quantiles[[2]],
  value_q1 = scale_quantiles[[3]],
  value_median = scale_quantiles[[4]],
  value_q3 = scale_quantiles[[5]],
  value_p99 = scale_quantiles[[6]],
  value_max = scale_quantiles[[7]],
  inferred_scale = "RMA summarized log2 expression; retained as supplied, no extra log transform"
)
readr::write_csv(scale_check, "results/tables/GSE5406_expression_scale_check.csv")

# Select only manifest-included idiopathic DCM and non-failing samples for QC.
# The original expression values are subset by accession without transformation.
eligible_sample_ids <- sample_metadata %>%
  filter(
    inclusion_status == "included",
    verified_group %in% c("non-failing", "idiopathic DCM")
  ) %>%
  pull(geo_accession)
stopifnot(
  length(eligible_sample_ids) == 102L,
  !anyDuplicated(eligible_sample_ids),
  !any(sample_metadata$geo_accession %in% eligible_sample_ids &
         sample_metadata$verified_group == "ischemic cardiomyopathy")
)
sample_ids <- eligible_sample_ids
expression_matrix <- expression_matrix[, sample_ids, drop = FALSE]
sample_metadata <- sample_metadata %>%
  filter(geo_accession %in% sample_ids) %>%
  mutate(verified_group = factor(
    verified_group,
    levels = c("non-failing", "idiopathic DCM")
  )) %>%
  slice(match(sample_ids, geo_accession))
stopifnot(
  identical(sample_metadata$geo_accession, sample_ids),
  ncol(expression_matrix) == 102L,
  nrow(sample_metadata) == 102L,
  all(sample_metadata$inclusion_status == "included"),
  !anyNA(sample_metadata$verified_group)
)

# Compute per-sample distribution summaries for plotting and unusual-intensity
# review using the eligible 102-sample subset only.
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
stopifnot(nrow(sample_distribution) == 102L, !anyNA(sample_distribution$verified_group))

# Order the sample boxplots by verified group and accession so labels are stable.
sample_distribution <- sample_distribution %>%
  arrange(verified_group, geo_accession) %>%
  mutate(geo_accession = factor(geo_accession, levels = geo_accession))

# Draw per-sample distribution summaries without expanding millions of probe
# values into a plotting table; facets and accession labels make groups traceable.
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
    title = "GSE5406 sample expression distributions",
    subtitle = "102 eligible DCM/control samples; summaries span 22,283 GPL96 probe sets",
    x = "GEO sample accession",
    y = "RMA expression (log2 scale)"
  ) +
  ggplot2::theme_bw(base_size = 10) +
  ggplot2::theme(
    axis.text.x = ggplot2::element_text(angle = 90, vjust = 0.5, hjust = 1, size = 5.5),
    strip.text = ggplot2::element_text(face = "bold"),
    panel.spacing = grid::unit(0.8, "lines")
  )
ggplot2::ggsave(
  "results/figures/GSE5406_expression_boxplots.png",
  boxplot_figure,
  width = 20,
  height = 8,
  dpi = 220,
  limitsize = FALSE
)

# Estimate smooth per-sample densities and average them by verified group for
# the eligible DCM/control cohort; values remain the original submitted RMA data.
density_curves <- purrr::map_dfr(seq_along(sample_ids), function(index) {
  density_result <- stats::density(expression_matrix[, index], n = 512L)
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
  ggplot2::geom_line(
    linewidth = 1.05
  ) +
  ggplot2::facet_wrap(~verified_group, ncol = 1) +
  ggplot2::scale_color_brewer(palette = "Set2") +
  ggplot2::labs(
    title = "GSE5406 sample expression densities",
    subtitle = "Eligible DCM/control samples only; group curves use supplied RMA values",
    x = "RMA expression (log2 scale)",
    y = "Density",
    color = "Verified group"
  ) +
  ggplot2::theme_bw(base_size = 11) +
  ggplot2::theme(legend.position = "none")
ggplot2::ggsave(
  "results/figures/GSE5406_expression_densities.png",
  density_figure,
  width = 10,
  height = 6,
  dpi = 220
)

# Ordinate eligible samples on centered supplied expression values across probe
# sets, preserving accession/group joins so points can be reviewed by identity.
pca_fit <- stats::prcomp(t(expression_matrix), center = TRUE, scale. = FALSE, rank. = 10L)
pca_total_variance <- sum(apply(expression_matrix, 1, stats::var))
pca_variance <- (pca_fit$sdev ^ 2) / pca_total_variance
pca_scores <- as.data.frame(pca_fit$x[, 1:2, drop = FALSE]) %>%
  tibble::rownames_to_column("geo_accession") %>%
  as_tibble() %>%
  left_join(sample_metadata, by = "geo_accession")
stopifnot(nrow(pca_scores) == 102L, !anyNA(pca_scores$verified_group))
# Label only the 15 most distant PCA points so their accessions remain legible;
# every sample stays plotted and group-colored, and the review table lists flags.
pca_labels <- pca_scores %>%
  mutate(pca_radius = sqrt(PC1 ^ 2 + PC2 ^ 2)) %>%
  slice_max(pca_radius, n = 15L, with_ties = FALSE)
pca_figure <- ggplot2::ggplot(
  pca_scores,
  ggplot2::aes(x = PC1, y = PC2, color = verified_group)
) +
  ggplot2::geom_point(size = 2.4, alpha = 0.85) +
  ggrepel::geom_text_repel(
    data = pca_labels,
    ggplot2::aes(label = geo_accession),
    size = 2.4,
    max.overlaps = Inf,
    min.segment.length = 0,
    seed = 5406
  ) +
  ggplot2::scale_color_brewer(palette = "Set2") +
  ggplot2::labs(
    title = "GSE5406 PCA of eligible samples across processed probe sets",
    subtitle = "102 eligible samples colored by verified group; labels show the 15 farthest from the origin",
    x = paste0("PC1 (", scales::percent(pca_variance[[1]], accuracy = 0.1), ")"),
    y = paste0("PC2 (", scales::percent(pca_variance[[2]], accuracy = 0.1), ")"),
    color = "Verified group"
  ) +
  ggplot2::theme_bw(base_size = 11) +
  ggplot2::theme(legend.position = "bottom")
ggplot2::ggsave(
  "results/figures/GSE5406_PCA.png",
  pca_figure,
  width = 12,
  height = 9,
  dpi = 220
)

# Calculate pairwise correlations only among eligible samples; annotations and
# labels keep every included accession and verified group visible in the heatmap.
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
group_palette <- c("non-failing" = "#66C2A5", "idiopathic DCM" = "#FC8D62")
correlation_colors <- grDevices::colorRampPalette(c("#313695", "#FFFFBF", "#A50026"))(101)
grDevices::png(
  "results/figures/GSE5406_sample_correlation_heatmap.png",
  width = 4800,
  height = 4800,
  res = 220
)
pheatmap::pheatmap(
  sample_correlation,
  color = correlation_colors,
  breaks = seq(0.5, 1, length.out = 102),
  annotation_row = group_annotation,
  annotation_col = group_annotation,
  annotation_colors = list(verified_group = group_palette),
  labels_row = sample_ids,
  labels_col = sample_ids,
  show_rownames = TRUE,
  show_colnames = TRUE,
  fontsize = 5,
  border_color = NA,
  clustering_distance_rows = "correlation",
  clustering_distance_cols = "correlation",
  main = "GSE5406 sample Pearson correlations (102 eligible arrays)"
)
grDevices::dev.off()

# Summarize same-group sample similarity and flag only lower-tail review
# candidates using a transparent robust within-group rule (3 scaled MADs).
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

# Combine visual-review metrics and robust flags; a flag does not remove or
# alter any of the 102 eligible samples.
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
  nrow(qc_review) == 102L,
  !anyNA(qc_review$median_same_group_correlation),
  all(qc_review$n_same_group_peers == qc_review$group_size - 1L),
  all(qc_review$geo_accession %in% sample_ids)
)
readr::write_csv(qc_review, "results/tables/GSE5406_QC_outlier_review.csv")

# Verify that every planned figure is non-empty and every sample is represented.
figure_paths <- c(
  "results/figures/GSE5406_expression_boxplots.png",
  "results/figures/GSE5406_expression_densities.png",
  "results/figures/GSE5406_PCA.png",
  "results/figures/GSE5406_sample_correlation_heatmap.png"
)
stopifnot(all(file.exists(figure_paths)), all(file.info(figure_paths)$size > 0))
stopifnot(
  nrow(qc_review) == 102L,
  nrow(pca_scores) == 102L,
  nrow(sample_correlation) == 102L,
  setequal(qc_review$geo_accession, eligible_sample_ids),
  !any(qc_review$verified_group == "ischemic cardiomyopathy")
)

# Report compact stage verification for review before any differential testing.
print(scale_check)
print(manifest_group_counts)
print(sample_metadata %>% count(verified_group, inclusion_status, name = "n"))
print(tibble::tibble(
  principal_component = c("PC1", "PC2"),
  variance_explained = pca_variance[1:2]
))
print(correlation_thresholds)
print(qc_review %>% filter(potential_outlier_review))
print(tibble::tibble(figure = figure_paths, bytes = file.info(figure_paths)$size))
cat("Stage 2 checks passed: full 210-sample manifest retained; QC uses exactly 86 DCM + 16 non-failing samples; no additional samples excluded.\n")
