# GSE5406 Stage 3: fit the user-confirmed limma model and export complete results.

# Add the user package library so this script uses the same installed R packages
# as the live notebook kernel and records their versions in the audit output.
user_library <- Sys.getenv("R_LIBS_USER")
if (nzchar(user_library) && dir.exists(user_library)) {
  .libPaths(unique(c(user_library, .libPaths())))
}

# Use tidyverse for checked metadata joins, result tables, and the volcano plot;
# use limma for the approved gene-wise linear model and empirical Bayes step.
suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(limma))
suppressPackageStartupMessages(library(ggrepel))

# Define the prepared Stage 3 inputs and requested result destinations.
expression_path <- "results/tables/GSE5406_gene_level_expression.rds"
annotation_path <- "results/tables/GSE5406_gene_level_annotation.csv"
manifest_path <- "results/tables/GSE5406_sample_manifest.csv"
result_path <- "results/tables/GSE5406_differential_expression_complete.csv"
nppb_path <- "results/tables/GSE5406_NPPB_limma_check.csv"
audit_path <- "results/tables/GSE5406_differential_expression_audit.csv"
volcano_path <- "results/figures/GSE5406_volcano.png"
stopifnot(file.exists(expression_path), file.exists(annotation_path), file.exists(manifest_path))
dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)

# Load the unchanged RMA gene summaries, annotation, and complete sample manifest.
gene_expression <- readRDS(expression_path)
gene_annotation <- readr::read_csv(annotation_path, show_col_types = FALSE) %>%
  mutate(ENTREZID = as.character(ENTREZID))
manifest <- readr::read_csv(manifest_path, show_col_types = FALSE)
stopifnot(
  is.matrix(gene_expression), nrow(gene_expression) == 12650L,
  ncol(gene_expression) == 102L, all(is.finite(gene_expression)),
  !anyDuplicated(rownames(gene_expression)), !anyDuplicated(colnames(gene_expression)),
  nrow(gene_annotation) == nrow(gene_expression),
  !anyDuplicated(gene_annotation$ENTREZID),
  setequal(rownames(gene_expression), gene_annotation$ENTREZID),
  nrow(manifest) == 210L, !anyDuplicated(manifest$geo_accession)
)

# Select exactly the Stage 2-approved cohort by accession and verify that all
# 86 idiopathic DCM and 16 non-failing samples remain included in the fit.
model_metadata <- manifest %>%
  filter(
    inclusion_status == "included",
    verified_group %in% c("non-failing", "idiopathic DCM")
  ) %>%
  mutate(model_group = factor(
    verified_group,
    levels = c("non-failing", "idiopathic DCM"),
    labels = c("non_failing", "idiopathic_DCM")
  )) %>%
  dplyr::slice(match(colnames(gene_expression), geo_accession))
stopifnot(
  nrow(model_metadata) == 102L,
  identical(model_metadata$geo_accession, colnames(gene_expression)),
  sum(model_metadata$model_group == "idiopathic_DCM") == 86L,
  sum(model_metadata$model_group == "non_failing") == 16L,
  !anyNA(model_metadata$model_group)
)

# Define non-failing as the reference in the factor and model formula; the
# idiopathic_DCM coefficient is therefore the DCM-minus-control log2 fold change.
design <- stats::model.matrix(~ model_group, data = model_metadata)
# Give the intercept a concise syntactic name so makeContrasts needs no renaming.
colnames(design) <- c("Intercept", "model_groupidiopathic_DCM")
contrast_matrix <- limma::makeContrasts(
  DCM_vs_non_failing = model_groupidiopathic_DCM,
  levels = design
)
stopifnot(
  identical(colnames(design), c("Intercept", "model_groupidiopathic_DCM")),
  qr(design)$rank == ncol(design), nrow(design) == 102L,
  identical(as.numeric(contrast_matrix[, "DCM_vs_non_failing"]), c(0, 1))
)

# Fit limma with the confirmed contrast and empirical Bayes moderation; no new
# expression transformation, normalization, filtering, or sample exclusion occurs.
fit <- limma::lmFit(gene_expression, design)
fit_contrasted <- limma::contrasts.fit(fit, contrast_matrix)
fit_ebayes <- limma::eBayes(fit_contrasted)
limma_results <- limma::topTable(
  fit_ebayes,
  coef = "DCM_vs_non_failing",
  number = Inf,
  sort.by = "none",
  adjust.method = "BH"
) %>%
  tibble::rownames_to_column("ENTREZID") %>%
  mutate(ENTREZID = as.character(ENTREZID))

# Join each tested Entrez ID to its approved annotation and mark DEGs using the
# plan's strict BH-adjusted p-value and absolute log2 fold-change thresholds.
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
  nrow(complete_results) == 12650L,
  !anyDuplicated(complete_results$ENTREZID),
  setequal(complete_results$ENTREZID, rownames(gene_expression)),
  !anyNA(complete_results$P.Value), !anyNA(complete_results$adj.P.Val),
  all(is.finite(complete_results$P.Value)),
  all(complete_results$P.Value >= 0 & complete_results$P.Value <= 1),
  all(complete_results$adj.P.Val >= 0 & complete_results$adj.P.Val <= 1),
  identical(complete_results$DEG, complete_results$adj.P.Val < 0.05 & abs(complete_results$logFC) >= 1)
)
readr::write_csv(complete_results, result_path, na = "")

# Extract NPPB by its Entrez ID as a separate biological sanity check and report
# its group means, model estimate, p-values, direction, and threshold status.
nppb_result <- complete_results %>% filter(ENTREZID == "4879", official_symbol == "NPPB")
stopifnot(nrow(nppb_result) == 1L)
nppb_check <- tibble(
  ENTREZID = "4879",
  official_symbol = "NPPB",
  n_non_failing = sum(model_metadata$model_group == "non_failing"),
  n_idiopathic_DCM = sum(model_metadata$model_group == "idiopathic_DCM"),
  mean_non_failing = mean(gene_expression["4879", model_metadata$model_group == "non_failing"]),
  mean_idiopathic_DCM = mean(gene_expression["4879", model_metadata$model_group == "idiopathic_DCM"]),
  logFC_DCM_vs_non_failing = nppb_result$logFC,
  P_value = nppb_result$P.Value,
  BH_adjusted_P_value = nppb_result$adj.P.Val,
  DEG = nppb_result$DEG,
  direction = nppb_result$direction
)
readr::write_csv(nppb_check, nppb_path, na = "")

# Plot all tested genes; label NPPB, indicate the approved DEG cutoffs, and make
# the contrast direction explicit in the title and x-axis label.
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
    data = filter(volcano_data, ENTREZID == "4879"),
    aes(label = official_symbol),
    color = "black", max.overlaps = Inf, min.segment.length = 0
  ) +
  scale_color_manual(values = c(DEG = "#B2182B", Other = "#8C969F")) +
  labs(
    title = "GSE5406: idiopathic DCM versus non-failing controls",
    subtitle = paste0("All ", nrow(complete_results), " tested Entrez genes; BH < 0.05 and |log2FC| >= 1 highlighted"),
    x = "log2 fold change (idiopathic DCM minus non-failing)",
    y = "-log10 Benjamini-Hochberg adjusted p-value",
    color = NULL
  ) +
  theme_bw(base_size = 12) +
  theme(legend.position = "top")
ggsave(volcano_path, volcano, width = 8, height = 6, dpi = 300, bg = "white")
stopifnot(file.exists(volcano_path), file.info(volcano_path)$size > 0)

# Record cohort, tested-gene, model, DEG, package, and output checks in a compact
# audit table so the completed fit can be independently reviewed.
audit <- tibble(
  dataset = "GSE5406",
  eligible_samples = nrow(model_metadata),
  idiopathic_DCM_samples = sum(model_metadata$model_group == "idiopathic_DCM"),
  non_failing_reference_samples = sum(model_metadata$model_group == "non_failing"),
  reference_group = "non-failing",
  contrast = "idiopathic DCM minus non-failing",
  design_columns = paste(colnames(design), collapse = ";"),
  design_rank = qr(design)$rank,
  design_columns_count = ncol(design),
  genes_tested = nrow(complete_results),
  genes_meeting_BH_and_logFC_thresholds = sum(complete_results$DEG),
  missing_raw_p_values = sum(is.na(complete_results$P.Value)),
  missing_BH_p_values = sum(is.na(complete_results$adj.P.Val)),
  result_rows_unique_by_Entrez = !anyDuplicated(complete_results$ENTREZID),
  limma_version = as.character(packageVersion("limma")),
  tidyverse_version = as.character(packageVersion("tidyverse")),
  hgu133a_db_version = as.character(packageVersion("hgu133a.db")),
  org_Hs_eg_db_version = as.character(packageVersion("org.Hs.eg.db")),
  complete_table = result_path,
  volcano_figure = volcano_path
)
readr::write_csv(audit, audit_path, na = "")
stopifnot(file.info(result_path)$size > 0, file.info(nppb_path)$size > 0, file.info(audit_path)$size > 0)

# Print the key verification outputs for review at the Stage 3 stopping point.
print(audit)
print(nppb_check)
cat("Stage 3 limma fit complete for GSE5406 only.\n")
