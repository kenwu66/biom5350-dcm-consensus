# DCM consensus differential expression analysis plan

## Status and scope

**Plan status:** Approved by the user on 2026-11-28.

This project will identify genes consistently differentially expressed between DCM and non-failing/control left ventricles in GSE5406 and GSE42955. The approved comparisons are idiopathic DCM versus non-failing hearts in GSE5406 and DCM versus control hearts in GSE42955. Ischemic cardiomyopathy samples are excluded from differential expression analysis.

This approval is for the plan. No expression data are to be downloaded, no analysis notebooks are to be created, and no analyses are to be run until the user asks to proceed. When work proceeds, first complete the sample metadata and clinical-variable review described below and present the proposed sample roster and model before finalizing them.

## Approved study facts and count discrepancy

| Dataset | Platform | GEO sample pool | Planned comparison |
|---|---|---:|---|
| GSE5406 | GPL96, Affymetrix HG-U133A | 210 samples listed in GEO: 108 ischemic, 86 idiopathic, 16 non-failing | Verified idiopathic DCM versus verified non-failing |
| GSE42955 | GPL6244, Affymetrix Human Gene 1.0 ST | 29 samples listed in GEO: 12 DCM, 12 ischemic, 5 control | Verified DCM versus verified control |

The GSE5406 publication abstract reports 196 failing and 16 non-failing samples (212 total), whereas the GEO series lists 210 samples, including 108 ischemic, 86 idiopathic, and 16 non-failing samples. The discrepancy is unresolved. As approved by the user, if it cannot be reconciled from GEO sample records and the publication, use the 210 GEO-listed samples as the available sample pool and document the difference from the original publication. Do not invent identities or group assignments for the two-sample difference. Only sample records verified as idiopathic DCM or non-failing will enter the GSE5406 differential expression comparison; ischemic samples will be excluded.

## Twelve analysis decision areas

### 1. Objective, contrasts, and study independence

- Analyze GSE5406 and GSE42955 separately.
- GSE5406 contrast: idiopathic DCM minus non-failing.
- GSE42955 contrast: DCM minus control.
- Exclude ischemic cardiomyopathy from both differential expression comparisons.
- Do not merge expression matrices or use cross-study batch correction.

**Verification:** Check the contrast labels and sign convention in each notebook. Positive log2 fold change must mean higher expression in the DCM group.

### 2. Sample inventory, manifest, and cohort selection

Create one sample manifest per study, covering **every sample in the original GEO series**, including excluded samples. Each manifest will contain at least the GEO sample accession, verified group, inclusion status, and reason for exclusion. The exact status and reason will be derived from sample records, not guessed. The manifest will distinguish included DCM/control samples from excluded ischemic samples and any record whose group cannot be verified.

Use all 210 GEO-listed GSE5406 records as the available sample pool if the publication discrepancy remains unresolved. Use only verified idiopathic DCM and non-failing records in its comparison. For GSE42955, use only verified DCM and control records in its comparison.

**Verification:** Check accession uniqueness, manifest coverage of the complete GEO series roster, group totals, inclusion totals, and exclusion-reason totals. Stop if any sample is unclassified or the manifest does not reconcile to the GEO roster; resolve it before model fitting.

### 3. Clinical metadata and covariates

Before finalizing either statistical model, inventory available clinical fields across all sample records, including field completeness and group distribution. Do not assume that a field is available for every sample. Present the inventory and proposed covariates for discussion. Include only covariates agreed with the user and supported by the metadata. If a covariate is missing, incomplete, or confounded with group, document the limitation and do not force it into the model.

**Verification:** Report field-level non-missing counts and check that every modeled covariate has usable values for all samples included in that model. Confirm the final design matrix is full rank before fitting.

### 4. Expression source and data provenance

After the user asks to proceed beyond planning, use GEO processed expression matrices for both studies, consistent with the submitters' RMA processing descriptions. GSE5406 raw CEL files are unavailable. Do not substitute another source or reprocess raw files without discussing the change first. Keep source records, accessions, retrieval dates, and file checksums in the analysis record where available. Do not modify files in `data/raw/`.

**Verification:** Record the input source and dimensions. Check that matrix sample columns match GEO sample accessions and the verified manifest, with no missing, duplicate, or unexpected samples. Check expression value ranges and distributions to verify that the input is suitable for limma on a log2 scale.

### 5. Quality control

Produce QC figures for each dataset using the processed matrix. Include sample expression distribution boxplots and density plots, PCA or an equivalent sample-level ordination, and a sample correlation heatmap. Label plots with verified group and sample accession. For the revised GSE5406 Stage 2 requested on 2026-11-28, generate these QC figures and the outlier review table using only the 86 verified idiopathic DCM and 16 non-failing samples. Retain all 210 GEO samples in the manifest, with the 108 ischemic samples marked excluded. Use the supplied RMA values unchanged; do not normalize or transform them further. The same 102-sample cohort is the approved GSE5406 comparison cohort for Stage 3.

Flag unusual samples for review. Do not exclude samples on QC grounds without discussing the evidence and obtaining user agreement.

**Verification:** Check that the plotted sample count equals the Stage 2 eligible cohort (102 for GSE5406), labels are joined by accession, plots have no missing group labels, and all expected QC files are written and readable. Do not exclude any additional samples flagged by QC without discussing the evidence and obtaining user agreement.

### 6. Probe annotation and gene identifiers

Map GPL96 and GPL6244 probe sets to Entrez Gene IDs and official gene symbols using documented, versioned annotation sources. Use Entrez Gene ID as the primary cross-platform matching key. Do not infer a mapping from gene names alone. Exclude probe sets with missing or ambiguous Entrez mappings from analysis and record them separately.

**Verification:** Check mapping coverage, Entrez ID validity, official symbol availability, duplicate and ambiguous probe mappings, and the annotation source/version. Confirm that each retained probe set has exactly one retained Entrez Gene ID.

### 7. Probe-set summarization

Within each dataset, average normalized log2 expression values for probe sets that map unambiguously to the same Entrez Gene ID. Perform this separately for each platform. Save a record of probe sets contributing to each Entrez-level value and a separate list of excluded unmapped or ambiguously mapped probe sets.

**Verification:** Check that each retained Entrez Gene ID occurs once in the summarized expression matrix, values are finite, and the number of summarized genes agrees with the mapping and exclusion records. Report the number of probe sets contributing to each gene where useful.

### 8. Tested gene set and filtering

The tested universe will consist of Entrez Gene IDs with unambiguous mappings and usable summarized expression values. Do not introduce a further expression filter without documenting its rule and discussing it with the user before model fitting. Remove only genes that cannot be tested because their expression values are unusable, and record the reason and count.

**Verification:** Record counts from input probe sets through uniquely mapped probes, summarized genes, and genes entering testing. Check for all-missing, non-finite, or otherwise untestable values and confirm that no unapproved filter was applied.

### 9. Differential expression model

Use limma separately for each dataset. Fit the approved DCM-versus-control contrast, with any additional clinical covariates determined only after the metadata review and user discussion. Use limma's empirical Bayes moderation. Do not fit the final model until sample labels, sample counts, covariates, and the design matrix have passed their verification checks.

**Verification:** Check the design matrix columns and group coding, sample-to-design row correspondence, design rank, contrast vector, and model fit dimensions. Confirm the contrast direction with a named positive-control interpretation: positive log2 fold change means higher in DCM.

### 10. Multiple testing, DEG thresholds, and complete results

Apply Benjamini-Hochberg adjustment within each study. A gene is a DEG in a study when adjusted $p < 0.05$ and $|\log_2FC| \geq 1$. Produce a complete differential expression results table for each study containing **every gene tested**, not only significant genes. Include Entrez Gene ID, official symbol, log2 fold change, raw p-value, adjusted p-value, and other standard limma result fields needed for interpretation.

**Verification:** Check that each complete table has exactly one row per tested Entrez Gene ID, includes non-significant genes, has valid p-values and adjusted p-values, and that every DEG row satisfies both stated thresholds. Independently recalculate the DEG indicator from the exported columns and compare it with the notebook result.

### 11. Consensus DEGs, plots, and NPPB sanity check

A shared DEG must meet the adjusted p-value and fold-change thresholds in both studies and have the same fold-change direction in both. Match studies by Entrez Gene ID and include official symbols. The consensus table will include each study's log2 fold change and adjusted p-value.

Produce a volcano plot for each dataset and highlight the shared, direction-consistent DEGs. Also produce a comparison plot of the two study fold changes to show direction and effect-size agreement.

Use NPPB as a biological sanity check because it is expected to be upregulated in heart failure. Verify its Entrez mapping and report its expression direction, fold change, adjusted p-value, and DEG status separately in both studies. NPPB does not override or alter the DEG thresholds or consensus definition.

**Verification:** Check that consensus IDs occur in both complete results tables, meet both thresholds in both studies, and have matching signs. Check that plotted shared-gene labels match the consensus table. Verify and report NPPB's annotation and status without assuming its result.

### 12. Notebooks, outputs, reproducibility, decisions, and limitations

Create three separate R Jupyter Notebooks when analysis work is authorized:

1. `notebooks/01_GSE5406.ipynb` — sample manifest, dataset QC, annotation and summarization, differential expression, complete tested-gene table, checks, and figures for GSE5406.
2. `notebooks/02_GSE42955.ipynb` — corresponding steps and outputs for GSE42955.
3. `notebooks/03_consensus.ipynb` — import and verify both study result tables, create the consensus table, comparison plots, and shared-DEG checks.

Use an R kernel. Add explanatory comments to every code cell. Each notebook must end with a code cell that calls `sessionInfo()`. Record package versions and analysis decisions in `plan/decision_log.md`; retain session information in the notebook outputs.

Expected generated files:

- Sample manifests for both full GEO series in `results/tables/`.
- Complete per-study differential expression tables in `results/tables/`.
- A separate probe mapping exclusion table for each platform in `results/tables/`.
- A consensus table in `results/tables/`.
- Per-study QC figures and volcano plots, plus consensus comparison plots, in `results/figures/`.
- The three notebooks listed above and a decision log under `plan/`.

Implement an explicit verification check for every analysis step in the notebooks. Checks must confirm inputs, sample and gene counts, mappings, joins, summarization, plots, model design, test results, thresholds, consensus criteria, and output files. Checks should fail clearly when an expected condition is not met; do not silently continue with mismatched samples or identifiers.

The final report will discuss these limitations: different microarray platforms and probe designs; small sample sizes, especially GSE42955's 12 DCM and 5 control samples; potential clinical confounding and incomplete metadata; lack of raw CEL files for GSE5406; and the possibility that averaging probe sets masks probe-specific or transcript-specific expression patterns. Also describe the unresolved publication-versus-GEO GSE5406 count discrepancy if the records do not resolve it.

## Output layout and project constraints

- `plan/`: this approved analysis plan and the decision log.
- `notebooks/`: the three R Jupyter Notebooks, created only when analysis work is authorized.
- `results/figures/`: QC, volcano, and cross-study comparison figures.
- `results/tables/`: manifests, complete differential expression tables, mapping exclusions, and consensus table.
- `data/raw/`: do not modify; never commit raw data to GitHub.

Use R, tidyverse for data handling, tables, and visualization, and limma for differential expression. Preserve the sample manifests and intermediate mapping records needed to reproduce each table.

## Incident record: possible expression-data retrieval before approval

Before the analysis plan was approved, a combined GEO metadata request may have returned expression data in its response. The response was not inspected for expression values, and no expression data files were saved by the agent. At the time of the check, `data/raw/` contained only `.gitkeep`; the only modified project file reported by `git status` was the chat record. A later sample-metadata-only request used individual GEO sample records with a brief metadata view, but it ended with a connection refusal and wrote no files. This incident is recorded for transparency; it is not a claim that the earlier response could not have transiently contained expression data.
