# biom5350-dcm-consensus
# DCM Consensus Gene Expression Analysis

## Project Overview:

This project is aim to identify differentially expressed genes between DCM and non-failing hearts using 2 microarray datasets (GSE5406 and GSE42955).

- GSE5406
- GSE42955

Ischemic cardiomyopathy samples were excluded from both analysis.

Differential expression analysis was performed separately using limma, and genes were matched using Entrez Gene IDs

## Reproducibility

Run the following R notebooks in order:

1. notebooks/01_GSE5406.ipynb
2. notebooks/02_GSE42955.ipynb
3. notebooks/03_consensus.ipynb

The analyis uses R, tidyverse, limma, and platform-specific gene annotations.

## Main Results

- GSE5406: 12650 genes tested and 38 DEGs
- GSE42955: 18865 genes tested and 3 DEGs
- 9 genes were statistically significant in both studies
- 7/9 genes changed in the same direction.
- No gene met all consensus DEG criteria.

The consensus criteria were adjusted p-value &lt; 0.05, and absolute log2 fold change &gt;=  1, and the same direction of expression change in both studies. 

## AI use

I used the AI agnet (gpt-6-luna medium standard 11.27.2026)

I used the AI to develop analysis plan, write R code, generate figures, explain code and improve coding style.

I checked the sample manifest, sample counts, QC Figures, Reference group and contrast direction. I also manually calculated the log2 fold change of ASPN and confirmed that it matched the limma result.

## Limitations and Trust

### Verifired myself

- Sample conunts and group labels.
- Expression distributions and PCA plots.
- Reference group and contrast direction.
- Manual calculation of ASPN log2 fold change.

### Tested by reruning

- Notebook execution
- Consensus analysis

### Took on faith

- Accuracy of platform annotation databases.
- Original RMA normalization performed by the submitters.
- Internal statistical calculations in limma.

### Limitations

- Different microarray platforms between studies.
- Small sample size in GSE52955.
- Limited clinical covariates.
- Raw CEL files unavailable for GSE5406.
- Averaging probe sets may hide transcript-specific changes.
- Strict cocensus criteria may limit the number of shared DEGs identified.

