# Project

Identify genes that are consistently differentially expressed between DCM and non-failing hearts using 2 independent datasets (GSE5406 and GSE42955).

# Data

1. GSE5406

- Tissue and organism: Human Left Ventricle
- Platform (GPL accession and array name): GPL96 [HG-U133A] Affymetrix Human Genome U133A Array
- Total number of samples: 210
- Groups, and number of samples in each: ischemic n = 108, idiopathic n = 86 and nonfailing n=16 human hearts.
- Are raw CEL files available? No
- How the submitter says the data were processed: All arrays were normalized together using RMA.
- Citation (first author, year, PMID): Hannenhalli S, 2006, PMID: 16952980

2. GSE42955

- Tissue and organism: Human Left Ventricle
- Platform (GPL accession and array name): GPL6244 [HuGene-1_0-st] Affymetrix Human Gene 1.0 ST Array [transcript (gene) version]
- Total number of samples: 29 
- Groups, and number of samples in each: dilated cardiomypathy, n = 12; ischemic cardiomyopathy, n = 12, and control hearts n = 5
- Are raw CEL files available? Yes
- How the submitter says the data were processed: The Partek® Genomics SuiteTM (Partek Inc., Saint Louis, MO, USA) software was used for background correction, normalization, probe summarization and statistical comparison (ANOVA) of expression profiles between the pathological group and the control group using the RMA algorithm.
- Citation (first author, year, PMID): Molina-Navarro MM, 2013, PMID: 24339868

# Conventions

- Use R for all analyses.
- Use tidyverse for data handling, tables, and visualization.
- Use limma for differential expression analysis.
- Add comments for every code cell to explain why each step is needed.

# Layout

- worksheets/: Course Worksheets.
- chat/: AI conversation records.
- plan/: Analysis plan and decision log.
- notebooks/: Analysis notebooks.
- results/figures/: Figures.
- results/tables/: Result tables.
- data/raw/: Downloaded data.

# Boundaries

- Never modify files in data/raw/.
- Never commit raw data to GitHub.
- Do not download expression data or run analyses before the analysis plan is approved.
- Do not make important analysis decisions without discussing them with me.
- Do not guess missing sample information or gene annotations.

