# Prefrailty-Mito-Project

**Conserved mitochondrial remodeling and preserved transcriptional plasticity in aging and prefrail human skeletal muscle**

This repository contains the R analysis and visualization code supporting a transcriptomic investigation of mitochondrial remodeling in human skeletal muscle aging, (pre-)frailty, and resistance training. The workflow integrates two independent public datasets, combining RNA-sequencing and microarray analyses with pathway enrichment, sample-level pathway scoring, and clinical association analyses.

## Study overview

The study addresses three questions:

1. Which mitochondrial transcriptional alterations are conserved across human skeletal muscle aging?
2. Which pathway alterations distinguish (pre-)frail from fit older adults after accounting for chronological age?
3. Does (pre-)frail skeletal muscle retain transcriptional responsiveness to resistance training?

The analyses identify conserved age-associated mitochondrial remodeling, heterogeneous age-adjusted (pre-)frailty signatures, and a shared transcriptional response to resistance training. These findings distinguish transcriptional signatures of aging from adaptive responses without implying direct measurement of mitochondrial function or clinical prediction.

### Datasets

| GEO accession | Platform | Young | Fit older | (Pre-)frail older | Paired training |
|---|---|---:|---:|---:|---|
| [GSE144304](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE144304) | Bulk RNA sequencing | 26 | 30 | 24 | — |
| [GSE117525](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE117525) | Affymetrix Human Gene 1.1 ST microarray | 53 | 73 | 61 | 41 fit; 31 (pre-)frail |
| **Total** | | **79** | **103** | **85** | **72** |

The cross-sectional analysis includes 267 baseline participants. The longitudinal analysis includes 72 paired participants from GSE117525 following six months of resistance training; these are a subset of the baseline cohort, not additional participants. Group labels follow the original studies. In GSE144304, the affected group comprises 22 prefrail and 2 frail participants.

## Repository structure

```text
Prefrailty-Mito-Project/
├── README.md
├── data/
│   ├── genesets/
│   │   └── 24_11.27_MT-SpaceBio_Pathways_Hm_Recent.gmt
│   ├── GSE144304/
│   │   ├── GSE144304_raw_counts.csv
│   │   └── GSE144304_complete_meta.csv
│   └── GSE117525_RAW.tar
├── analyses/
│   ├── 01-de-analysis/
│   │   ├── 01-de-analysis.R
│   │   ├── 01-limma_GSE117525.R
│   │   └── results/
│   │       └── GSE117525/
│   ├── 02-fgsea/
│   │   ├── 01-fgsea.R
│   │   ├── 02-fgsea_GSE117525.R
│   │   └── results/
│   │       └── GSE117525/
│   ├── 03-gsva/
│   │   ├── 01-GSVA.R
│   │   ├── 02-GSVA_GSE117525.R
│   │   └── results/
│   │       └── GSE117525/
│   │           └── baseline/
│   ├── 04-logistic-regression/
│   │   ├── 01-logistic-regression.R
│   │   └── results/
│   ├── 05-clinical-associations/
│   │   ├── 01-clinical-associations.R
│   │   └── results/
│   └── manuscript-figures/
│       ├── run_all.R
│       ├── Figure_01/
│       │   ├── Fig1.R
│       │   ├── Fig1A.R ... Fig1D.R
│       │   └── results/
│       ├── Figure_02/
│       │   ├── Fig2.R
│       │   ├── Fig2A.R ... Fig2D.R
│       │   └── results/
│       └── Figure_S1/
│           ├── FigS1.R
│           ├── FigS1A.R ... FigS1D.R
│           └── results/
└── utils/
    ├── read_SpaceBio.R
    ├── prefrailty_figure_helpers.R
    └── install_figure_packages.R
```

Input files must be placed at the indicated paths before running the full workflow. Result directories are created by the scripts as needed. The GSE117525 extraction and GEO metadata subdirectory is generated under `data/GSE117525/`.

## Software requirements

The R environment used for the reported analyses was R **4.5.2** (2025-10-31) with Bioconductor **3.22**. The principal package versions, based on the recorded package inventory, are:

| Component | R packages and versions |
|---|---|
| Differential expression | DESeq2 1.50.2; limma 3.66.0 |
| Data acquisition and microarray preprocessing | GEOquery 2.78.0; oligo 1.74.0; Biobase 2.70.0 |
| Gene annotation | AnnotationDbi 1.72.0; org.Hs.eg.db 3.22.0; pd.hugene.1.1.st.v1 3.14.1; hugene11sttranscriptcluster.db 8.8.0 |
| Pathway analysis | fgsea 1.36.2; GSVA 2.4.4 |
| Clinical statistics | survival 3.8-3; MASS 7.3-65 |
| Visualization | ggplot2 4.0.1; patchwork 1.3.2 |
| Data manipulation | dplyr 1.2.0; tidyr 1.3.2; readr 2.1.6; scales 1.4.0 |

### Installation

Clone or download this repository and open R with the repository root as the working directory. Install the dependencies in a fresh R 4.5.2 environment:

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

BiocManager::install(version = "3.22", ask = FALSE)

BiocManager::install(c(
  "DESeq2", "limma", "GEOquery", "oligo",
  "AnnotationDbi", "org.Hs.eg.db", "Biobase",
  "SummarizedExperiment", "pd.hugene.1.1.st.v1",
  "hugene11sttranscriptcluster.db", "fgsea", "GSVA"
), ask = FALSE, update = FALSE)

install.packages(c("survival", "MASS"))

source("utils/install_figure_packages.R")
```

Package installation and retrieval of GEO sample metadata require internet access. Raw microarray preprocessing can require substantial memory and disk space.

The installation commands use repositories compatible with Bioconductor 3.22 and may resolve newer compatible patch versions. For exact numerical reproduction, match the recorded package versions and consult the analysis-specific `sessionInfo.txt` outputs.

## Data preparation

### GSE144304: RNA sequencing

Download the source data from [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE144304) and prepare the two analysis-specific files:

- `data/GSE144304/GSE144304_raw_counts.csv` — raw, non-negative integer gene counts, with Ensembl gene identifiers in the first column and sample IDs as column headers.
- `data/GSE144304/GSE144304_complete_meta.csv` — complete participant metadata, with a unique `StudyID` matching each count-matrix sample ID.

The complete metadata table is required; do not substitute a reduced phenotype table. Required variables include `StudyID`, `Age`, `Sex`, `Frailty status` (young, fit or frail), `Fried frailty score`, `BMI`, `Weight`, `MeanGrip`, `SPPB`, `Time5Stands`, and the source walking-time field (`400m_Walktime` or `900m_Walktime`, exactly one). The walking-time field is interpreted according to the study's 400-m test; observations capped at 900 seconds are treated as right-censored in the walking-time regression.

These filenames and metadata headers are the input schema used by the scripts, not necessarily the filenames of unmodified GEO downloads. A full raw-data reproduction requires the original counts and harmonized clinical metadata used in the study.

### GSE117525: microarray

Download `GSE117525_RAW.tar` from the [GEO accession page](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE117525) and place it directly in `data/`.

The validation script downloads GEO series metadata, extracts CEL files, aligns them to GEO sample accessions, and applies robust multi-array averaging (RMA). The default manuscript configuration uses `use_raw_cels <- TRUE` and `adjust_for_batch <- FALSE`. Retain these settings for comparison with the reported results; do not mix raw-CEL RMA and alternative expression/annotation branches.

### Gene-set collection

Place the exact human SpaceBio gene-set file at:

```text
data/genesets/24_11.27_MT-SpaceBio_Pathways_Hm_Recent.gmt
```

All pathway analyses use this collection exclusively. The parser in `utils/read_SpaceBio.R` preserves the source pathway identifiers, including spelling and punctuation. Sets are intersected with the measured gene universe; only pathways containing 5–500 measured genes are eligible. Do not substitute a different gene-set collection or silently alter its membership.

If the original data, harmonized metadata or GMT are not distributed in the repository, obtain the exact versions through their source or from the study authors before attempting a full rerun. Review redistribution permissions for study metadata and the gene-set collection before committing them to a public repository.

## Analysis workflow

Run every command from the repository root. The workflow reads and writes relative paths. Existing output files with identical names will be overwritten when an analysis is rerun; archive prior outputs if they must be retained.

### 1. Differential expression

```bash
Rscript analyses/01-de-analysis/01-de-analysis.R
Rscript analyses/01-de-analysis/01-limma_GSE117525.R
```

RNA-sequencing genes with at least 10 counts in at least five samples are retained for DESeq2 analysis. Microarray features are RMA normalized, mapped to gene symbols, and collapsed across probes mapping to the same symbol before limma analysis.

The principal baseline contrasts are fit versus young, (pre-)frail versus young, and (pre-)frail versus fit. Baseline group models adjust for sex; separate age- and sex-adjusted models restrict the latter comparison to older participants. Comparisons against a combined nonfrail group are exploratory. Training analyses use participant-specific fixed effects in separate paired post-versus-pre contrasts for fit and (pre-)frail older adults.

### 2. Preranked gene-set enrichment (fgsea)

```bash
Rscript analyses/02-fgsea/01-fgsea.R
Rscript analyses/02-fgsea/02-fgsea_GSE117525.R
```

Genes are ranked by signed DESeq2 Wald or limma moderated t statistics without prior significance filtering. Repeated discovery gene symbols are resolved by highest mean expression before ranking. Normalized enrichment scores (NES), adjusted P values and leading-edge genes are exported for eligible SpaceBio pathways. Benjamini–Hochberg correction is applied within each contrast.

### 3. Gene-set variation analysis (GSVA)

```bash
Rscript analyses/03-gsva/01-GSVA.R
Rscript analyses/03-gsva/02-GSVA_GSE117525.R
```

GSVA is performed on variance-stabilized discovery counts and log2 RMA expression in validation, using a Gaussian kernel. GSE117525 uses baseline samples by default (`include_followup <- FALSE`); the figure workflow expects the baseline score files.

### 4. Multivariable logistic regression

```bash
Rscript analyses/04-logistic-regression/01-logistic-regression.R
```

Associations between standardized baseline pathway scores and (pre-)frailty are evaluated in discovery older adults using age- and sex-adjusted logistic regression. Sensitivity analyses add BMI or restrict the affected group to strict prefrailty. The exploratory joint TCA cycle–mitochondrial ribosome model is evaluated against a covariate-only baseline. Cross-cohort joint and separate mitochondrial coordination-index models used in the supplementary figure are fitted by the figure utilities.

### 5. Clinical association analyses

```bash
Rscript analyses/05-clinical-associations/01-clinical-associations.R
```

Discovery clinical outcomes are examined using adjusted partial Spearman correlations and outcome-specific models: linear regression (grip strength), log-linear regression (chair-stand time), accelerated failure-time regression (walking time), and proportional odds ordinal logistic regression (SPPB). Age and sex are primary adjustment variables, with BMI-adjusted sensitivity analyses. Pathway analyses and clinical screens retain all eligible pathways by default.

### 6. Manuscript figures

```bash
Rscript analyses/manuscript-figures/run_all.R
```

Alternatively, generate the figures individually:

```bash
Rscript analyses/manuscript-figures/Figure_01/Fig1.R
Rscript analyses/manuscript-figures/Figure_02/Fig2.R
Rscript analyses/manuscript-figures/Figure_S1/FigS1.R
```

Figure-only reproduction is possible without raw expression data once the required DE, fgsea, baseline GSVA, clinical metadata and clinical-regression output tables are available in the documented result directories. The figure scripts do not download source data. They use the existing result tables and refit the exploratory joint/index models for the supplementary figure.

Every individual panel and assembled figure is exported as a **vector PDF** using `ggplot2::ggsave(device = "pdf", useDingbats = FALSE)`. Cairo is not required. Figure 1A is reserved for the study-design schematic; replace the blank panel with the completed schematic before preparing the final submission.

## Manuscript figures

| Figure | Panels | Focus | Assembled output |
|---|---|---|---|
| 1 | A–D | Study design, clinical phenotype, cross-cohort pathway enrichment and concordance | `Figure_01/results/Figure_01_combined.pdf` |
| 2 | A–D | Shared paired gene and pathway responses to resistance training | `Figure_02/results/Figure_02_combined.pdf` |
| S1 | A–D | Cohort demographics, exploratory clinical associations, joint/index logistic models and sensitivity analyses | `Figure_S1/results/Figure_S1_combined.pdf` |

The output paths are relative to `analyses/manuscript-figures/`. Each lettered panel script can also be run independently.

## Key output files

| Analysis | Representative outputs | Output directory under `analyses/` |
|---|---|---|
| DESeq2 | `*_DE_results.csv`, `normalized_counts.csv`, `gene_annotation.csv`, `VST_object.rds` | `01-de-analysis/results/` |
| limma | `*_DE_results.csv`, `normalized_expression.rds`, `metadata_used.csv`, paired metadata CSVs, `mtDNA_gene_coverage.csv` | `01-de-analysis/results/GSE117525/` |
| fgsea | `ALL_fgsea_merged_results.csv` | `02-fgsea/results/` and `02-fgsea/results/GSE117525/` |
| GSVA | `GSVA_scores.csv`, `GSVA_pathways.csv`, `GSVA_clinical_metadata.csv`, `GSVA_scores.rds` | `03-gsva/results/` and `03-gsva/results/GSE117525/baseline/` |
| Logistic regression | `ALL_logistic_results.csv`, `TCA_Mito_Ribosome_joint_model.csv`, `Joint_vs_baseline_LRT.csv` | `04-logistic-regression/results/` |
| Clinical associations | `ALL_partial_Spearman_results.csv`, `ALL_clinical_regression_results.csv` | `05-clinical-associations/results/` |

The main manuscript figures use FDR < 0.05. The discovery fgsea script also exports an exploratory FDR < 0.25 table, which is not the significance threshold used in the main figures.

## Statistical interpretation and reproducibility

- The age-adjusted older-group contrast is the primary comparison of (pre-)frailty. The analysis does not establish a universally replicated prefrailty-specific mitochondrial signature.
- Positive/negative NES indicate enrichment in the numerator/denominator of the specified contrast. Untested pathways are not equivalent to zero enrichment. Microarray coverage differs from RNA-sequencing coverage, particularly for mitochondrial-genome-encoded transcripts.
- Multiple testing is controlled within each corresponding contrast or regression/correlation model. The exploratory clinical associations did not survive full-screen FDR correction. The joint/index logistic models are not validated clinical biomarkers.
- Training responses are compared descriptively across separate paired contrasts. No formal group-by-training interaction or adjustment for supplementation is represented. Negative post-versus-pre mitochondrial NES do not demonstrate worsened mitochondrial respiration.
- Age, sex, platform and clinical definitions differ between cohorts. Transcript abundance and pathway enrichment do not directly measure mitochondrial function or cellular composition.
- Random seeds are specified in the relevant analysis scripts. Analysis-specific `sessionInfo.txt` files record software versions. Retain the exact input files, GMT version, script revisions and generated results for reproducibility.

## Data availability

The transcriptomic data are available from the National Center for Biotechnology Information Gene Expression Omnibus:

- [GSE144304 — Muscle function in fit and (pre-)frail males and females](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE144304)
- [GSE117525 — Expression of protocadherin gamma in skeletal muscle tissue is associated with age and muscle weakness](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE117525)

This repository provides analysis and figure-generation code for secondary analysis of these human datasets. Original data remain subject to their source terms and applicable permissions.

## Citation

Please cite the study associated with this repository when using the analysis code or results. The final manuscript citation and DOI will be added after publication. Please also cite the original studies:

1. de Jong JCBC, Attema BJ, van der Hoek MD, et al. Sex differences in skeletal muscle-aging trajectory: same processes, but with a different ranking. *Geroscience*. 2023;45(4):2367–2386. [doi:10.1007/s11357-023-00750-4](https://doi.org/10.1007/s11357-023-00750-4).
2. Hangelbroek RWJ, Fazelzadeh P, Tieland M, et al. Expression of protocadherin gamma in skeletal muscle tissue is associated with age and muscle weakness. *J Cachexia Sarcopenia Muscle*. 2016;7(5):604–614. [doi:10.1002/jcsm.12099](https://doi.org/10.1002/jcsm.12099).

The SpaceBio gene-set provenance and citation should be provided with the exact GMT used in the analysis.

## License and contact

The code license is to be specified by the repository maintainers. The source data and gene-set collection are governed by their respective terms. Questions regarding the analysis or reproduction can be submitted through the repository's Issues tab, if enabled.
