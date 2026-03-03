# Immune-Low Phenotype in Early-Recurrent Hepatocellular Carcinoma

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![R](https://img.shields.io/badge/R-4.5.2-blue.svg)](https://www.r-project.org/)

## Overview

This repository contains the analysis code and reproducibility materials for:

> **Immune-Low Phenotype and Proliferative Activation Characterize Early-Recurrent Hepatocellular Carcinoma: A Multi-Method Transcriptomic Analysis**
>
> Jeong-Moo Lee, MD
> Division of Hepatobiliary and Pancreatic Surgery, Department of Surgery
> Ewha Womans University Seoul Hospital, Seoul, South Korea

## Abstract

Early recurrence (≤2 years) after curative resection is the dominant determinant of poor prognosis in hepatocellular carcinoma (HCC). This study systematically characterizes the tumor immune microenvironment (TIME) differences between early-recurrent and non-recurrent HCC using RNA-seq data from 224 TCGA-LIHC patients, with directional validation in an independent microarray cohort (GSE14520, n=210).

**Key findings:**
- Early-recurrent HCC exhibits significantly reduced CD4+ T, CD8+ T, NK, and B cell signatures
- Concurrent downregulation of immune pathways and upregulation of proliferative pathways (immune-low/proliferative-high phenotype)
- A 41-gene LASSO-Cox prognostic model achieves nested cross-validated AUC of 0.804±0.073
- Immune patterns are directionally replicated in an independent cohort

## Repository Structure

```
├── README.md                    # This file
├── LICENSE                      # MIT License
├── .gitignore                   # Git ignore rules
├── renv.lock                    # R package version lockfile (optional)
│
├── R/                           # Analysis scripts (numbered for execution order)
│   ├── 00_install_packages.R    # Package installation
│   ├── 01_download_data.R       # Data acquisition from TCGA & GEO
│   ├── 02_preprocess.R          # Data preprocessing & patient classification
│   ├── 03_differential_expression.R  # DESeq2 analysis
│   ├── 04_immune_infiltration.R # Marker gene z-scores
│   ├── 05_estimate_ssgsea.R     # ESTIMATE & ssGSEA immune scoring
│   ├── 06_gsea_enrichment.R     # Pathway enrichment (Hallmark, GO, KEGG, C7)
│   ├── 07_lasso_cox.R           # LASSO-Cox prognostic model
│   ├── 08_nested_cv.R           # Proper nested 10×10 cross-validation
│   ├── 09_sensitivity.R         # Confounder adjustment (stage, grade, purity)
│   ├── 10_incremental_value.R   # C-index comparison & decision curve analysis
│   ├── 11_external_validation.R # GSE14520 directional validation
│   ├── 12_hoshida_overlap.R     # S2 proliferation class overlap analysis
│   ├── 13_generate_figures.R    # Publication-quality figure generation
│   └── run_all.R                # Master script to run full pipeline
│
├── data/                        # Data directory (see Data Availability)
│   ├── .gitkeep
│   └── README.md                # Data download instructions
│
├── results/                     # Analysis outputs
│   ├── .gitkeep
│   ├── tables/                  # CSV result tables
│   └── models/                  # Saved model objects
│
├── figures/                     # Generated figures
│   └── .gitkeep
│
└── supplementary/               # Supplementary materials
    └── Supplementary_Tables.xlsx
```

## Data Availability

This study uses publicly available datasets:

| Dataset | Source | Access |
|---------|--------|--------|
| TCGA-LIHC RNA-seq | [GDC Portal](https://portal.gdc.cancer.gov/) | TCGAbiolinks R package |
| TCGA Clinical Data | [cBioPortal](https://www.cbioportal.org/) | Direct download |
| TCGA-CDR Survival | [Liu et al. 2018](https://doi.org/10.1016/j.cell.2018.02.052) | UCSC Xena |
| GSE14520 | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE14520) | GEOquery R package |

**To set up data**, run:
```r
source("R/01_download_data.R")
```

This will automatically download and cache all required datasets in the `data/` directory.

## Reproducibility

### System Requirements

- **R** ≥ 4.3.0 (developed with R 4.5.2)
- **Operating System**: Windows 10/11, macOS, or Linux
- **RAM**: ≥ 8 GB recommended
- **Disk**: ~2 GB for data + results

### Quick Start

```r
# 1. Install required packages
source("R/00_install_packages.R")

# 2. Download data (requires internet)
source("R/01_download_data.R")

# 3. Run complete analysis pipeline
source("R/run_all.R")
```

### Step-by-Step Execution

Scripts are numbered `01`–`13` and designed to run sequentially. Each script:
- Reads input from `data/` or `results/` directories
- Saves output to `results/` or `figures/` directories
- Prints progress messages to the console
- Is self-contained (can be run independently after prerequisites)

| Script | Description | Approx. Time | Prerequisites |
|--------|-------------|--------------|---------------|
| `00_install_packages.R` | Install R packages | 5–15 min | None |
| `01_download_data.R` | Download TCGA & GEO data | 10–30 min | Internet |
| `02_preprocess.R` | Filter genes, classify patients | 2 min | 01 |
| `03_differential_expression.R` | DESeq2 DEG analysis | 5 min | 02 |
| `04_immune_infiltration.R` | Marker gene z-score immune scoring | 1 min | 02 |
| `05_estimate_ssgsea.R` | ESTIMATE + ssGSEA | 5 min | 02, 04 |
| `06_gsea_enrichment.R` | GSEA Hallmark, GO, C7 | 10 min | 03 |
| `07_lasso_cox.R` | LASSO-Cox model building | 3 min | 02, 03 |
| `08_nested_cv.R` | Nested 10×10 CV | 15 min | 02, 03 |
| `09_sensitivity.R` | Confounder adjustment | 5 min | 02, 04, 05 |
| `10_incremental_value.R` | C-index & DCA | 3 min | 07, 09 |
| `11_external_validation.R` | GSE14520 validation | 5 min | 01, 04, 07 |
| `12_hoshida_overlap.R` | S2 class overlap | 2 min | 02, 04, 07 |
| `13_generate_figures.R` | Publication figures | 3 min | All above |

### R Package Dependencies

<details>
<summary>Click to expand full package list</summary>

**CRAN packages:**
- `tidyverse` (data manipulation, visualization)
- `survival`, `survminer` (survival analysis)
- `glmnet` (LASSO regression)
- `pROC` (ROC analysis)
- `dcurves` (decision curve analysis)
- `survcomp` (C-index comparison)
- `pheatmap` (heatmaps)
- `ggpubr` (publication-quality plots)
- `ggrepel` (non-overlapping labels)
- `VennDiagram` (Venn diagrams)
- `dunn.test` (post-hoc pairwise tests)
- `matrixStats` (row/column statistics)

**Bioconductor packages:**
- `TCGAbiolinks` (TCGA data download)
- `SummarizedExperiment` (data container)
- `DESeq2` (differential expression)
- `GSVA` (ssGSEA)
- `clusterProfiler` (pathway enrichment)
- `enrichplot` (enrichment visualization)
- `org.Hs.eg.db` (gene annotation)
- `msigdbr` (MSigDB gene sets)
- `DOSE` (disease ontology)
- `GEOquery` (GEO data download)
- `limma` (microarray analysis)
- `estimate` (ESTIMATE algorithm)

</details>

## Key Results

| Metric | Value |
|--------|-------|
| Discovery cohort | TCGA-LIHC (n=224) |
| Validation cohort | GSE14520 (n=210) |
| DEGs (Early vs. No Recurrence) | 188 (148↑, 40↓) |
| LASSO-Cox genes | 41 |
| Hold-out test AUC | 0.793 (95% CI 0.684–0.891) |
| Nested CV AUC | 0.804 ± 0.073 |
| Gene C-index (n=109) | 0.833 |
| Clinical C-index (n=109) | 0.622 |
| ΔC-index | 0.209 (p = 1.58×10⁻²⁰) |

## Citation

If you use this code or data in your research, please cite:

```bibtex
@article{Lee2026ImmuneLowHCC,
  title={Immune-Low Phenotype and Proliferative Activation Characterize
         Early-Recurrent Hepatocellular Carcinoma: A Multi-Method
         Transcriptomic Analysis},
  author={Lee, Jeong-Moo},
  journal={[Journal Name]},
  year={2026},
  note={Manuscript submitted}
}
```

## Contact

**Jeong-Moo Lee, MD**
Division of Hepatobiliary and Pancreatic Surgery
Department of Surgery, Ewha Womans University Seoul Hospital
Email: lulu5050@naver.com

## License

This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.

The TCGA and GEO datasets used in this study are subject to their respective data use agreements.
