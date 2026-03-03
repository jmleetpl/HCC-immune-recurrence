# Data Directory

This directory stores the input datasets. Due to size constraints, data files are **not included** in the repository and must be downloaded using the provided script.

## Automatic Download

```r
source("R/01_download_data.R")
```

This script will download and prepare all required datasets (~1.5 GB total).

## Manual Download

If automatic download fails, you can manually obtain the data:

### 1. TCGA-LIHC RNA-seq Data
- **Source**: [GDC Portal](https://portal.gdc.cancer.gov/)
- **Method**: TCGAbiolinks R package
- **Output**: `data/tcga_lihc_se.rds` (SummarizedExperiment object)
- Contains: HTSeq counts + TPM for 371 primary tumor samples

### 2. TCGA-LIHC Clinical Data
- **Source**: [cBioPortal](https://www.cbioportal.org/study/clinicalData?id=lihc_tcga)
- **File**: `data/lihc_tcga_clinical_data.tsv`
- Contains: Disease-free survival, overall survival, staging, grading

### 3. TCGA Pan-Cancer CDR Survival
- **Source**: [UCSC Xena](https://xenabrowser.net/)
- **Paper**: Liu et al. (2018) Cell 173:400-416
- **File**: `data/xena_survival.tsv`
- Contains: DFI, PFI standardized endpoints

### 4. GSE14520 Microarray Data
- **Source**: [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE14520)
- **Platform**: Affymetrix HG-U133A 2.0
- **Files**: `data/GSE14520_series_matrix.rds`, `data/gse14520_clinical.csv`, `data/gse14520_expression.csv`
- Contains: 210 HCC samples with recurrence data

## File Descriptions After Download

| File | Size | Description |
|------|------|-------------|
| `tcga_lihc_se.rds` | ~230 MB | TCGA-LIHC SummarizedExperiment (counts + TPM) |
| `tcga_lihc_counts.csv` | ~27 MB | Raw count matrix |
| `tcga_lihc_tpm.csv` | ~48 MB | TPM-normalized matrix |
| `tcga_lihc_clinical_full.csv` | ~60 KB | Full clinical annotation |
| `lihc_tcga_clinical_data.tsv` | ~278 KB | cBioPortal clinical data |
| `xena_survival.tsv` | ~2.4 MB | Pan-cancer CDR survival |
| `GSE14520_series_matrix.rds` | ~27 MB | GSE14520 ExpressionSet |
| `gse14520_clinical.csv` | ~991 KB | GSE14520 clinical data |
| `gse14520_expression.csv` | ~59 MB | GSE14520 expression matrix |
| `GPL3921.soft.gz` | ~26 MB | Affymetrix platform annotation |

## Data Use Agreement

- TCGA data are governed by the [GDC Data Use Agreement](https://gdc.cancer.gov/access-data/data-access-policies)
- GEO data are public under [NCBI policies](https://www.ncbi.nlm.nih.gov/geo/info/disclaimer.html)
