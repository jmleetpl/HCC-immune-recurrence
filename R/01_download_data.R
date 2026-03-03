###############################################################################
# 01_download_data.R
#
# Title:       Download and Cache All Required Datasets
# Author:      HCC Recurrence Study Team
# Date:        2025
# Description: Downloads TCGA-LIHC RNA-seq data (via TCGAbiolinks),
#              cBioPortal clinical data, UCSC Xena survival data, and
#              GSE14520 validation cohort. All files are cached in data/
#              and skipped if already present.
#
# Usage:       source("R/01_download_data.R")
# Output:      data/tcga_lihc_se.rds
#              data/lihc_tcga_clinical_data.tsv
#              data/xena_survival.tsv
#              data/GSE14520_series_matrix.rds
###############################################################################

# ============================================================================
# 0. Setup
# ============================================================================
cat("======================================================================\n")
cat("  Step 1: Download and Cache All Required Datasets\n")
cat("======================================================================\n\n")

suppressPackageStartupMessages({
  library(TCGAbiolinks)
  library(SummarizedExperiment)
  library(GEOquery)
})

DATA_DIR <- "data"
dir.create(DATA_DIR, showWarnings = FALSE, recursive = TRUE)

# ============================================================================
# 1. Download TCGA-LIHC RNA-seq via TCGAbiolinks
# ============================================================================
cat("[1/4] TCGA-LIHC RNA-seq (TCGAbiolinks)...\n")

se_file <- file.path(DATA_DIR, "tcga_lihc_se.rds")

if (file.exists(se_file)) {
  cat("  SKIP: tcga_lihc_se.rds already exists (",
      round(file.size(se_file) / 1024 / 1024, 1), "MB)\n")
} else {
  cat("  Querying GDC for TCGA-LIHC gene expression...\n")
  query <- GDCquery(
    project            = "TCGA-LIHC",
    data.category      = "Transcriptome Profiling",
    data.type          = "Gene Expression Quantification",
    workflow.type      = "STAR - Counts"
  )

  cat("  Downloading raw files (this may take 10-30 minutes)...\n")
  GDCdownload(query, directory = file.path(DATA_DIR, "GDCdata"))

  cat("  Preparing SummarizedExperiment...\n")
  se <- GDCprepare(query, directory = file.path(DATA_DIR, "GDCdata"))

  cat("  Saving to", se_file, "...\n")
  saveRDS(se, se_file)

  cat("  Done: ", nrow(se), "genes x", ncol(se), "samples\n")
  cat("  Assays:", paste(assayNames(se), collapse = ", "), "\n")
}

# ============================================================================
# 2. Download cBioPortal Clinical Data
# ============================================================================
cat("\n[2/4] cBioPortal clinical data (Disease-Free Survival)...\n")

cbio_file <- file.path(DATA_DIR, "lihc_tcga_clinical_data.tsv")

if (file.exists(cbio_file)) {
  cat("  SKIP: lihc_tcga_clinical_data.tsv already exists (",
      round(file.size(cbio_file) / 1024, 1), "KB)\n")
} else {
  # Try automated download from cBioPortal API
  cbio_url <- paste0(
    "https://www.cbioportal.org/api/clinical-data-enrichments/",
    "fetch?studyId=lihc_tcga"
  )

  # The cBioPortal web interface export is the most reliable source.
  # Attempt direct download of the study clinical data:
  cbio_api_url <- paste0(
    "https://cbioportal-datahub.s3.amazonaws.com/",
    "lihc_tcga/data_clinical_patient.txt"
  )

  download_success <- FALSE
  tryCatch({
    download.file(cbio_api_url, cbio_file, mode = "wb", quiet = TRUE)
    # Verify the file has content
    if (file.size(cbio_file) > 500) {
      download_success <- TRUE
      cat("  Downloaded from cBioPortal data hub\n")
    }
  }, error = function(e) {
    cat("  Automated download failed:", e$message, "\n")
  })

  if (!download_success) {
    # Remove empty / invalid file if it was created
    if (file.exists(cbio_file)) file.remove(cbio_file)

    cat("\n  ---------------------------------------------------------------\n")
    cat("  MANUAL DOWNLOAD REQUIRED:\n")
    cat("  1. Go to: https://www.cbioportal.org/study/summary?id=lihc_tcga\n")
    cat("  2. Click 'Clinical Data' tab\n")
    cat("  3. Click 'Download' (TSV format)\n")
    cat("  4. Save as:", normalizePath(cbio_file, mustWork = FALSE), "\n")
    cat("  ---------------------------------------------------------------\n")
    cat("  The file must contain columns:\n")
    cat("    - Patient ID\n")
    cat("    - Disease Free (Months)\n")
    cat("    - Disease Free Status\n")
    cat("    - Overall Survival (Months)\n")
    cat("    - Overall Survival Status\n")
    cat("  ---------------------------------------------------------------\n")
  }
}

# ============================================================================
# 3. Download UCSC Xena Survival Data (TCGA Pan-Cancer CDR)
# ============================================================================
cat("\n[3/4] UCSC Xena survival data (TCGA-CDR: DFI, PFI, OS, DSS)...\n")

xena_file <- file.path(DATA_DIR, "xena_survival.tsv")

if (file.exists(xena_file)) {
  cat("  SKIP: xena_survival.tsv already exists (",
      round(file.size(xena_file) / 1024, 1), "KB)\n")
} else {
  # Primary: TCGA Pan-Cancer Atlas survival supplement from S3
  xena_url <- paste0(
    "https://tcga-pancan-atlas-hub.s3.us-east-1.amazonaws.com/",
    "download/Survival_SupplementalTable_S1_20171025_xena_sp"
  )

  # Fallback URL (UCSC Xena Hub direct)
  xena_url_alt <- paste0(
    "https://pancanatlas.xenahubs.net/download/",
    "Survival_SupplementalTable_S1_20171025_xena_sp"
  )

  download_success <- FALSE

  # Try primary URL
  tryCatch({
    cat("  Downloading from TCGA Pan-Cancer Atlas S3...\n")
    download.file(xena_url, xena_file, mode = "wb", quiet = TRUE)
    if (file.size(xena_file) > 1000) {
      download_success <- TRUE
      cat("  Downloaded successfully\n")
    }
  }, error = function(e) {
    cat("  Primary URL failed:", e$message, "\n")
  })

  # Try fallback URL
  if (!download_success) {
    tryCatch({
      cat("  Trying fallback URL...\n")
      download.file(xena_url_alt, xena_file, mode = "wb", quiet = TRUE)
      if (file.size(xena_file) > 1000) {
        download_success <- TRUE
        cat("  Downloaded from fallback URL\n")
      }
    }, error = function(e) {
      cat("  Fallback URL also failed:", e$message, "\n")
    })
  }

  if (download_success) {
    xena <- read.delim(xena_file, stringsAsFactors = FALSE)
    n_lihc <- sum(grepl("LIHC", xena$cancer.type.abbreviation, ignore.case = TRUE),
                  na.rm = TRUE)
    cat("  Total pan-cancer samples:", nrow(xena), "\n")
    cat("  TCGA-LIHC samples:", n_lihc, "\n")
    cat("  Columns:", paste(names(xena), collapse = ", "), "\n")
  } else {
    if (file.exists(xena_file)) file.remove(xena_file)
    cat("  ERROR: Could not download Xena survival data.\n")
    cat("  Please download manually from:\n")
    cat("    https://xenabrowser.net/datapages/?dataset=Survival_SupplementalTable_S1_20171025_xena_sp\n")
    cat("  Save as:", normalizePath(xena_file, mustWork = FALSE), "\n")
  }
}

# ============================================================================
# 4. Download GSE14520 Validation Cohort (GEOquery)
# ============================================================================
cat("\n[4/4] GSE14520 validation cohort (GEOquery)...\n")

gse_file <- file.path(DATA_DIR, "GSE14520_series_matrix.rds")

if (file.exists(gse_file)) {
  cat("  SKIP: GSE14520_series_matrix.rds already exists (",
      round(file.size(gse_file) / 1024 / 1024, 1), "MB)\n")
} else {
  cat("  Downloading GSE14520 from GEO...\n")

  tryCatch({
    # GSE14520 has two platforms; GPL3921 (Affymetrix HT HG-U133A) is primary
    gse <- getGEO("GSE14520", destdir = DATA_DIR, GSEMatrix = TRUE)

    cat("  Number of platforms:", length(gse), "\n")
    for (i in seq_along(gse)) {
      cat("    Platform", i, ":", annotation(gse[[i]]),
          "- samples:", ncol(gse[[i]]), "\n")
    }

    # Save the full list
    saveRDS(gse, gse_file)
    cat("  Saved to", gse_file, "\n")
  }, error = function(e) {
    cat("  ERROR downloading GSE14520:", e$message, "\n")
    cat("  You may need to download manually from:\n")
    cat("    https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE14520\n")
  })
}

# ============================================================================
# Summary
# ============================================================================
cat("\n======================================================================\n")
cat("  Download Summary\n")
cat("======================================================================\n")

files_to_check <- c(
  "tcga_lihc_se.rds"            = se_file,
  "lihc_tcga_clinical_data.tsv" = cbio_file,
  "xena_survival.tsv"           = xena_file,
  "GSE14520_series_matrix.rds"  = gse_file
)

for (fname in names(files_to_check)) {
  fpath <- files_to_check[fname]
  if (file.exists(fpath)) {
    size_mb <- round(file.size(fpath) / 1024 / 1024, 1)
    cat(sprintf("  [OK]   %-35s  (%.1f MB)\n", fname, size_mb))
  } else {
    cat(sprintf("  [MISS] %-35s  -- see instructions above\n", fname))
  }
}

cat("\nNext step: source('R/02_preprocess.R')\n")
cat("======================================================================\n")
