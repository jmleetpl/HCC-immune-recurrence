###############################################################################
# 00_install_packages.R
#
# Title:       Install and Verify Required R Packages
# Author:      HCC Recurrence Study Team
# Date:        2025
# Description: Installs all CRAN and Bioconductor packages required for the
#              HCC early vs late recurrence immune microenvironment analysis.
#              Run this script once before executing the analysis pipeline.
#
# Usage:       source("R/00_install_packages.R")
###############################################################################

# ============================================================================
# 0. Setup
# ============================================================================
cat("======================================================================\n")
cat("  Installing Required Packages for HCC Recurrence Analysis\n")
cat("======================================================================\n\n")

# Ensure user library directory exists
user_lib <- Sys.getenv("R_LIBS_USER")
if (user_lib == "") {
  user_lib <- file.path(
    Sys.getenv("USERPROFILE"),
    "R", "win-library",
    paste0(R.version$major, ".", strsplit(R.version$minor, "\\.")[[1]][1])
  )
}
if (!dir.exists(user_lib)) {
  dir.create(user_lib, recursive = TRUE, showWarnings = FALSE)
  cat("Created user library directory:", user_lib, "\n\n")
}
.libPaths(c(user_lib, .libPaths()))

# ============================================================================
# 1. Install BiocManager (required for Bioconductor packages)
# ============================================================================
cat("[1/4] Checking BiocManager...\n")
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", repos = "https://cloud.r-project.org/",
                   lib = user_lib)
  cat("  Installed BiocManager\n")
} else {
  cat("  BiocManager already installed\n")
}

# ============================================================================
# 2. Install CRAN packages
# ============================================================================
cat("\n[2/4] Installing CRAN packages...\n")

cran_packages <- c(
  # Data wrangling & visualization
  "tidyverse", "ggpubr", "ggrepel", "pheatmap",
  # Survival analysis
  "survival", "survminer",
  # Machine learning & model evaluation
  "glmnet", "pROC", "timeROC",
  # Decision curve analysis
  "dcurves",
  # Statistical tests
  "dunn.test", "matrixStats",
  # Venn diagrams
  "VennDiagram",
  # Net reclassification improvement
  "nricens"
)

for (pkg in cran_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    cat("  Installing:", pkg, "\n")
    install.packages(pkg, repos = "https://cloud.r-project.org/", lib = user_lib)
  } else {
    cat("  Already installed:", pkg, "\n")
  }
}

# ============================================================================
# 3. Install Bioconductor packages
# ============================================================================
cat("\n[3/4] Installing Bioconductor packages...\n")

bioc_packages <- c(
  # TCGA data access
  "TCGAbiolinks", "SummarizedExperiment",
  # GEO data access
  "GEOquery",
  # Differential expression
  "DESeq2", "limma",
  # Gene set analysis
  "GSVA", "clusterProfiler", "enrichplot", "DOSE", "msigdbr",
  # Annotation
  "org.Hs.eg.db", "AnnotationDbi",
  # Tumor purity
  "estimate",
  # Survival concordance
  "survcomp"
)

for (pkg in bioc_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    cat("  Installing:", pkg, " (this may take a few minutes)\n")
    BiocManager::install(pkg, ask = FALSE, update = FALSE, lib = user_lib)
  } else {
    cat("  Already installed:", pkg, "\n")
  }
}

# ============================================================================
# 4. Verification Report
# ============================================================================
cat("\n[4/4] Verifying installations...\n")
cat("----------------------------------------------------------------------\n")

all_packages <- c(cran_packages, bioc_packages, "BiocManager")
results <- data.frame(
  package = all_packages,
  installed = logical(length(all_packages)),
  version = character(length(all_packages)),
  stringsAsFactors = FALSE
)

for (i in seq_along(all_packages)) {
  pkg <- all_packages[i]
  if (requireNamespace(pkg, quietly = TRUE)) {
    results$installed[i] <- TRUE
    results$version[i] <- as.character(packageVersion(pkg))
    cat(sprintf("  [OK]   %-25s  v%s\n", pkg, results$version[i]))
  } else {
    results$installed[i] <- FALSE
    results$version[i] <- NA_character_
    cat(sprintf("  [FAIL] %-25s  -- installation failed\n", pkg))
  }
}

cat("----------------------------------------------------------------------\n")

n_ok <- sum(results$installed)
n_fail <- sum(!results$installed)

cat(sprintf("\nSummary: %d / %d packages installed successfully.\n",
            n_ok, length(all_packages)))

if (n_fail > 0) {
  cat("\nFailed packages:\n")
  failed <- results$package[!results$installed]
  for (pkg in failed) {
    cat("  -", pkg, "\n")
  }
  cat("\nPlease install failed packages manually before proceeding.\n")
} else {
  cat("\nAll packages installed successfully.\n")
  cat("You can now proceed with the analysis pipeline:\n")
  cat("  source('R/01_download_data.R')\n")
}

cat("\nR version:", R.version.string, "\n")
cat("Bioconductor version:", as.character(BiocManager::version()), "\n")
cat("======================================================================\n")
