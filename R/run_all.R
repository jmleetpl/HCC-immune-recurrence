###############################################################################
# run_all.R
#
# Title:       Master Pipeline Script
# Author:      Jeong-Moo Lee
# Date:        2025
# Description: Runs the complete HCC early recurrence immune microenvironment
#              analysis pipeline from data download through figure generation.
#
#              Scripts are executed in order (02-13). Each step checks for
#              required inputs and saves outputs to results/ and figures/.
#              Optionally skips steps whose outputs already exist.
#
# Usage:       source("R/run_all.R")
#
# Prerequisites:
#   - Run 00_install_packages.R once to install all dependencies
#   - Ensure working directory is the repository root
#   - Internet access required for 01_download_data.R and 11_external_validation.R
###############################################################################

# ============================================================================
# 0. Configuration
# ============================================================================
cat("######################################################################\n")
cat("##                                                                  ##\n")
cat("##   HCC Early Recurrence Immune Microenvironment Analysis          ##\n")
cat("##   Master Pipeline                                                ##\n")
cat("##                                                                  ##\n")
cat("######################################################################\n\n")

# Set to TRUE to skip steps whose outputs already exist
SKIP_EXISTING <- FALSE

# Record start time
pipeline_start <- Sys.time()

# ============================================================================
# Helper Functions
# ============================================================================

#' Run a pipeline step with timing and error handling
#' @param script_name  Name of the R script file (e.g., "02_preprocess.R")
#' @param description  Short description for console output
#' @param output_files Character vector of expected output files (relative paths)
#' @param skip_if_exists If TRUE, skip when all output_files exist
run_step <- function(script_name, description, output_files = NULL,
                     skip_if_exists = SKIP_EXISTING) {

  step_num <- sub("^(\\d+)_.*", "\\1", script_name)
  cat("\n")
  cat("======================================================================\n")
  cat(sprintf("  STEP %s: %s\n", step_num, description))
  cat(sprintf("  Script: R/%s\n", script_name))
  cat("======================================================================\n\n")

  # Check if outputs exist and skip
  if (skip_if_exists && !is.null(output_files)) {
    all_exist <- all(file.exists(output_files))
    if (all_exist) {
      cat("  >> All outputs already exist. Skipping.\n")
      cat("     Files:", paste(output_files, collapse = "\n           "), "\n")
      return(invisible(TRUE))
    }
  }

  # Execute script with timing
  step_start <- Sys.time()
  tryCatch({
    source(file.path("R", script_name), local = FALSE)
    step_elapsed <- difftime(Sys.time(), step_start, units = "mins")
    cat(sprintf("\n  >> Step %s completed in %.1f minutes.\n",
                step_num, as.numeric(step_elapsed)))
  }, error = function(e) {
    step_elapsed <- difftime(Sys.time(), step_start, units = "mins")
    cat(sprintf("\n  >> ERROR in step %s after %.1f minutes:\n", step_num,
                as.numeric(step_elapsed)))
    cat("     ", conditionMessage(e), "\n")
    cat("  >> Continuing with remaining steps...\n")
  })

  return(invisible(TRUE))
}

# ============================================================================
# 1. Create Output Directories
# ============================================================================
cat("Creating output directories...\n")

dirs <- c(
  "data",
  "results",
  "results/tables",
  "results/models",
  "figures",
  "supplementary"
)

for (d in dirs) {
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
}
cat("  Output directories created.\n")

# ============================================================================
# 2. Run Pipeline Steps
# ============================================================================

# --- Step 01: Data Download ---
run_step(
  "01_download_data.R",
  "Data Acquisition (TCGA-LIHC, cBioPortal, GSE14520)",
  output_files = c("data/tcga_lihc_se.rds")
)

# --- Step 02: Preprocessing ---
run_step(
  "02_preprocess.R",
  "Data Preprocessing & Patient Classification",
  output_files = c("results/tables/clinical_with_groups.csv")
)

# --- Step 03: Differential Expression ---
run_step(
  "03_differential_expression.R",
  "DESeq2 Differential Expression Analysis",
  output_files = c("results/tables/DEG_early_vs_none.csv",
                    "results/tables/DEG_early_vs_late.csv")
)

# --- Step 04: Immune Infiltration ---
run_step(
  "04_immune_infiltration.R",
  "Marker Gene Z-Score Immune Infiltration",
  output_files = c("results/tables/immune_infiltration_scores.csv")
)

# --- Step 05: ESTIMATE & ssGSEA ---
run_step(
  "05_estimate_ssgsea.R",
  "ESTIMATE Purity & ssGSEA Immune Scoring",
  output_files = c("results/tables/ESTIMATE_scores.csv",
                    "results/tables/ssGSEA_immune_scores.csv")
)

# --- Step 06: GSEA Enrichment ---
run_step(
  "06_gsea_enrichment.R",
  "Pathway Enrichment (Hallmark, GO, KEGG, C7)",
  output_files = c("results/tables/gsea_hallmark_results.csv")
)

# --- Step 07: LASSO-Cox Model ---
run_step(
  "07_lasso_cox.R",
  "LASSO-Cox Prognostic Model (70/30 holdout)",
  output_files = c("results/tables/lasso_selected_genes.csv",
                    "results/tables/lasso_risk_scores.csv",
                    "results/tables/holdout_results.csv")
)

# --- Step 08: Nested Cross-Validation ---
run_step(
  "08_nested_cv.R",
  "Nested 10x10 Cross-Validation",
  output_files = c("results/tables/nested_cv_results.csv")
)

# --- Step 09: Sensitivity Analysis ---
run_step(
  "09_sensitivity.R",
  "Confounder Adjustment & Follow-up Sensitivity",
  output_files = c("results/tables/immune_marker_independence.csv",
                    "results/tables/immune_cox_independence.csv",
                    "results/tables/followup_sensitivity.csv")
)

# --- Step 10: Incremental Value ---
run_step(
  "10_incremental_value.R",
  "Incremental Prognostic Value (C-index, DCA, ROC)",
  output_files = c("results/tables/incremental_cindex.csv",
                    "results/tables/model_comparison_summary.csv")
)

# --- Step 11: External Validation ---
run_step(
  "11_external_validation.R",
  "GSE14520 External Validation",
  output_files = c("results/tables/GSE14520_immune_scores.csv",
                    "results/tables/gene_coverage_report.csv")
)

# --- Step 12: Hoshida Overlap ---
run_step(
  "12_hoshida_overlap.R",
  "Hoshida Proliferation Class Overlap & Purity",
  output_files = c("results/tables/hoshida_overlap.csv",
                    "results/tables/purity_immune_cors.csv")
)

# --- Step 13: Generate Figures ---
run_step(
  "13_generate_figures.R",
  "Publication-Quality Figure Generation",
  output_files = NULL  # Always regenerate figures
)

# ============================================================================
# 3. Pipeline Summary
# ============================================================================
pipeline_elapsed <- difftime(Sys.time(), pipeline_start, units = "mins")

cat("\n")
cat("######################################################################\n")
cat("##                                                                  ##\n")
cat("##   PIPELINE COMPLETE                                              ##\n")
cat("##                                                                  ##\n")
cat("######################################################################\n\n")

cat(sprintf("Total execution time: %.1f minutes (%.1f hours)\n\n",
            as.numeric(pipeline_elapsed),
            as.numeric(pipeline_elapsed) / 60))

# List outputs
cat("--- Result Tables ---\n")
result_files <- list.files("results/tables", pattern = "\\.csv$", full.names = TRUE)
for (f in sort(result_files)) {
  cat(sprintf("  %-55s  %s\n", basename(f),
              format(file.size(f), big.mark = ",", scientific = FALSE)))
}

cat("\n--- Figures ---\n")
fig_files <- list.files("figures", pattern = "\\.(tiff|png)$", full.names = TRUE)
for (f in sort(fig_files)) {
  fsize <- file.size(f) / 1e6
  cat(sprintf("  %-55s  %.1f MB\n", basename(f), fsize))
}

cat("\n--- Session Info ---\n")
cat("R version:", R.version.string, "\n")
cat("Platform: ", R.version$platform, "\n")
cat("Date:     ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("######################################################################\n")
