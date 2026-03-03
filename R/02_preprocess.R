###############################################################################
# 02_preprocess.R
#
# Title:       Preprocess TCGA-LIHC Data and Classify Recurrence Groups
# Author:      HCC Recurrence Study Team
# Date:        2025
# Description: Loads the TCGA-LIHC SummarizedExperiment, extracts count and
#              TPM matrices, filters to protein-coding genes, integrates
#              cBioPortal DFS data, classifies patients into Early Recurrence
#              (DFS event within 2 years), Late Recurrence (DFS event >2 years),
#              and No Recurrence (no event, follow-up >2 years), validates
#              concordance with TCGA-CDR DFI, and exports analysis-ready
#              matrices.
#
# Input:       data/tcga_lihc_se.rds
#              data/lihc_tcga_clinical_data.tsv
#              data/xena_survival.tsv
#
# Output:      results/clinical_with_groups.csv
#              results/tpm_analysis_samples.csv
#              results/vst_expression.csv
#
# Usage:       source("R/02_preprocess.R")
###############################################################################

# ============================================================================
# 0. Setup
# ============================================================================
cat("======================================================================\n")
cat("  Step 2: Preprocess Data and Classify Recurrence Groups\n")
cat("======================================================================\n\n")

suppressPackageStartupMessages({
  library(tidyverse)
  library(SummarizedExperiment)
  library(DESeq2)
})

DATA_DIR    <- "data"
RESULTS_DIR <- "results"
dir.create(RESULTS_DIR, showWarnings = FALSE, recursive = TRUE)

# ============================================================================
# 1. Load SummarizedExperiment
# ============================================================================
cat("[1/8] Loading TCGA-LIHC SummarizedExperiment...\n")

se_file <- file.path(DATA_DIR, "tcga_lihc_se.rds")
if (!file.exists(se_file)) {
  stop("File not found: ", se_file,
       "\n  Please run R/01_download_data.R first.")
}

se <- readRDS(se_file)
cat("  Dimensions:", nrow(se), "genes x", ncol(se), "samples\n")
cat("  Assays:", paste(assayNames(se), collapse = ", "), "\n")

# ============================================================================
# 2. Extract Count and TPM Matrices
# ============================================================================
cat("\n[2/8] Extracting expression matrices...\n")

# Counts
if ("unstranded" %in% assayNames(se)) {
  counts_raw <- assay(se, "unstranded")
} else {
  counts_raw <- assay(se, 1)
}

# TPM
tpm_raw <- NULL
if ("tpm_unstrand" %in% assayNames(se)) {
  tpm_raw <- assay(se, "tpm_unstrand")
} else if ("tpm" %in% assayNames(se)) {
  tpm_raw <- assay(se, "tpm")
}

cat("  Counts matrix:", nrow(counts_raw), "x", ncol(counts_raw), "\n")
if (!is.null(tpm_raw)) {
  cat("  TPM matrix:", nrow(tpm_raw), "x", ncol(tpm_raw), "\n")
}

# Clinical from SE
clinical_full <- as.data.frame(colData(se))
gene_info     <- as.data.frame(rowData(se))

# ============================================================================
# 3. Filter to Protein-Coding Genes
# ============================================================================
cat("\n[3/8] Filtering to protein-coding genes...\n")

if (!"gene_type" %in% names(gene_info) || !"gene_name" %in% names(gene_info)) {
  stop("gene_info must contain 'gene_type' and 'gene_name' columns.\n",
       "  Check rowData(se).")
}

pc_genes <- gene_info %>%
  filter(gene_type == "protein_coding") %>%
  filter(!duplicated(gene_name)) %>%
  filter(gene_name != "")

common_ids <- intersect(rownames(counts_raw), pc_genes$gene_id)

counts_pc <- counts_raw[common_ids, ]
rownames(counts_pc) <- pc_genes$gene_name[match(common_ids, pc_genes$gene_id)]

if (!is.null(tpm_raw)) {
  tpm_pc <- tpm_raw[common_ids, ]
  rownames(tpm_pc) <- pc_genes$gene_name[match(common_ids, pc_genes$gene_id)]
}

cat("  Protein-coding genes retained:", nrow(counts_pc), "\n")

# ============================================================================
# 4. Filter to Primary Tumor Samples
# ============================================================================
cat("\n[4/8] Filtering to Primary Tumor samples...\n")

if (!"sample_type" %in% names(clinical_full)) {
  stop("clinical_full must contain a 'sample_type' column.")
}

cat("  Sample type distribution:\n")
print(table(clinical_full$sample_type))

tumor_barcodes <- rownames(clinical_full)[clinical_full$sample_type == "Primary Tumor"]

# Match barcodes between matrix columns and clinical rows
common_samples <- intersect(colnames(counts_pc), tumor_barcodes)
if (length(common_samples) < 10) {
  # Try short barcode matching (15 chars)
  short_matrix  <- substr(colnames(counts_pc), 1, 15)
  short_tumor   <- substr(tumor_barcodes, 1, 15)
  common_short  <- intersect(short_matrix, short_tumor)
  common_samples <- colnames(counts_pc)[short_matrix %in% common_short]
  cat("  Used short-barcode matching\n")
}

counts_tumor <- counts_pc[, common_samples]
if (!is.null(tpm_raw)) tpm_tumor <- tpm_pc[, common_samples]
clinical_tumor <- clinical_full[clinical_full$sample_type == "Primary Tumor", ]

cat("  Primary Tumor samples:", ncol(counts_tumor), "\n")

# ============================================================================
# 5. Integrate cBioPortal DFS Data
# ============================================================================
cat("\n[5/8] Integrating cBioPortal Disease-Free Survival data...\n")

cbio_file <- file.path(DATA_DIR, "lihc_tcga_clinical_data.tsv")
if (!file.exists(cbio_file)) {
  stop("File not found: ", cbio_file,
       "\n  Please run R/01_download_data.R first.")
}

cbio_clinical <- read.delim(cbio_file, stringsAsFactors = FALSE,
                            check.names = FALSE)
cat("  cBioPortal records:", nrow(cbio_clinical), "\n")

# Extract DFS columns
dfs_months_col <- grep("^Disease Free \\(Months\\)$",
                       names(cbio_clinical), value = TRUE)
dfs_status_col <- grep("^Disease Free Status$",
                       names(cbio_clinical), value = TRUE)
os_months_col  <- grep("^Overall Survival \\(Months\\)$",
                       names(cbio_clinical), value = TRUE)
os_status_col  <- grep("^Overall Survival Status$",
                       names(cbio_clinical), value = TRUE)

cat("  DFS months column:", dfs_months_col, "\n")
cat("  DFS status column:", dfs_status_col, "\n")

# Parse DFS variables
cbio_dfs <- cbio_clinical %>%
  mutate(
    patient_id = `Patient ID`,
    dfs_months = as.numeric(.data[[dfs_months_col]]),
    dfs_days   = dfs_months * 30.44,
    dfs_event  = case_when(
      grepl("Recurred|Progressed", .data[[dfs_status_col]]) ~ 1L,
      grepl("DiseaseFree",         .data[[dfs_status_col]]) ~ 0L,
      TRUE ~ NA_integer_
    ),
    os_months  = as.numeric(.data[[os_months_col]]),
    os_days    = os_months * 30.44,
    os_event   = case_when(
      grepl("DECEASED", .data[[os_status_col]]) ~ 1L,
      grepl("LIVING",   .data[[os_status_col]]) ~ 0L,
      TRUE ~ NA_integer_
    )
  ) %>%
  select(patient_id, dfs_months, dfs_days, dfs_event,
         os_months, os_days, os_event)

cat("  DFS valid (event + time):",
    sum(!is.na(cbio_dfs$dfs_months) & !is.na(cbio_dfs$dfs_event)), "\n")
cat("  Recurrence events:", sum(cbio_dfs$dfs_event == 1, na.rm = TRUE), "\n")

# Merge into clinical data (preserve rownames)
original_rownames <- rownames(clinical_tumor)
clinical_tumor$patient_short <- substr(original_rownames, 1, 12)

for (col in setdiff(names(cbio_dfs), "patient_id")) {
  clinical_tumor[[col]] <- cbio_dfs[[col]][
    match(clinical_tumor$patient_short, cbio_dfs$patient_id)
  ]
}
rownames(clinical_tumor) <- original_rownames

matched_n <- sum(!is.na(clinical_tumor$dfs_months) &
                   !is.na(clinical_tumor$dfs_event))
cat("  GDC <-> cBioPortal matched:", matched_n, "/",
    nrow(clinical_tumor), "patients\n")

# ============================================================================
# 6. Classify Recurrence Groups
# ============================================================================
cat("\n[6/8] Classifying recurrence groups...\n")

clinical_tumor <- clinical_tumor %>%
  mutate(
    recurrence_group = case_when(
      dfs_event == 1 & dfs_days <= 730   ~ "Early_Recurrence",    # <=2yr
      dfs_event == 1 & dfs_days > 730    ~ "Late_Recurrence",     # >2yr
      dfs_event == 0 & dfs_days > 1825   ~ "No_Recurrence",       # >5yr FU
      dfs_event == 0 & dfs_days > 730    ~ "No_Recurrence_Short", # 2-5yr FU
      dfs_event == 0                      ~ "Censored",
      TRUE ~ "Unknown"
    )
  )

cat("  Full classification:\n")
print(table(clinical_tumor$recurrence_group, useNA = "always"))

# Select analysis groups
analysis_groups <- c("Early_Recurrence", "Late_Recurrence", "No_Recurrence")
clinical_analysis <- clinical_tumor %>%
  filter(recurrence_group %in% analysis_groups)

# If No_Recurrence is too small, include No_Recurrence_Short
if (sum(clinical_analysis$recurrence_group == "No_Recurrence") < 20) {
  cat("\n  NOTE: No_Recurrence < 20 patients, including 2-5yr follow-up\n")
  analysis_groups <- c(analysis_groups, "No_Recurrence_Short")
  clinical_analysis <- clinical_tumor %>%
    filter(recurrence_group %in% analysis_groups) %>%
    mutate(recurrence_group = ifelse(
      recurrence_group == "No_Recurrence_Short",
      "No_Recurrence", recurrence_group
    ))
}

n_early <- sum(clinical_analysis$recurrence_group == "Early_Recurrence")
n_late  <- sum(clinical_analysis$recurrence_group == "Late_Recurrence")
n_none  <- sum(clinical_analysis$recurrence_group == "No_Recurrence")

cat("\n  Analysis cohort:", nrow(clinical_analysis), "patients\n")
cat("    Early Recurrence (DFS event <=2yr):", n_early, "\n")
cat("    Late Recurrence  (DFS event >2yr): ", n_late, "\n")
cat("    No Recurrence    (no event, FU>2yr):", n_none, "\n")

if (nrow(clinical_analysis) < 30) {
  stop("Analysis cohort too small (", nrow(clinical_analysis), " patients).",
       "\n  Check cBioPortal data integration.")
}

# ============================================================================
# 7. Validate Concordance with TCGA-CDR DFI
# ============================================================================
cat("\n[7/8] Validating against TCGA-CDR DFI (Xena survival)...\n")

xena_file <- file.path(DATA_DIR, "xena_survival.tsv")

if (file.exists(xena_file)) {
  xena <- read.delim(xena_file, stringsAsFactors = FALSE)

  # Filter to LIHC
  if ("cancer.type.abbreviation" %in% names(xena)) {
    xena_lihc <- xena %>% filter(cancer.type.abbreviation == "LIHC")
  } else {
    patient_ids <- unique(clinical_tumor$patient_short)
    xena_lihc <- xena %>% filter(sample %in% patient_ids)
  }
  cat("  Xena LIHC samples:", nrow(xena_lihc), "\n")

  # Merge
  xena_lihc$patient_short_12 <- substr(xena_lihc$sample, 1, 12)
  clinical_analysis$patient_short_12 <- substr(
    rownames(clinical_analysis), 1, 12
  )

  merged <- clinical_analysis %>%
    left_join(
      xena_lihc %>% select(patient_short_12, DFI, DFI.time, PFI, PFI.time),
      by = "patient_short_12"
    )

  merged_valid <- merged %>% filter(!is.na(DFI) & !is.na(DFI.time))
  cat("  Patients with both cBioPortal DFS and CDR DFI:",
      nrow(merged_valid), "\n")

  if (nrow(merged_valid) > 10) {
    # Event concordance
    event_agree <- sum(merged_valid$dfs_event == merged_valid$DFI,
                       na.rm = TRUE)
    cat("  Event concordance:", event_agree, "/", nrow(merged_valid),
        sprintf("(%.1f%%)\n", 100 * event_agree / nrow(merged_valid)))

    # Time correlation
    time_cor <- cor(merged_valid$dfs_days, merged_valid$DFI.time,
                    use = "complete.obs", method = "spearman")
    cat("  Time correlation (Spearman rho):", round(time_cor, 4), "\n")

    # Reclassify using CDR DFI
    merged_valid$cdr_group <- case_when(
      merged_valid$DFI == 1 & merged_valid$DFI.time <= (2 * 365.25) ~
        "Early_Recurrence",
      merged_valid$DFI == 1 & merged_valid$DFI.time > (2 * 365.25)  ~
        "Late_Recurrence",
      merged_valid$DFI == 0 & merged_valid$DFI.time > (2 * 365.25)  ~
        "No_Recurrence",
      TRUE ~ "Excluded"
    )

    both_classified <- merged_valid %>% filter(cdr_group != "Excluded")
    if (nrow(both_classified) > 0) {
      agreement <- sum(
        both_classified$recurrence_group == both_classified$cdr_group
      ) / nrow(both_classified)
      cat("  Group agreement (cBioPortal vs CDR-DFI):",
          sprintf("%.1f%%\n", 100 * agreement))

      cat("  Cross-tabulation:\n")
      print(table(
        Original = both_classified$recurrence_group,
        CDR_DFI  = both_classified$cdr_group
      ))
    }
  }
} else {
  cat("  SKIP: xena_survival.tsv not found (validation not performed)\n")
}

# ============================================================================
# 8. Save Outputs
# ============================================================================
cat("\n[8/8] Saving preprocessed data...\n")

# --- Clinical with groups ---
# Drop list columns that cannot be written to CSV
list_cols <- sapply(clinical_analysis, is.list)
clinical_csv <- clinical_analysis[, !list_cols, drop = FALSE]
write.csv(clinical_csv,
          file.path(RESULTS_DIR, "clinical_with_groups.csv"),
          row.names = TRUE)
cat("  Saved: clinical_with_groups.csv (", nrow(clinical_csv), "rows)\n")

# --- TPM matrix for analysis samples ---
analysis_barcodes <- rownames(clinical_analysis)
matched_cols <- intersect(colnames(counts_tumor), analysis_barcodes)
if (length(matched_cols) < 10) {
  short_analysis <- substr(analysis_barcodes, 1, 15)
  short_counts   <- substr(colnames(counts_tumor), 1, 15)
  matched_idx    <- which(short_counts %in% short_analysis)
  matched_cols   <- colnames(counts_tumor)[matched_idx]
}
cat("  Matched expression columns:", length(matched_cols), "\n")

if (!is.null(tpm_raw)) {
  tpm_analysis <- tpm_tumor[, matched_cols]
  write.csv(tpm_analysis,
            file.path(RESULTS_DIR, "tpm_analysis_samples.csv"))
  cat("  Saved: tpm_analysis_samples.csv (",
      nrow(tpm_analysis), "genes x", ncol(tpm_analysis), "samples)\n")
}

# --- VST-transformed expression (DESeq2) ---
cat("  Computing VST normalization...\n")
counts_analysis <- counts_tumor[, matched_cols]

# Get matching group labels
sample_groups <- clinical_analysis$recurrence_group[
  match(substr(matched_cols, 1, 15), substr(rownames(clinical_analysis), 1, 15))
]

col_data <- data.frame(
  condition = factor(sample_groups,
                     levels = c("No_Recurrence", "Early_Recurrence",
                                "Late_Recurrence")),
  row.names = matched_cols
)

# Low expression filter
keep <- rowSums(counts_analysis >= 10) >= ceiling(ncol(counts_analysis) * 0.1)
counts_filtered <- counts_analysis[keep, ]

dds <- DESeqDataSetFromMatrix(
  countData = round(counts_filtered),
  colData   = col_data,
  design    = ~ condition
)
vsd <- vst(dds, blind = FALSE)
vst_matrix <- assay(vsd)

write.csv(vst_matrix,
          file.path(RESULTS_DIR, "vst_expression.csv"))
cat("  Saved: vst_expression.csv (",
    nrow(vst_matrix), "genes x", ncol(vst_matrix), "samples)\n")

# ============================================================================
# Summary
# ============================================================================
cat("\n======================================================================\n")
cat("  Preprocessing Complete\n")
cat("======================================================================\n")
cat("  Cohort:\n")
cat("    Early Recurrence (DFS event <=2yr):", n_early, "\n")
cat("    Late Recurrence  (DFS event >2yr): ", n_late, "\n")
cat("    No Recurrence    (no event, FU>2yr):", n_none, "\n")
cat("  Output files:\n")
for (f in list.files(RESULTS_DIR)) {
  cat("    results/", f, "\n", sep = "")
}
cat("\nNext step: source('R/03_differential_expression.R')\n")
cat("======================================================================\n")
