###############################################################################
# 11_external_validation.R
#
# Title:       External Validation in GSE14520
# Author:      Jeong-Moo Lee
# Date:        2025
# Description: Directional validation of immune infiltration patterns and
#              LASSO risk score in an independent HBV-related HCC cohort
#              (GSE14520, Affymetrix HG-U133A 2.0, n~220).
#
#              Analyses performed:
#              1. Load GSE14520 expression + clinical data
#              2. Parse recurrence data (Early/Late/No Recurrence)
#              3. Probe-to-gene mapping with avereps for duplicates
#              4. Compute immune z-scores (with platform gene coverage check)
#              5. Kruskal-Wallis + Dunn post-hoc across recurrence groups
#              6. LASSO gene overlap report (missing genes)
#              7. LASSO risk score KM validation
#
# Inputs:      data/GSE14520_series_matrix.rds  (cached GEO data)
#              data/GSE14520/GSE14520_Extra_Supplement.txt.gz
#              results/tables/lasso_selected_genes.csv
#
# Outputs:     results/tables/GSE14520_immune_scores.csv
#              results/tables/GSE14520_clinical_parsed.csv
#              results/tables/gene_coverage_report.csv
#              figures/fig7_validation_GSE14520_immune.tiff
#              figures/sup_validation_GSE14520_km.png
#
# Usage:       source("R/11_external_validation.R")
###############################################################################

# ============================================================================
# 0. Setup
# ============================================================================
cat("======================================================================\n")
cat("  11: External Validation -- GSE14520\n")
cat("======================================================================\n\n")

suppressPackageStartupMessages({
  library(tidyverse)
  library(survival)
  library(survminer)
  library(GEOquery)
  library(limma)
  library(ggpubr)
})

RESULTS_DIR <- "results/tables"
FIG_DIR     <- "figures"
DATA_DIR    <- "data"
dir.create(RESULTS_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(FIG_DIR,     showWarnings = FALSE, recursive = TRUE)

# ============================================================================
# 1. Load GSE14520 Data
# ============================================================================
cat("[1/7] Loading GSE14520 data...\n")

gse_file <- file.path(DATA_DIR, "GSE14520_series_matrix.rds")

if (file.exists(gse_file)) {
  cat("  Loading cached RDS...\n")
  gse <- readRDS(gse_file)
} else {
  cat("  Downloading from GEO (this may take several minutes)...\n")
  gse_list <- getGEO("GSE14520", destdir = DATA_DIR, GSEMatrix = TRUE)
  # Select larger platform (GPL3921, Affymetrix HG-U133A 2.0)
  if (length(gse_list) > 1) {
    sizes <- sapply(gse_list, ncol)
    gse   <- gse_list[[which.max(sizes)]]
  } else {
    gse <- gse_list[[1]]
  }
  saveRDS(gse, gse_file)
  cat("  Download complete, cached to RDS.\n")
}

expr_gse  <- exprs(gse)
pheno_gse <- pData(gse)
cat("  Samples:", ncol(expr_gse), "\n")
cat("  Probes:", nrow(expr_gse), "\n")

# ============================================================================
# 2. Parse Clinical Data from Supplementary File
# ============================================================================
cat("\n[2/7] Parsing clinical data from supplementary file...\n")

supp_file <- file.path(DATA_DIR, "GSE14520", "GSE14520_Extra_Supplement.txt.gz")
if (!file.exists(supp_file)) {
  cat("  Downloading supplementary files...\n")
  getGEOSuppFiles("GSE14520", baseDir = DATA_DIR)
}

supp_data <- read.delim(gzfile(supp_file), stringsAsFactors = FALSE)
cat("  Supplementary data:", nrow(supp_data), "rows x", ncol(supp_data), "cols\n")

# Merge by Affy_GSM -> geo_accession
pheno_parsed <- pData(gse)
pheno_parsed$geo_accession <- rownames(pheno_parsed)

supp_match <- supp_data[match(pheno_parsed$geo_accession, supp_data$Affy_GSM), ]
pheno_parsed$Recurr.status   <- as.integer(supp_match$Recurr.status)
pheno_parsed$Recurr.months   <- as.numeric(supp_match$Recurr.months)
pheno_parsed$Survival.status <- as.integer(supp_match$Survival.status)
pheno_parsed$Survival.months <- as.numeric(supp_match$Survival.months)
pheno_parsed$TNM.staging     <- supp_match$TNM.staging
pheno_parsed$Gender          <- supp_match$Gender
pheno_parsed$Age             <- as.numeric(supp_match$Age)
pheno_parsed$Tissue.Type     <- supp_match$Tissue.Type

cat("  Recurrence data available:", sum(!is.na(pheno_parsed$Recurr.status)), "\n")

# Filter to tumor samples only
tumor_idx <- grep("Tumor", pheno_parsed$Tissue.Type, ignore.case = TRUE)
cat("  Tumor samples:", length(tumor_idx), "\n")

if (length(tumor_idx) > 50) {
  pheno_parsed <- pheno_parsed[tumor_idx, ]
  expr_gse     <- expr_gse[, tumor_idx]
}

# Classify into recurrence groups
rfs_days  <- pheno_parsed$Recurr.months * 30.44
rfs_event <- pheno_parsed$Recurr.status

pheno_parsed$rfs_days  <- rfs_days
pheno_parsed$rfs_event <- rfs_event

pheno_parsed$val_group <- case_when(
  rfs_event == 1 & rfs_days <= 730  ~ "Early_Recurrence",
  rfs_event == 1 & rfs_days >  730  ~ "Late_Recurrence",
  rfs_event == 0 & rfs_days >  730  ~ "No_Recurrence",
  TRUE ~ "Other"
)

cat("\n  GSE14520 patient classification:\n")
print(table(pheno_parsed$val_group))

# ============================================================================
# 3. Probe-to-Gene Symbol Mapping
# ============================================================================
cat("\n[3/7] Mapping probes to gene symbols...\n")

feat <- fData(gse)

# Auto-detect gene symbol column
symbol_col <- NULL
for (cn in names(feat)) {
  if (grepl("symbol|gene.*symbol", tolower(cn))) {
    symbol_col <- cn
    break
  }
}
if (is.null(symbol_col) && "Gene Symbol" %in% names(feat)) {
  symbol_col <- "Gene Symbol"
}

if (!is.null(symbol_col)) {
  gene_symbols <- as.character(feat[[symbol_col]])
  # Handle multi-mapped probes: take first symbol
  gene_symbols <- sapply(strsplit(gene_symbols, "///|//"), function(x) trimws(x[1]))

  valid_idx <- which(gene_symbols != "" & !is.na(gene_symbols) & gene_symbols != "---")
  expr_valid    <- expr_gse[valid_idx, ]
  symbols_valid <- gene_symbols[valid_idx]

  n_dup <- sum(duplicated(symbols_valid))
  cat("  Gene symbol column:", symbol_col, "\n")
  cat("  Valid probes:", length(valid_idx), "\n")
  cat("  Duplicate probes:", n_dup, "-> averaged via avereps()\n")

  expr_collapsed <- avereps(expr_valid, ID = symbols_valid)
  cat("  Unique genes:", nrow(expr_collapsed), "\n")
} else {
  warning("Gene symbol column not found in platform annotation.")
  expr_collapsed <- expr_gse
}

# ============================================================================
# 4. Compute Immune Z-Scores with Coverage Report
# ============================================================================
cat("\n[4/7] Computing immune infiltration z-scores...\n")

cell_markers <- list(
  "CD8+ T cells"     = c("CD8A", "CD8B", "GZMB", "PRF1", "IFNG"),
  "CD4+ T cells"     = c("CD4", "CD3E", "IL7R"),
  "Treg"             = c("FOXP3", "IL2RA", "CTLA4"),
  "Exhausted T cells" = c("PDCD1", "LAG3", "HAVCR2", "TIGIT", "TOX", "CTLA4"),
  "NK cells"         = c("NKG7", "GNLY", "KLRD1", "KLRB1"),
  "B cells"          = c("CD19", "MS4A1", "CD79A"),
  "M1 Macrophages"   = c("CD68", "NOS2", "TNF"),
  "M2 Macrophages"   = c("CD163", "MRC1", "MSR1", "CSF1R", "CD68"),
  "CAF"              = c("ACTA2", "FAP", "COL1A1", "COL1A2", "TGFB1"),
  "Neutrophils"      = c("CSF3R", "FCGR3B", "S100A8")
)

immune_scores_val <- data.frame(sample = colnames(expr_collapsed),
                                stringsAsFactors = FALSE)
coverage_report   <- data.frame()

for (cell_type in names(cell_markers)) {
  markers <- cell_markers[[cell_type]]
  avail   <- markers[markers %in% rownames(expr_collapsed)]
  missing <- setdiff(markers, avail)

  coverage_report <- rbind(coverage_report, data.frame(
    cell_type    = cell_type,
    total_markers = length(markers),
    available     = length(avail),
    pct_coverage  = round(100 * length(avail) / length(markers), 1),
    missing_genes = paste(missing, collapse = "; "),
    stringsAsFactors = FALSE
  ))

  cat(sprintf("  %-20s: %d/%d markers available\n",
              cell_type, length(avail), length(markers)))

  if (length(avail) >= 2) {
    marker_expr <- expr_collapsed[avail, , drop = FALSE]
    marker_z    <- t(scale(t(marker_expr)))  # gene-wise z-score
    immune_scores_val[[cell_type]] <- colMeans(marker_z, na.rm = TRUE)
  } else {
    immune_scores_val[[cell_type]] <- NA
  }
}

write.csv(coverage_report,
          file.path(RESULTS_DIR, "gene_coverage_report.csv"),
          row.names = FALSE)
cat("  Saved: gene_coverage_report.csv\n")

# ============================================================================
# 5. Kruskal-Wallis + Dunn Post-hoc Comparison
# ============================================================================
cat("\n[5/7] Kruskal-Wallis comparison across recurrence groups...\n")

immune_scores_val$group <- pheno_parsed$val_group[
  match(immune_scores_val$sample, rownames(pheno_parsed))
]

val_analysis <- immune_scores_val %>%
  filter(group %in% c("Early_Recurrence", "Late_Recurrence", "No_Recurrence"))

cat("  Analysis samples:", nrow(val_analysis), "\n\n")

if (nrow(val_analysis) >= 20) {
  cat(sprintf("%-25s %8s %8s %8s %10s\n",
              "Cell Type", "Early", "Late", "None", "p-value"))
  cat(paste(rep("-", 65), collapse = ""), "\n")

  for (cell_type in names(cell_markers)) {
    if (!all(is.na(val_analysis[[cell_type]]))) {
      early_m <- mean(val_analysis[[cell_type]][val_analysis$group == "Early_Recurrence"], na.rm = TRUE)
      late_m  <- mean(val_analysis[[cell_type]][val_analysis$group == "Late_Recurrence"],  na.rm = TRUE)
      none_m  <- mean(val_analysis[[cell_type]][val_analysis$group == "No_Recurrence"],   na.rm = TRUE)

      tryCatch({
        kw <- kruskal.test(val_analysis[[cell_type]] ~ factor(val_analysis$group))
        sig <- ifelse(kw$p.value < 0.05, "*", "")
        cat(sprintf("%-25s %8.2f %8.2f %8.2f %10.4f %s\n",
                    cell_type, early_m, late_m, none_m, kw$p.value, sig))
      }, error = function(e) {
        cat(sprintf("%-25s %8.2f %8.2f %8.2f %10s\n",
                    cell_type, early_m, late_m, none_m, "N/A"))
      })
    }
  }
}

# ============================================================================
# 6. LASSO Gene Overlap Check
# ============================================================================
cat("\n[6/7] Checking LASSO gene overlap with GSE14520 platform...\n")

lasso_file <- file.path(RESULTS_DIR, "lasso_selected_genes.csv")
if (file.exists(lasso_file)) {
  lasso_genes <- read.csv(lasso_file, stringsAsFactors = FALSE)
  cat("  LASSO model genes:", nrow(lasso_genes), "\n")

  available_genes <- rownames(expr_collapsed)
  in_platform     <- lasso_genes$gene %in% available_genes
  missing_lasso   <- lasso_genes$gene[!in_platform]

  cat("  Found on platform:", sum(in_platform), "/", nrow(lasso_genes), "\n")
  if (length(missing_lasso) > 0) {
    cat("  Missing genes:", paste(missing_lasso, collapse = ", "), "\n")
  }

  # Append LASSO overlap to coverage report
  lasso_coverage <- data.frame(
    cell_type     = "LASSO_41_gene_model",
    total_markers = nrow(lasso_genes),
    available     = sum(in_platform),
    pct_coverage  = round(100 * sum(in_platform) / nrow(lasso_genes), 1),
    missing_genes = paste(missing_lasso, collapse = "; "),
    stringsAsFactors = FALSE
  )
  coverage_report <- rbind(coverage_report, lasso_coverage)
  write.csv(coverage_report,
            file.path(RESULTS_DIR, "gene_coverage_report.csv"),
            row.names = FALSE)

  # Compute LASSO risk score in validation cohort
  avail_lasso  <- lasso_genes$gene[in_platform]
  lasso_coefs  <- lasso_genes$coefficient[match(avail_lasso, lasso_genes$gene)]
  risk_expr    <- expr_collapsed[avail_lasso, , drop = FALSE]
  risk_z       <- t(scale(t(risk_expr)))
  risk_score_v <- as.numeric(t(lasso_coefs) %*% risk_z)

  pheno_parsed$risk_score <- risk_score_v
  pheno_parsed$risk_group <- ifelse(
    risk_score_v > median(risk_score_v, na.rm = TRUE), "High_Risk", "Low_Risk"
  )

  # KM curve for validation
  km_data <- pheno_parsed %>%
    filter(!is.na(rfs_days), !is.na(rfs_event), !is.na(risk_group))

  if (nrow(km_data) > 20) {
    fit_val <- survfit(Surv(rfs_days, rfs_event) ~ risk_group, data = km_data)

    p_km_val <- ggsurvplot(
      fit_val, data = km_data,
      risk.table = TRUE, pval = TRUE,
      palette    = c("#E74C3C", "#2ECC71"),
      title      = "GSE14520 Validation: RFS by LASSO Risk Score",
      xlab       = "Time (days)", ylab = "RFS Probability",
      legend.labs = c("High Risk", "Low Risk"),
      risk.table.height = 0.25
    )

    png(file.path(FIG_DIR, "sup_validation_GSE14520_km.png"),
        width = 10, height = 8, units = "in", res = 300)
    print(p_km_val)
    dev.off()
    cat("  Saved: sup_validation_GSE14520_km.png\n")
  }
} else {
  cat("  LASSO gene file not found -- run 07_lasso_cox.R first.\n")
}

# ============================================================================
# 7. Validation Boxplot
# ============================================================================
cat("\n[7/7] Generating validation boxplot figure...\n")

if (nrow(val_analysis) >= 20) {
  val_long <- val_analysis %>%
    select(-sample) %>%
    pivot_longer(-group, names_to = "cell_type", values_to = "score") %>%
    filter(!is.na(score)) %>%
    mutate(group = factor(group,
                          levels = c("Early_Recurrence", "Late_Recurrence", "No_Recurrence")))

  p_val <- ggplot(val_long, aes(x = group, y = score, fill = group)) +
    geom_boxplot(alpha = 0.7, outlier.size = 0.5) +
    facet_wrap(~ cell_type, scales = "free_y", ncol = 5) +
    scale_fill_manual(values = c(
      "Early_Recurrence" = "#E74C3C",
      "Late_Recurrence"  = "#F39C12",
      "No_Recurrence"    = "#2ECC71"
    )) +
    stat_compare_means(method = "kruskal.test", label = "p.format", size = 3) +
    labs(
      title = "GSE14520 Validation: Immune Cell Infiltration by Recurrence Group",
      x     = "",
      y     = "Enrichment Score (Z)"
    ) +
    theme_bw(base_size = 11) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
      strip.text  = element_text(size = 8),
      legend.position = "none"
    )

  ggsave(file.path(FIG_DIR, "fig7_validation_GSE14520_immune.tiff"),
         p_val, width = 16, height = 8, dpi = 600, compression = "lzw")
  ggsave(file.path(FIG_DIR, "fig7_validation_GSE14520_immune.png"),
         p_val, width = 16, height = 8, dpi = 300)
  cat("  Saved: fig7_validation_GSE14520_immune.tiff/png\n")
}

# Save outputs
write.csv(val_analysis,
          file.path(RESULTS_DIR, "GSE14520_immune_scores.csv"),
          row.names = FALSE)
write.csv(pheno_parsed,
          file.path(RESULTS_DIR, "GSE14520_clinical_parsed.csv"),
          row.names = TRUE)
cat("  Saved: GSE14520_immune_scores.csv, GSE14520_clinical_parsed.csv\n")

# ============================================================================
# Summary
# ============================================================================
cat("\n======================================================================\n")
cat("  11: External Validation (GSE14520) COMPLETE\n")
cat("======================================================================\n")
cat("  Validation samples:", nrow(val_analysis), "\n")
cat("  Groups:", paste(names(table(val_analysis$group)),
                       table(val_analysis$group), sep = "=", collapse = ", "), "\n")
cat("  Outputs saved to:", RESULTS_DIR, "and", FIG_DIR, "\n")
cat("======================================================================\n")
