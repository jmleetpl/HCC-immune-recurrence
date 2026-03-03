###############################################################################
# 12_hoshida_overlap.R
#
# Title:       Hoshida Proliferation Class Overlap & Tumor Purity Analysis
# Author:      Jeong-Moo Lee
# Date:        2025
# Description: Evaluates the relationship between the Hoshida S2
#              (proliferation) molecular subclass and immune-low phenotype
#              to distinguish recurrence-associated biology from
#              proliferation-driven confounding.
#
#              Analyses performed:
#              1. Compute Hoshida S2 (proliferation, 20 genes) and S1
#                 (mesenchymal, 13 genes) scores as mean z-scores
#                 (Hoshida et al., Cancer Research 2009)
#              2. Compare S2 score across recurrence groups (KW test)
#              3. Correlate S2 with LASSO risk score (Spearman)
#              4. Correlate S2 with immune marker z-scores
#              5. S2-adjusted logistic regression for immune markers
#              6. Tumor purity (ESTIMATE)-immune correlations
#
# Inputs:      results/tables/clinical_with_groups.csv
#              results/tables/immune_infiltration_scores.csv
#              results/tables/lasso_risk_scores.csv
#              results/tables/vst_expression.csv
#              results/tables/ESTIMATE_scores.csv
#
# Outputs:     results/tables/hoshida_overlap.csv
#              results/tables/purity_immune_cors.csv
#
# Usage:       source("R/12_hoshida_overlap.R")
###############################################################################

# ============================================================================
# 0. Setup
# ============================================================================
cat("======================================================================\n")
cat("  12: Hoshida Proliferation Class Overlap & Purity Analysis\n")
cat("======================================================================\n\n")

suppressPackageStartupMessages({
  library(tidyverse)
})

RESULTS_DIR <- "results/tables"
dir.create(RESULTS_DIR, showWarnings = FALSE, recursive = TRUE)

# ============================================================================
# 1. Load Data
# ============================================================================
cat("[1/6] Loading data...\n")

clinical <- read.csv(file.path(RESULTS_DIR, "clinical_with_groups.csv"),
                     row.names = 1, stringsAsFactors = FALSE)

immune_scores <- read.csv(file.path(RESULTS_DIR, "immune_infiltration_scores.csv"),
                          row.names = 1, stringsAsFactors = FALSE, check.names = FALSE)

risk_scores <- read.csv(file.path(RESULTS_DIR, "lasso_risk_scores.csv"),
                        row.names = 1, stringsAsFactors = FALSE)

vst_path <- file.path(RESULTS_DIR, "vst_expression.csv")
vst_expr <- NULL
if (file.exists(vst_path)) {
  vst_expr <- read.csv(vst_path, row.names = 1, stringsAsFactors = FALSE,
                       check.names = FALSE)
  cat("  VST expression:", nrow(vst_expr), "genes x", ncol(vst_expr), "samples\n")
} else {
  stop("VST expression file not found: ", vst_path)
}

estimate_path   <- file.path(RESULTS_DIR, "ESTIMATE_scores.csv")
estimate_scores <- NULL
if (file.exists(estimate_path)) {
  estimate_scores <- read.csv(estimate_path, row.names = 1, stringsAsFactors = FALSE)
  cat("  ESTIMATE scores:", nrow(estimate_scores), "samples\n")
}

cat("  Clinical:", nrow(clinical), "patients\n")
cat("  Immune scores:", nrow(immune_scores), "samples\n")
cat("  Risk scores:", nrow(risk_scores), "samples\n\n")

# ============================================================================
# 2. Define Hoshida Signature Genes
# ============================================================================
cat("[2/6] Defining Hoshida signature gene sets...\n")

# Hoshida S2 (proliferation class) -- 20 representative genes
hoshida_s2_genes <- c("CCNB1", "CDC20", "TOP2A", "BUB1", "AURKB", "KIF20A",
                       "RACGAP1", "UBE2C", "CENPE", "TTK", "PBK", "PLK1",
                       "MELK", "NEK2", "KIF2C", "CDKN3", "MAD2L1", "BIRC5",
                       "RRM2", "MCM2")

# Hoshida S1 (mesenchymal/TGF-beta class) -- 13 representative genes
hoshida_s1_genes <- c("COL1A1", "COL1A2", "COL3A1", "COL5A2", "TGFBI",
                       "THBS2", "SPARC", "BGN", "DCN", "LUM",
                       "VCAN", "FBN1", "POSTN")

available_s2 <- intersect(hoshida_s2_genes, rownames(vst_expr))
available_s1 <- intersect(hoshida_s1_genes, rownames(vst_expr))
cat("  S2 (proliferation) genes available:", length(available_s2), "/",
    length(hoshida_s2_genes), "\n")
cat("  S1 (mesenchymal) genes available:  ", length(available_s1), "/",
    length(hoshida_s1_genes), "\n")

if (length(available_s2) < 5) {
  stop("Too few S2 genes available for meaningful analysis.")
}

# ============================================================================
# 3. Compute Hoshida Scores
# ============================================================================
cat("\n[3/6] Computing Hoshida subclass scores...\n")

common_samples <- intersect(colnames(vst_expr), rownames(clinical))
expr_sub <- as.data.frame(t(vst_expr[, common_samples]))

# S2 score: mean z-score of proliferation genes
s2_zscore <- scale(expr_sub[, available_s2])
s2_score  <- rowMeans(s2_zscore, na.rm = TRUE)

# S1 score: mean z-score of mesenchymal genes
s1_zscore <- scale(expr_sub[, available_s1])
s1_score  <- rowMeans(s1_zscore, na.rm = TRUE)

groups <- clinical[common_samples, "recurrence_group"]

# S2 by recurrence group
cat("\n  S2 (proliferation) score by group:\n")
s2_by_group <- tapply(s2_score, groups, mean)
print(round(s2_by_group, 3))
kw_s2 <- kruskal.test(s2_score ~ groups)
cat("  Kruskal-Wallis p:", format(kw_s2$p.value, digits = 3), "\n")

# S1 by recurrence group
cat("\n  S1 (mesenchymal) score by group:\n")
s1_by_group <- tapply(s1_score, groups, mean)
print(round(s1_by_group, 3))
kw_s1 <- kruskal.test(s1_score ~ groups)
cat("  Kruskal-Wallis p:", format(kw_s1$p.value, digits = 3), "\n")

# ============================================================================
# 4. Correlation with LASSO Risk Score
# ============================================================================
cat("\n[4/6] Correlating S2 with LASSO risk score...\n")

common_rs    <- intersect(names(s2_score), rownames(risk_scores))
cor_s2_risk  <- cor.test(s2_score[common_rs], risk_scores[common_rs, "risk_score"],
                         method = "spearman", exact = FALSE)
cat(sprintf("  S2 vs LASSO risk score: rho=%.3f, p=%s\n",
            cor_s2_risk$estimate, format(cor_s2_risk$p.value, digits = 3)))

# ============================================================================
# 5. S2 vs Immune Scores & Adjusted Logistic Regression
# ============================================================================
cat("\n[5/6] S2 vs immune marker correlations & adjusted logistic regression...\n")

common_imm  <- intersect(names(s2_score), rownames(immune_scores))
key_immune  <- c("CD4+ T cells", "CD8+ T cells", "NK cells", "B cells")
key_immune  <- intersect(key_immune, colnames(immune_scores))

# Spearman correlations: S2 vs immune
cat("\n  S2 score vs immune marker z-scores:\n")
s2_immune_cors <- data.frame()
for (col in key_immune) {
  cr <- cor.test(s2_score[common_imm], immune_scores[common_imm, col],
                 method = "spearman", exact = FALSE)
  s2_immune_cors <- rbind(s2_immune_cors, data.frame(
    cell_type = col,
    rho       = round(cr$estimate, 3),
    p_value   = cr$p.value
  ))
  cat(sprintf("    %s: rho=%.3f, p=%s\n",
              col, cr$estimate, format(cr$p.value, digits = 3)))
}

# S2-adjusted logistic regression
cat("\n  Immune scores adjusted for S2 (proliferation):\n")
cat("  Model: early_binary ~ immune_score + S2_score\n\n")

early_binary <- as.numeric(groups[common_imm] == "Early_Recurrence")
adj_results  <- data.frame()

for (col in key_immune) {
  imm_vals <- immune_scores[common_imm, col]
  s2_vals  <- s2_score[common_imm]

  # Unadjusted
  fit_unadj <- glm(early_binary ~ imm_vals, family = binomial)
  or_unadj  <- exp(coef(fit_unadj)[2])
  p_unadj   <- summary(fit_unadj)$coefficients[2, 4]

  # Adjusted for S2
  fit_adj <- glm(early_binary ~ imm_vals + s2_vals, family = binomial)
  or_adj  <- exp(coef(fit_adj)[2])
  p_adj   <- summary(fit_adj)$coefficients[2, 4]

  adj_results <- rbind(adj_results, data.frame(
    cell_type = col,
    OR_unadj  = round(or_unadj, 3),
    p_unadj   = round(p_unadj, 4),
    OR_adj_S2 = round(or_adj, 3),
    p_adj_S2  = round(p_adj, 4)
  ))

  cat(sprintf("    %s: OR_unadj=%.3f (p=%.4f) -> OR_adj_S2=%.3f (p=%.4f)\n",
              col, or_unadj, p_unadj, or_adj, p_adj))
}

# Compile Hoshida results
hoshida_results <- data.frame(
  Analysis = c(
    "S2 score: Early Recurrence mean",
    "S2 score: Late Recurrence mean",
    "S2 score: No Recurrence mean",
    "S2 score: KW p-value",
    "S1 score: Early Recurrence mean",
    "S1 score: Late Recurrence mean",
    "S1 score: No Recurrence mean",
    "S1 score: KW p-value",
    "S2 vs LASSO risk: Spearman rho",
    "S2 vs LASSO risk: p-value"
  ),
  Value = c(
    round(s2_by_group["Early_Recurrence"], 3),
    round(s2_by_group["Late_Recurrence"], 3),
    round(s2_by_group["No_Recurrence"], 3),
    format(kw_s2$p.value, digits = 3),
    round(s1_by_group["Early_Recurrence"], 3),
    round(s1_by_group["Late_Recurrence"], 3),
    round(s1_by_group["No_Recurrence"], 3),
    format(kw_s1$p.value, digits = 3),
    round(cor_s2_risk$estimate, 3),
    format(cor_s2_risk$p.value, digits = 3)
  )
)

# Append immune correlation rows
for (i in seq_len(nrow(s2_immune_cors))) {
  hoshida_results <- rbind(hoshida_results, data.frame(
    Analysis = paste0("S2 vs ", s2_immune_cors$cell_type[i], ": Spearman rho"),
    Value    = as.character(s2_immune_cors$rho[i])
  ))
}

# Append adjusted OR rows
for (i in seq_len(nrow(adj_results))) {
  hoshida_results <- rbind(hoshida_results, data.frame(
    Analysis = paste0(adj_results$cell_type[i], ": OR_adj_S2"),
    Value    = as.character(adj_results$OR_adj_S2[i])
  ))
  hoshida_results <- rbind(hoshida_results, data.frame(
    Analysis = paste0(adj_results$cell_type[i], ": p_adj_S2"),
    Value    = as.character(adj_results$p_adj_S2[i])
  ))
}

write.csv(hoshida_results,
          file.path(RESULTS_DIR, "hoshida_overlap.csv"),
          row.names = FALSE)
cat("\n  Saved: hoshida_overlap.csv\n")

# ============================================================================
# 6. Tumor Purity-Immune Correlations
# ============================================================================
cat("\n[6/6] Tumor purity (ESTIMATE) vs immune correlations...\n")

if (!is.null(estimate_scores)) {
  common_est <- intersect(rownames(estimate_scores), rownames(immune_scores))
  cat("  Matched samples:", length(common_est), "\n")

  # Identify purity column
  purity_col <- NULL
  for (cand in c("TumorPurity", "tumor_purity", "Purity")) {
    if (cand %in% colnames(estimate_scores)) {
      purity_col <- cand
      break
    }
  }
  if (is.null(purity_col)) {
    # Derive purity proxy from ESTIMATE score (inverse relationship)
    if ("ESTIMATEScore" %in% colnames(estimate_scores)) {
      estimate_scores$purity_proxy <- -estimate_scores$ESTIMATEScore
      purity_col <- "purity_proxy"
      cat("  Purity derived from ESTIMATEScore (inverse)\n")
    } else if ("ImmuneScore" %in% colnames(estimate_scores)) {
      estimate_scores$purity_proxy <- -estimate_scores$ImmuneScore
      purity_col <- "purity_proxy"
      cat("  Purity proxy from ImmuneScore (inverse)\n")
    }
  }

  if (!is.null(purity_col)) {
    purity_vals <- estimate_scores[common_est, purity_col]
    groups_est  <- clinical[common_est, "recurrence_group"]

    # Purity by group
    cat("\n  Purity (ESTIMATE) by recurrence group:\n")
    purity_by_group <- tapply(purity_vals, groups_est, mean, na.rm = TRUE)
    print(round(purity_by_group, 3))
    kw_purity <- kruskal.test(purity_vals ~ groups_est)
    cat("  KW p:", format(kw_purity$p.value, digits = 3), "\n\n")

    # Purity vs immune correlations
    cat("  Purity vs immune scores (Spearman):\n")
    all_immune_cols <- c("CD4+ T cells", "CD8+ T cells", "NK cells", "B cells",
                         "M1 Macrophages", "M2 Macrophages")
    all_immune_cols <- intersect(all_immune_cols, colnames(immune_scores))

    purity_immune_cors <- data.frame()
    for (col in all_immune_cols) {
      cr <- cor.test(purity_vals, immune_scores[common_est, col],
                     method = "spearman", exact = FALSE)
      purity_immune_cors <- rbind(purity_immune_cors, data.frame(
        cell_type = col,
        rho       = round(cr$estimate, 3),
        p_value   = cr$p.value
      ))
      cat(sprintf("    %s: rho=%.3f, p=%s\n",
                  col, cr$estimate, format(cr$p.value, digits = 3)))
    }

    # ESTIMATE components by group
    cat("\n  ESTIMATE components by group:\n")
    for (sc in c("StromalScore", "ImmuneScore", "ESTIMATEScore")) {
      if (sc %in% colnames(estimate_scores)) {
        vals    <- estimate_scores[common_est, sc]
        by_grp  <- tapply(vals, groups_est, mean, na.rm = TRUE)
        cat(sprintf("    %s: Early=%.1f, Late=%.1f, No=%.1f\n", sc,
                    by_grp["Early_Recurrence"],
                    by_grp["Late_Recurrence"],
                    by_grp["No_Recurrence"]))
      }
    }

    write.csv(purity_immune_cors,
              file.path(RESULTS_DIR, "purity_immune_cors.csv"),
              row.names = FALSE)
    cat("\n  Saved: purity_immune_cors.csv\n")
  } else {
    cat("  No suitable purity column found in ESTIMATE scores.\n")
  }
} else {
  cat("  ESTIMATE scores not available. Skipping purity analysis.\n")
}

# ============================================================================
# Summary
# ============================================================================
cat("\n======================================================================\n")
cat("  12: Hoshida Overlap & Purity Analysis COMPLETE\n")
cat("======================================================================\n")
cat("  S2 (proliferation) highest in: ", names(which.max(s2_by_group)), "\n")
cat("  S2 vs LASSO risk: rho=", round(cor_s2_risk$estimate, 3), "\n")
cat("  Outputs saved to:", RESULTS_DIR, "\n")
cat("======================================================================\n")
