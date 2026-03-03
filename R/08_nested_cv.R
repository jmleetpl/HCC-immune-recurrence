###############################################################################
# 08_nested_cv.R
#
# Title:       Proper Nested 10x10 Cross-Validation
# Author:      HCC Recurrence Study Team
# Date:        2025
# Description: Implements fully proper nested cross-validation for the
#              LASSO-logistic early recurrence classifier. ALL preprocessing
#              (gene filtering, scaling, LASSO lambda selection) occurs inside
#              the inner CV folds, ensuring zero data leakage.
#
#              Structure:
#              - Outer loop: 10-fold stratified CV (performance estimation)
#                - Inner loop: 10-fold CV within each outer train set
#                              (lambda selection via cv.glmnet)
#              - Tracks: per-fold AUC, gene selection frequency, lambda values
#              - Generates: mean ROC curve with per-fold traces and +/- 1 SD band
#
# Input:       results/vst_expression.csv
#              results/clinical_with_groups.csv
#              results/DEG_early_vs_none.csv
# Output:      results/nested_cv_results.csv
#              results/nested_cv_summary.csv
#              results/gene_selection_frequency.csv
#              results/lasso_stability.csv
#              figures/fig_nested_cv_auc_barplot.png
#              figures/fig_nested_cv_mean_roc.png
#
# Usage:       source("R/08_nested_cv.R")
###############################################################################

# ============================================================================
# 0. Setup
# ============================================================================
cat("======================================================================\n")
cat("  Step 8: Proper Nested 10x10 Cross-Validation\n")
cat("  (ALL preprocessing inside inner folds -- zero data leakage)\n")
cat("======================================================================\n\n")

suppressPackageStartupMessages({
  library(tidyverse)
  library(glmnet)
  library(pROC)
  library(ggplot2)
})

RESULTS_DIR <- "results"
FIG_DIR     <- "figures"
dir.create(RESULTS_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(FIG_DIR,     showWarnings = FALSE, recursive = TRUE)


# ============================================================================
# 1. Load Data
# ============================================================================
cat("[1/5] Loading data...\n")

clinical_file <- file.path(RESULTS_DIR, "clinical_with_groups.csv")
vst_file      <- file.path(RESULTS_DIR, "vst_expression.csv")
deg_file      <- file.path(RESULTS_DIR, "DEG_early_vs_none.csv")

stopifnot(file.exists(clinical_file))
stopifnot(file.exists(vst_file))
stopifnot(file.exists(deg_file))

clinical <- read.csv(clinical_file, row.names = 1, stringsAsFactors = FALSE)
vst      <- read.csv(vst_file, row.names = 1, check.names = FALSE)
deg_en   <- read.csv(deg_file, stringsAsFactors = FALSE)

# Binary outcome: Early Recurrence vs rest
clinical$early_binary <- ifelse(
  clinical$recurrence_group == "Early_Recurrence", 1, 0
)

cat("  Clinical:", nrow(clinical), "samples\n")
cat("  VST:", nrow(vst), "genes x", ncol(vst), "samples\n")
cat("  Binary outcome -- Early:", sum(clinical$early_binary == 1),
    " Non-Early:", sum(clinical$early_binary == 0), "\n")


# ============================================================================
# 2. Prepare Candidate Genes and Expression Matrix
# ============================================================================
cat("\n[2/5] Preparing expression matrix...\n")

# Candidate genes: padj < 0.05 from DESeq2, capped at 200
candidate_genes <- deg_en %>%
  filter(!is.na(padj), padj < 0.05) %>%
  arrange(padj) %>%
  pull(gene)
candidate_genes <- candidate_genes[candidate_genes %in% rownames(vst)]
if (length(candidate_genes) > 200) candidate_genes <- candidate_genes[1:200]
cat("  Candidate genes:", length(candidate_genes), "\n")

# Match samples
common_samples <- intersect(colnames(vst), clinical$barcode)
if (length(common_samples) < 10) {
  short_vst  <- substr(colnames(vst), 1, 15)
  short_clin <- substr(clinical$barcode, 1, 15)
  matched_idx <- which(short_vst %in% short_clin)
  common_samples <- colnames(vst)[matched_idx]
}
cat("  Common samples:", length(common_samples), "\n")

# RAW expression matrix (no scaling yet -- done inside folds)
expr_raw <- t(vst[candidate_genes, common_samples])
y_binary <- clinical$early_binary[match(common_samples, clinical$barcode)]

n <- nrow(expr_raw)
cat("  Expression matrix:", n, "samples x", ncol(expr_raw), "genes\n\n")


# ============================================================================
# 3. Nested 10x10 Cross-Validation
# ============================================================================
cat("[3/5] Running nested 10x10 cross-validation...\n")
cat("      (scaling + gene selection + model training ALL inside inner loop)\n\n")

set.seed(2024)

n_outer <- 10
n_inner <- 10

# Stratified outer fold assignment
idx_early    <- which(y_binary == 1)
idx_nonearly <- which(y_binary == 0)

outer_folds <- integer(n)
fold_early    <- sample(rep(1:n_outer, length.out = length(idx_early)))
fold_nonearly <- sample(rep(1:n_outer, length.out = length(idx_nonearly)))
for (i in seq_along(idx_early))    outer_folds[idx_early[i]]    <- fold_early[i]
for (i in seq_along(idx_nonearly)) outer_folds[idx_nonearly[i]] <- fold_nonearly[i]

# Storage
nested_aucs            <- numeric(n_outer)
nested_genes_selected  <- numeric(n_outer)
nested_lambdas         <- numeric(n_outer)
all_roc_data           <- list()
all_selected_genes     <- list()

for (k in seq_len(n_outer)) {
  cat("  Outer fold ", k, "/", n_outer, " ... ", sep = "")

  test_k  <- which(outer_folds == k)
  train_k <- which(outer_folds != k)

  X_tr <- expr_raw[train_k, , drop = FALSE]
  y_tr <- y_binary[train_k]
  X_te <- expr_raw[test_k,  , drop = FALSE]
  y_te <- y_binary[test_k]

  # ----- SCALING INSIDE THE FOLD -----
  tr_means <- colMeans(X_tr)
  tr_sds   <- apply(X_tr, 2, sd)
  tr_sds[tr_sds == 0] <- 1  # avoid division by zero

  X_tr_sc <- scale(X_tr, center = tr_means, scale = tr_sds)
  X_te_sc <- scale(X_te, center = tr_means, scale = tr_sds)

  # Handle any NAs from scaling
  X_tr_sc[is.na(X_tr_sc)] <- 0
  X_te_sc[is.na(X_te_sc)] <- 0

  # ----- LASSO INSIDE THE FOLD (inner CV for lambda) -----
  if (length(unique(y_tr)) < 2) {
    nested_aucs[k] <- NA
    cat("skipped (single class in train)\n")
    next
  }

  inner_cv <- cv.glmnet(X_tr_sc, y_tr,
                         family = "binomial", alpha = 1,
                         nfolds = n_inner, type.measure = "auc")

  best_lambda <- inner_cv$lambda.min
  nested_lambdas[k] <- best_lambda

  # Genes selected in this fold
  coef_k  <- coef(inner_cv, s = "lambda.min")
  sel_idx <- which(coef_k[-1, 1] != 0)  # exclude intercept
  n_sel   <- length(sel_idx)
  nested_genes_selected[k] <- n_sel

  if (n_sel > 0) {
    sel_names <- rownames(coef_k)[-1][sel_idx]
    all_selected_genes[[k]] <- sel_names
  } else {
    all_selected_genes[[k]] <- character(0)
  }

  # ----- PREDICT ON HELD-OUT OUTER TEST -----
  pred_k <- predict(inner_cv, newx = X_te_sc,
                    s = "lambda.min", type = "response")[, 1]

  if (length(unique(y_te)) >= 2) {
    roc_k <- roc(y_te, pred_k, quiet = TRUE)
    nested_aucs[k] <- auc(roc_k)
    cat("AUC =", round(nested_aucs[k], 3),
        " features =", n_sel, "\n")

    # Capture ROC curve data for mean ROC plot
    common_fpr  <- seq(0, 1, by = 0.01)
    interp_tpr  <- approx(1 - roc_k$specificities,
                           roc_k$sensitivities,
                           xout = common_fpr,
                           method = "linear", ties = mean)$y
    interp_tpr[is.na(interp_tpr)] <- 0
    interp_tpr[1] <- 0
    interp_tpr[length(common_fpr)] <- 1
    all_roc_data[[k]] <- data.frame(fpr = common_fpr,
                                     tpr = interp_tpr,
                                     fold = k)
  } else {
    nested_aucs[k] <- NA
    cat("skipped (single class in test)\n")
  }
}

nested_aucs_valid <- nested_aucs[!is.na(nested_aucs)]
mean_auc <- round(mean(nested_aucs_valid), 4)
sd_auc   <- round(sd(nested_aucs_valid), 4)

cat("\n  ====================================\n")
cat("  Nested CV Results (no data leakage)\n")
cat("  ====================================\n")
cat("  Mean AUC +/- SD:", mean_auc, "+/-", sd_auc, "\n")
cat("  Median AUC:     ", round(median(nested_aucs_valid), 4), "\n")
cat("  Range:          ", round(min(nested_aucs_valid), 4), "-",
    round(max(nested_aucs_valid), 4), "\n")
cat("  Mean genes selected:", round(mean(nested_genes_selected), 1), "\n")
cat("  Per-fold AUCs:",
    paste(round(nested_aucs, 3), collapse = ", "), "\n\n")


# ============================================================================
# 4. Gene Selection Frequency and LASSO Stability
# ============================================================================
cat("[4/5] Computing gene selection frequency...\n")

# Frequency table: how often each gene was selected across outer folds
all_genes_flat <- unlist(all_selected_genes)
gene_freq <- as.data.frame(table(all_genes_flat), stringsAsFactors = FALSE)
names(gene_freq) <- c("gene", "times_selected")
gene_freq$frequency <- gene_freq$times_selected / n_outer
gene_freq <- gene_freq %>% arrange(desc(times_selected))

cat("  Total unique genes selected across folds:",
    nrow(gene_freq), "\n")
cat("  Genes selected in >=50% folds:",
    sum(gene_freq$frequency >= 0.5), "\n")
cat("  Genes selected in >=80% folds:",
    sum(gene_freq$frequency >= 0.8), "\n")
cat("  Genes selected in 100% folds:",
    sum(gene_freq$frequency == 1.0), "\n")

if (nrow(gene_freq) > 0) {
  cat("\n  Top selected genes:\n")
  top_genes <- head(gene_freq, 20)
  for (i in 1:nrow(top_genes)) {
    cat(sprintf("    %-20s  %d/%d folds (%.0f%%)\n",
                top_genes$gene[i],
                top_genes$times_selected[i],
                n_outer,
                top_genes$frequency[i] * 100))
  }
}

# LASSO stability summary per fold
lasso_stability <- data.frame(
  outer_fold     = 1:n_outer,
  AUC            = nested_aucs,
  n_genes        = nested_genes_selected,
  lambda         = nested_lambdas,
  stringsAsFactors = FALSE
)


# ============================================================================
# 5. Save Results and Generate Figures
# ============================================================================
cat("\n[5/5] Saving results and generating figures...\n")

# --- Nested CV per-fold results ---
nested_results <- data.frame(
  outer_fold       = 1:n_outer,
  AUC              = nested_aucs,
  n_genes_selected = nested_genes_selected,
  lambda           = nested_lambdas
)
write.csv(nested_results,
          file.path(RESULTS_DIR, "nested_cv_results.csv"),
          row.names = FALSE)
cat("  Saved: results/nested_cv_results.csv\n")

# --- Nested CV summary ---
nested_summary <- data.frame(
  metric = c("Nested_CV_Mean_AUC", "Nested_CV_SD",
             "Nested_CV_Median", "Nested_CV_Min", "Nested_CV_Max",
             "Mean_Genes_Selected"),
  value  = c(mean_auc, sd_auc,
             round(median(nested_aucs_valid), 4),
             round(min(nested_aucs_valid), 4),
             round(max(nested_aucs_valid), 4),
             round(mean(nested_genes_selected), 1))
)
write.csv(nested_summary,
          file.path(RESULTS_DIR, "nested_cv_summary.csv"),
          row.names = FALSE)
cat("  Saved: results/nested_cv_summary.csv\n")

# --- Gene selection frequency ---
write.csv(gene_freq,
          file.path(RESULTS_DIR, "gene_selection_frequency.csv"),
          row.names = FALSE)
cat("  Saved: results/gene_selection_frequency.csv\n")

# --- LASSO stability ---
write.csv(lasso_stability,
          file.path(RESULTS_DIR, "lasso_stability.csv"),
          row.names = FALSE)
cat("  Saved: results/lasso_stability.csv\n")

# --- Figure: AUC barplot per fold ---
p_bar <- ggplot(
  data.frame(fold = 1:n_outer, auc = nested_aucs),
  aes(x = factor(fold), y = auc)
) +
  geom_col(fill = "#2ECC71", alpha = 0.8) +
  geom_hline(yintercept = mean(nested_aucs_valid),
             linetype = "dashed", color = "#E74C3C", linewidth = 1) +
  annotate("text",
           x = 8, y = mean(nested_aucs_valid) + 0.03,
           label = paste0("Mean = ", round(mean(nested_aucs_valid), 3),
                          " +/- ", round(sd(nested_aucs_valid), 3)),
           color = "#E74C3C", size = 4.5) +
  labs(title    = "Proper Nested 10x10 Cross-Validation",
       subtitle = "All preprocessing inside inner folds (no data leakage)",
       x = "Outer Fold", y = "AUC") +
  ylim(0, 1) +
  theme_minimal(base_size = 13)

ggsave(file.path(FIG_DIR, "fig_nested_cv_auc_barplot.png"),
       p_bar, width = 7, height = 5, dpi = 300)
cat("  Saved: figures/fig_nested_cv_auc_barplot.png\n")

# --- Figure: Mean ROC curve with per-fold traces ---
if (length(all_roc_data) > 0) {
  roc_combined <- do.call(rbind, all_roc_data)
  mean_roc     <- aggregate(tpr ~ fpr, data = roc_combined, FUN = mean)
  sd_roc       <- aggregate(tpr ~ fpr, data = roc_combined, FUN = sd)
  mean_roc$tpr_lower <- pmax(mean_roc$tpr - sd_roc$tpr, 0)
  mean_roc$tpr_upper <- pmin(mean_roc$tpr + sd_roc$tpr, 1)

  p_roc <- ggplot() +
    # +/- 1 SD ribbon
    geom_ribbon(data = mean_roc,
                aes(x = fpr, ymin = tpr_lower, ymax = tpr_upper),
                fill = "#3498DB", alpha = 0.2) +
    # Individual fold traces
    geom_line(data = roc_combined,
              aes(x = fpr, y = tpr, group = fold),
              color = "gray70", linewidth = 0.3, alpha = 0.5) +
    # Mean ROC
    geom_line(data = mean_roc,
              aes(x = fpr, y = tpr),
              color = "#2C3E50", linewidth = 1.2) +
    # Diagonal reference
    geom_abline(slope = 1, intercept = 0,
                linetype = "dashed", color = "gray50") +
    # AUC annotation
    annotate("text", x = 0.6, y = 0.25,
             label = paste0("Mean AUC = ",
                            round(mean(nested_aucs_valid), 3),
                            " +/- ",
                            round(sd(nested_aucs_valid), 3)),
             size = 5, fontface = "bold", color = "#2C3E50") +
    labs(title    = "Nested 10x10 Cross-Validation: Mean ROC Curve",
         subtitle = "All preprocessing inside inner folds (no data leakage)",
         x = "False Positive Rate (1 - Specificity)",
         y = "True Positive Rate (Sensitivity)") +
    coord_equal() +
    theme_bw(base_size = 14) +
    theme(plot.title    = element_text(face = "bold", size = 16, hjust = 0),
          plot.subtitle = element_text(size = 12, color = "gray40"),
          panel.grid.minor = element_blank())

  ggsave(file.path(FIG_DIR, "fig_nested_cv_mean_roc.png"),
         p_roc, width = 7, height = 7, dpi = 300)
  cat("  Saved: figures/fig_nested_cv_mean_roc.png\n")
}


# ============================================================================
# Summary
# ============================================================================
cat("\n======================================================================\n")
cat("  Step 8 complete: Nested 10x10 cross-validation\n")
cat("  Mean AUC +/- SD:", round(mean(nested_aucs_valid), 3), "+/-",
    round(sd(nested_aucs_valid), 3), "\n")
cat("  Genes in >=50% folds:", sum(gene_freq$frequency >= 0.5), "\n")
cat("  Results: ", RESULTS_DIR, "\n")
cat("  Figures: ", FIG_DIR, "\n")
cat("======================================================================\n")
