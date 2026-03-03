###############################################################################
# 07_lasso_cox.R
#
# Title:       LASSO-Cox Prognostic Model with Hold-Out Validation
# Author:      HCC Recurrence Study Team
# Date:        2025
# Description: Builds a LASSO-penalised Cox regression model for disease-free
#              survival using immune-related DEGs as candidate features.
#              Uses a stratified 70/30 train/test split with ALL preprocessing
#              (scaling) performed on the training set only.
#
#              Pipeline:
#              (1) Filter candidate genes (padj < 0.05 from DESeq2)
#              (2) Stratified 70/30 train/test split
#              (3) LASSO-Cox regression on TRAIN set (10-fold CV for lambda)
#              (4) Risk score computation; C-index evaluation
#              (5) Time-dependent ROC (1, 2, 3, 5-year)
#              (6) Kaplan-Meier curves by risk group
#              (7) Bootstrap 95% CI for test AUC (binary 2-year landmark)
#              (8) Multivariate Cox with clinical covariates
#              (9) Gene functional annotation of selected genes
#
# Input:       results/vst_expression.csv
#              results/clinical_with_groups.csv
#              results/DEG_early_vs_none.csv
# Output:      results/lasso_selected_genes.csv
#              results/lasso_risk_scores.csv
#              results/holdout_results.csv
#              figures/fig_lasso_cv_plot.png
#              figures/fig_lasso_coefficients.png
#              figures/fig_lasso_km_dfs.png
#              figures/fig_lasso_timeROC.png
#              figures/fig_lasso_holdout_ROC.png
#              figures/fig_lasso_forest_plot.png
#
# Usage:       source("R/07_lasso_cox.R")
###############################################################################

# ============================================================================
# 0. Setup
# ============================================================================
cat("======================================================================\n")
cat("  Step 7: LASSO-Cox Prognostic Model\n")
cat("======================================================================\n\n")

suppressPackageStartupMessages({
  library(tidyverse)
  library(survival)
  library(survminer)
  library(glmnet)
  library(timeROC)
  library(pROC)
})

RESULTS_DIR <- "results"
FIG_DIR     <- "figures"
dir.create(RESULTS_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(FIG_DIR,     showWarnings = FALSE, recursive = TRUE)


# ============================================================================
# 1. Load Data
# ============================================================================
cat("[1/8] Loading data...\n")

clinical_file <- file.path(RESULTS_DIR, "clinical_with_groups.csv")
vst_file      <- file.path(RESULTS_DIR, "vst_expression.csv")
deg_file      <- file.path(RESULTS_DIR, "DEG_early_vs_none.csv")

stopifnot(file.exists(clinical_file))
stopifnot(file.exists(vst_file))
stopifnot(file.exists(deg_file))

clinical <- read.csv(clinical_file, row.names = 1, stringsAsFactors = FALSE)
vst_expr <- read.csv(vst_file, row.names = 1, check.names = FALSE)
deg_en   <- read.csv(deg_file, stringsAsFactors = FALSE)

cat("  Clinical:", nrow(clinical), "samples\n")
cat("  VST expression:", nrow(vst_expr), "genes x", ncol(vst_expr),
    "samples\n")
cat("  DEG results:", nrow(deg_en), "genes\n\n")


# ============================================================================
# 2. Prepare Survival Data
# ============================================================================
cat("[2/8] Preparing survival data...\n")

surv_data <- clinical %>%
  filter(!is.na(dfs_days), !is.na(dfs_event)) %>%
  mutate(
    dfs_time   = dfs_days,
    dfs_status = as.integer(dfs_event)
  )

cat("  DFS analysis cohort:", nrow(surv_data), "patients\n")
cat("  Events (recurrence):", sum(surv_data$dfs_status == 1), "\n")
cat("  Censored:", sum(surv_data$dfs_status == 0), "\n")

# Binary outcome for hold-out classification analysis
surv_data$early_binary <- ifelse(
  surv_data$recurrence_group == "Early_Recurrence", 1, 0
)


# ============================================================================
# 3. Candidate Gene Selection
# ============================================================================
cat("\n[3/8] Selecting candidate genes...\n")

candidate_genes <- deg_en %>%
  filter(!is.na(padj), padj < 0.05) %>%
  arrange(padj) %>%
  pull(gene)

# Keep only genes present in expression matrix
candidate_genes <- candidate_genes[candidate_genes %in% rownames(vst_expr)]
cat("  Candidate genes (padj < 0.05):", length(candidate_genes), "\n")

# Cap at 200 to avoid overfitting in small-n setting
if (length(candidate_genes) > 200) {
  candidate_genes <- candidate_genes[1:200]
  cat("  Capped at top 200 by padj\n")
}

# Match samples between expression and survival data
common_samples <- intersect(colnames(vst_expr), surv_data$barcode)
if (length(common_samples) < 10) {
  # Try truncated barcode matching
  short_vst  <- substr(colnames(vst_expr), 1, 15)
  short_surv <- substr(surv_data$barcode, 1, 15)
  matched_idx <- which(short_vst %in% short_surv)
  common_samples <- colnames(vst_expr)[matched_idx]
  surv_data <- surv_data[
    substr(surv_data$barcode, 1, 15) %in% substr(common_samples, 1, 15),
  ]
  surv_match <- match(substr(common_samples, 1, 15),
                      substr(surv_data$barcode, 1, 15))
  surv_data <- surv_data[surv_match, ]
}
cat("  Matched samples:", length(common_samples), "\n")

# Build expression matrix (samples x genes, raw -- not scaled yet)
expr_raw <- t(vst_expr[candidate_genes, common_samples])
y_binary <- surv_data$early_binary
n <- nrow(expr_raw)

cat("  Expression matrix:", nrow(expr_raw), "x", ncol(expr_raw), "\n\n")


# ============================================================================
# 4. Stratified 70/30 Train/Test Split
# ============================================================================
cat("[4/8] Creating stratified 70/30 train/test split...\n")

set.seed(2024)
idx_early    <- which(y_binary == 1)
idx_nonearly <- which(y_binary == 0)

train_early    <- sample(idx_early,    floor(0.7 * length(idx_early)))
train_nonearly <- sample(idx_nonearly, floor(0.7 * length(idx_nonearly)))
train_idx <- sort(c(train_early, train_nonearly))
test_idx  <- setdiff(1:n, train_idx)

X_train_raw <- expr_raw[train_idx, , drop = FALSE]
y_train     <- y_binary[train_idx]
X_test_raw  <- expr_raw[test_idx,  , drop = FALSE]
y_test      <- y_binary[test_idx]

surv_train <- surv_data[train_idx, ]
surv_test  <- surv_data[test_idx, ]

cat("  Train:", length(train_idx),
    "(Early:", sum(y_train == 1),
    "Non-Early:", sum(y_train == 0), ")\n")
cat("  Test: ", length(test_idx),
    "(Early:", sum(y_test == 1),
    "Non-Early:", sum(y_test == 0), ")\n\n")


# ============================================================================
# 5. LASSO-Cox on TRAIN Set Only
# ============================================================================
cat("[5/8] Training LASSO-Cox on training set...\n")

# Scale using TRAIN statistics only (no data leakage)
train_means <- colMeans(X_train_raw)
train_sds   <- apply(X_train_raw, 2, sd)
train_sds[train_sds == 0] <- 1

X_train_sc <- scale(X_train_raw, center = train_means, scale = train_sds)
X_test_sc  <- scale(X_test_raw,  center = train_means, scale = train_sds)

# LASSO-Cox with 10-fold cross-validation for lambda
y_surv_train <- Surv(surv_train$dfs_time, surv_train$dfs_status)

set.seed(42)
cv_fit <- cv.glmnet(X_train_sc, y_surv_train,
                    family = "cox", alpha = 1, nfolds = 10)

cat("  lambda.min:", round(cv_fit$lambda.min, 5), "\n")
cat("  lambda.1se:", round(cv_fit$lambda.1se, 5), "\n")

# Extract selected genes at lambda.min
coef_min <- coef(cv_fit, s = "lambda.min")
selected_genes <- rownames(coef_min)[which(coef_min[, 1] != 0)]
coefs <- coef_min[selected_genes, 1]

cat("  Selected genes (lambda.min):", length(selected_genes), "\n")

# At lambda.1se (more conservative)
coef_1se <- coef(cv_fit, s = "lambda.1se")
selected_1se <- rownames(coef_1se)[which(coef_1se[, 1] != 0)]
cat("  Selected genes (lambda.1se):", length(selected_1se), "\n")

# Gene coefficient table
gene_coef_df <- data.frame(
  gene = selected_genes, coefficient = coefs,
  stringsAsFactors = FALSE
) %>% arrange(desc(abs(coefficient)))

cat("\n  LASSO-selected gene coefficients:\n")
print(gene_coef_df, row.names = FALSE)

# Cross-validation plot
png(file.path(FIG_DIR, "fig_lasso_cv_plot.png"),
    width = 8, height = 6, units = "in", res = 300)
plot(cv_fit, main = "LASSO-Cox Cross-Validation")
abline(v = log(cv_fit$lambda.min), col = "red",  lty = 2)
abline(v = log(cv_fit$lambda.1se), col = "blue", lty = 2)
dev.off()
cat("\n  Saved: figures/fig_lasso_cv_plot.png\n")

# Coefficient barplot
if (length(selected_genes) > 0) {
  p_coef <- ggplot(gene_coef_df,
                   aes(x = reorder(gene, coefficient), y = coefficient,
                       fill = coefficient > 0)) +
    geom_bar(stat = "identity") +
    coord_flip() +
    scale_fill_manual(values = c("TRUE" = "#E74C3C", "FALSE" = "#3498DB"),
                      labels = c("Protective", "Risk"), name = "Effect") +
    labs(title = "LASSO-Cox Selected Genes", x = "", y = "Coefficient") +
    theme_bw()
  ggsave(file.path(FIG_DIR, "fig_lasso_coefficients.png"),
         p_coef,
         width = 8, height = max(4, length(selected_genes) * 0.3),
         dpi = 300)
  cat("  Saved: figures/fig_lasso_coefficients.png\n")
}


# ============================================================================
# 6. Risk Score, Kaplan-Meier, and Time-Dependent ROC
# ============================================================================
cat("\n[6/8] Computing risk scores and survival analysis...\n")

if (length(selected_genes) >= 2) {
  # Compute risk scores on full cohort
  X_full_sc <- scale(expr_raw, center = train_means, scale = train_sds)
  risk_score <- as.numeric(
    X_full_sc[, selected_genes, drop = FALSE] %*% coefs
  )
  surv_data$risk_score <- risk_score
  surv_data$risk_group <- ifelse(
    risk_score > median(risk_score), "High_Risk", "Low_Risk"
  )

  cat("  High Risk:", sum(surv_data$risk_group == "High_Risk"), "\n")
  cat("  Low Risk: ", sum(surv_data$risk_group == "Low_Risk"), "\n")

  # Kaplan-Meier: DFS by risk group
  fit_dfs <- survfit(Surv(dfs_time, dfs_status) ~ risk_group,
                     data = surv_data)
  p_km <- ggsurvplot(fit_dfs, data = surv_data,
                     risk.table = TRUE, pval = TRUE, conf.int = TRUE,
                     palette = c("#E74C3C", "#2ECC71"),
                     title = "Disease-Free Survival by LASSO Risk Score",
                     xlab = "Time (days)", ylab = "DFS Probability",
                     legend.labs = c("High Risk", "Low Risk"),
                     risk.table.height = 0.25)

  png(file.path(FIG_DIR, "fig_lasso_km_dfs.png"),
      width = 10, height = 8, units = "in", res = 300)
  print(p_km)
  dev.off()
  cat("  Saved: figures/fig_lasso_km_dfs.png\n")

  # Time-dependent ROC
  cat("  Computing time-dependent ROC...\n")
  tryCatch({
    roc_res <- timeROC(
      T     = surv_data$dfs_time,
      delta = surv_data$dfs_status,
      marker = surv_data$risk_score,
      cause = 1,
      times = c(365, 730, 1095, 1825),
      iid   = TRUE
    )
    auc_vals <- round(roc_res$AUC, 3)
    cat(sprintf("    1-year AUC: %.3f\n", auc_vals[1]))
    cat(sprintf("    2-year AUC: %.3f\n", auc_vals[2]))
    cat(sprintf("    3-year AUC: %.3f\n", auc_vals[3]))
    cat(sprintf("    5-year AUC: %.3f\n", auc_vals[4]))

    png(file.path(FIG_DIR, "fig_lasso_timeROC.png"),
        width = 8, height = 7, units = "in", res = 300)
    plot(roc_res, time = 365,  col = "#E74C3C", lwd = 2, title = FALSE)
    plot(roc_res, time = 730,  col = "#F39C12", lwd = 2, add = TRUE)
    plot(roc_res, time = 1095, col = "#3498DB", lwd = 2, add = TRUE)
    plot(roc_res, time = 1825, col = "#2ECC71", lwd = 2, add = TRUE)
    legend("bottomright",
           legend = c(paste0("1-yr AUC=", auc_vals[1]),
                      paste0("2-yr AUC=", auc_vals[2]),
                      paste0("3-yr AUC=", auc_vals[3]),
                      paste0("5-yr AUC=", auc_vals[4])),
           col = c("#E74C3C", "#F39C12", "#3498DB", "#2ECC71"), lwd = 2)
    title("Time-dependent ROC - LASSO Risk Score for DFS")
    dev.off()
    cat("  Saved: figures/fig_lasso_timeROC.png\n")
  }, error = function(e) {
    cat("  timeROC error:", conditionMessage(e), "\n")
  })
} else {
  cat("  WARNING: fewer than 2 genes selected; skipping risk score analysis\n")
}


# ============================================================================
# 7. Hold-Out Binary Classification + Bootstrap CI
# ============================================================================
cat("\n[7/8] Hold-out binary classification (2-year landmark)...\n")

# LASSO-Logistic on train set (binary: early vs non-early)
cv_logistic <- cv.glmnet(X_train_sc, y_train,
                         family = "binomial", alpha = 1,
                         nfolds = 10, type.measure = "auc")

cat("  Train CV AUC:", round(max(cv_logistic$cvm), 3), "\n")

# Predict on held-out test set
pred_test <- predict(cv_logistic, newx = X_test_sc,
                     s = "lambda.min", type = "response")[, 1]

roc_test <- roc(y_test, pred_test, quiet = TRUE)
auc_test <- round(auc(roc_test), 3)
cat("  Hold-out test AUC:", auc_test, "\n")

# Genes selected by logistic LASSO
coef_logistic <- coef(cv_logistic, s = "lambda.min")
selected_logistic <- rownames(coef_logistic)[
  which(coef_logistic[-1, 1] != 0) + 1
]
cat("  Genes selected (logistic):", length(selected_logistic), "\n")

# Bootstrap 95% CI on test predictions
set.seed(123)
n_boot <- 1000
boot_aucs <- numeric(n_boot)
for (i in seq_len(n_boot)) {
  idx <- sample(length(y_test), replace = TRUE)
  if (length(unique(y_test[idx])) < 2) next
  tryCatch({
    roc_b <- roc(y_test[idx], pred_test[idx], quiet = TRUE)
    boot_aucs[i] <- auc(roc_b)
  }, error = function(e) boot_aucs[i] <<- NA)
}
boot_aucs <- boot_aucs[!is.na(boot_aucs) & boot_aucs > 0]

ci_lower <- round(quantile(boot_aucs, 0.025), 3)
ci_upper <- round(quantile(boot_aucs, 0.975), 3)
cat("  Bootstrap 95% CI: [", ci_lower, ",", ci_upper, "]\n")

# ROC plot
png(file.path(FIG_DIR, "fig_lasso_holdout_ROC.png"),
    width = 6, height = 6, units = "in", res = 300)
plot(roc_test, col = "#E74C3C", lwd = 2,
     main = "Hold-Out Test Set ROC\n(LASSO-Logistic, 70/30 Split)",
     legacy.axes = TRUE)
text(0.3, 0.2, paste0("Test AUC = ", auc_test,
                       "\n95% CI [", ci_lower, ", ", ci_upper, "]"),
     cex = 1.1, col = "#E74C3C")
dev.off()
cat("  Saved: figures/fig_lasso_holdout_ROC.png\n")

# Save holdout metrics
holdout_results <- data.frame(
  metric = c("Holdout_AUC", "Bootstrap_AUC_mean",
             "Bootstrap_CI_lower", "Bootstrap_CI_upper",
             "n_train", "n_test",
             "n_genes_selected_cox", "n_genes_selected_logistic",
             "lambda_min_cox", "lambda_min_logistic"),
  value = c(auc_test, round(mean(boot_aucs), 4),
            ci_lower, ci_upper,
            length(train_idx), length(test_idx),
            length(selected_genes), length(selected_logistic),
            round(cv_fit$lambda.min, 6),
            round(cv_logistic$lambda.min, 6))
)
write.csv(holdout_results,
          file.path(RESULTS_DIR, "holdout_results.csv"),
          row.names = FALSE)
cat("  Saved: results/holdout_results.csv\n")


# ============================================================================
# 8. Multivariate Cox Regression + Gene Annotation
# ============================================================================
cat("\n[8/8] Multivariate Cox regression and gene annotation...\n")

if (length(selected_genes) >= 2) {
  # Add clinical covariates if available
  multi_data <- surv_data
  formula_parts <- "risk_score"

  # Age
  if ("age_at_diagnosis" %in% names(multi_data)) {
    multi_data$age <- as.numeric(multi_data$age_at_diagnosis) / 365.25
    if (sum(!is.na(multi_data$age)) > 50) {
      formula_parts <- c(formula_parts, "age")
    }
  }

  # Gender
  if ("gender" %in% names(multi_data) &&
      sum(!is.na(multi_data$gender)) > 50) {
    formula_parts <- c(formula_parts, "gender")
  }

  # Stage
  stage_col <- grep("^ajcc_pathologic_stage$", names(multi_data),
                    value = TRUE)
  if (length(stage_col) > 0) {
    multi_data$stage_simple <- ifelse(
      grepl("I$|IA$|IB$", multi_data[[stage_col[1]]]), "I",
      ifelse(grepl("II", multi_data[[stage_col[1]]]), "II", "III+")
    )
    if (length(unique(na.omit(multi_data$stage_simple))) > 1) {
      formula_parts <- c(formula_parts, "stage_simple")
    }
  }

  cox_formula <- as.formula(
    paste("Surv(dfs_time, dfs_status) ~",
          paste(formula_parts, collapse = " + "))
  )
  cat("  Cox formula:", deparse(cox_formula), "\n")

  multi_cox <- coxph(cox_formula, data = multi_data)
  cat("\n  Multivariate Cox results:\n")
  print(summary(multi_cox))

  # Forest plot
  cox_summary <- summary(multi_cox)
  forest_df <- data.frame(
    variable = rownames(cox_summary$coefficients),
    HR       = cox_summary$coefficients[, "exp(coef)"],
    lower    = cox_summary$conf.int[, "lower .95"],
    upper    = cox_summary$conf.int[, "upper .95"],
    pvalue   = cox_summary$coefficients[, "Pr(>|z|)"]
  )

  p_forest <- ggplot(forest_df,
                     aes(x = HR, y = reorder(variable, HR))) +
    geom_point(size = 3) +
    geom_errorbarh(aes(xmin = lower, xmax = upper), height = 0.2) +
    geom_vline(xintercept = 1, linetype = "dashed", color = "red") +
    labs(title = "Multivariate Cox Regression - Forest Plot",
         x = "Hazard Ratio (95% CI)", y = "") +
    theme_bw()
  ggsave(file.path(FIG_DIR, "fig_lasso_forest_plot.png"),
         p_forest,
         width = 8,
         height = max(3, nrow(forest_df) * 0.5 + 1),
         dpi = 300)
  cat("  Saved: figures/fig_lasso_forest_plot.png\n")

  # Gene functional annotation (brief lookup via org.Hs.eg.db)
  cat("\n  Gene annotation for selected genes:\n")
  tryCatch({
    suppressPackageStartupMessages(library(org.Hs.eg.db))
    gene_info <- AnnotationDbi::select(
      org.Hs.eg.db,
      keys    = selected_genes,
      columns = c("SYMBOL", "GENENAME", "ENTREZID"),
      keytype = "SYMBOL"
    )
    gene_coef_annotated <- gene_coef_df %>%
      left_join(gene_info, by = c("gene" = "SYMBOL")) %>%
      distinct(gene, .keep_all = TRUE)
    cat("  Annotated", nrow(gene_coef_annotated), "genes\n")
    print(gene_coef_annotated[, c("gene", "coefficient", "GENENAME")],
          row.names = FALSE)
  }, error = function(e) {
    cat("  Annotation lookup skipped:", conditionMessage(e), "\n")
    gene_coef_annotated <- gene_coef_df
  })
}

# ============================================================================
# Save Final Results
# ============================================================================
cat("\nSaving final results...\n")

write.csv(gene_coef_df,
          file.path(RESULTS_DIR, "lasso_selected_genes.csv"),
          row.names = FALSE)
cat("  Saved: results/lasso_selected_genes.csv\n")

if (length(selected_genes) >= 2) {
  out_cols <- c("risk_score", "risk_group", "dfs_time", "dfs_status",
                "recurrence_group")
  out_cols <- out_cols[out_cols %in% names(surv_data)]
  write.csv(surv_data[, out_cols],
            file.path(RESULTS_DIR, "lasso_risk_scores.csv"),
            row.names = TRUE)
  cat("  Saved: results/lasso_risk_scores.csv\n")
}

cat("\n======================================================================\n")
cat("  Step 7 complete: LASSO-Cox prognostic model\n")
if (length(selected_genes) >= 2) {
  cat("  Selected genes:", length(selected_genes), "\n")
  cat("  Hold-out test AUC:", auc_test, "[", ci_lower, "-", ci_upper, "]\n")
}
cat("  Results: ", RESULTS_DIR, "\n")
cat("  Figures: ", FIG_DIR, "\n")
cat("======================================================================\n")
