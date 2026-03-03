###############################################################################
# 10_incremental_value.R
#
# Title:       Incremental Prognostic Value: Clinical vs Gene vs Combined Model
# Author:      Jeong-Moo Lee
# Date:        2025
# Description: Evaluates whether the 41-gene LASSO risk score adds prognostic
#              value beyond conventional clinicopathologic variables.
#
#              Analyses performed:
#              1. Complete-case subset identification (stage + grade + age)
#              2. Three nested Cox models: clinical-only, gene-only, combined
#              3. C-index comparison with bootstrap 95% CI for delta-C
#              4. Likelihood ratio test (clinical vs combined)
#              5. Decision curve analysis (2-year landmark, dcurves package)
#              6. ROC comparison with DeLong test
#
# Inputs:      results/tables/clinical_with_groups.csv
#              results/tables/lasso_risk_scores.csv
#
# Outputs:     results/tables/incremental_cindex.csv
#              results/tables/model_comparison_summary.csv
#              figures/fig6a_ROC_model_comparison.tiff
#              figures/fig6b_decision_curve_analysis.tiff
#
# Usage:       source("R/10_incremental_value.R")
###############################################################################

# ============================================================================
# 0. Setup
# ============================================================================
cat("======================================================================\n")
cat("  10: Incremental Value Analysis\n")
cat("======================================================================\n\n")

suppressPackageStartupMessages({
  library(tidyverse)
  library(survival)
  library(pROC)
  library(ggplot2)
  library(dcurves)
})

RESULTS_DIR <- "results/tables"
FIG_DIR     <- "figures"
dir.create(RESULTS_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(FIG_DIR,     showWarnings = FALSE, recursive = TRUE)

# ============================================================================
# 1. Load Data
# ============================================================================
cat("[1/7] Loading data...\n")

clinical <- read.csv(file.path(RESULTS_DIR, "clinical_with_groups.csv"),
                     row.names = 1, stringsAsFactors = FALSE)

risk_scores <- read.csv(file.path(RESULTS_DIR, "lasso_risk_scores.csv"),
                        row.names = 1, stringsAsFactors = FALSE)

cat("  Clinical:", nrow(clinical), "samples\n")
cat("  Risk scores:", nrow(risk_scores), "samples\n")

# ============================================================================
# 2. Prepare Combined Dataset
# ============================================================================
cat("\n[2/7] Preparing complete-case dataset...\n")

merged <- clinical %>%
  rownames_to_column("bc") %>%
  filter(!is.na(dfs_days), !is.na(dfs_event))

# Match risk scores by truncated barcode
merged$risk_score <- risk_scores$risk_score[
  match(substr(rownames(risk_scores), 1, 15), substr(merged$bc, 1, 15))
]

# Derive clinical variables
merged$age <- as.numeric(merged$age_at_diagnosis) / 365.25

merged$stage_simple <- case_when(
  grepl("^Stage I$|^Stage IA$|^Stage IB$", merged$ajcc_pathologic_stage) ~ "I",
  grepl("^Stage II", merged$ajcc_pathologic_stage) ~ "II",
  grepl("^Stage III|^Stage IV", merged$ajcc_pathologic_stage) ~ "III+",
  TRUE ~ NA_character_
)

merged$grade_simple <- case_when(
  grepl("G1|G2", merged$tumor_grade) ~ "low",
  grepl("G3|G4", merged$tumor_grade) ~ "high",
  TRUE ~ NA_character_
)

# Complete-case filter
analysis_data <- merged %>%
  filter(!is.na(risk_score),
         !is.na(stage_simple),
         !is.na(grade_simple),
         !is.na(age))

cat("  Complete cases (n):", nrow(analysis_data), "\n")
cat("  DFS events:", sum(analysis_data$dfs_event == 1), "\n")
cat("  Stage distribution:\n")
print(table(analysis_data$stage_simple))
cat("  Grade distribution:\n")
print(table(analysis_data$grade_simple))

# ============================================================================
# 3. Build Cox Models
# ============================================================================
cat("\n[3/7] Building Cox models...\n")

# Model 1: Clinical only
cox_clinical <- coxph(
  Surv(dfs_days, dfs_event) ~ stage_simple + grade_simple + age,
  data = analysis_data
)
cat("  Model 1: Clinical only (stage + grade + age) -- fitted\n")

# Model 2: Gene risk score only
cox_gene <- coxph(
  Surv(dfs_days, dfs_event) ~ risk_score,
  data = analysis_data
)
cat("  Model 2: Gene risk score only -- fitted\n")

# Model 3: Combined
cox_combined <- coxph(
  Surv(dfs_days, dfs_event) ~ stage_simple + grade_simple + age + risk_score,
  data = analysis_data
)
cat("  Model 3: Combined (clinical + gene) -- fitted\n")

# ============================================================================
# 4. C-index Comparison
# ============================================================================
cat("\n[4/7] C-index comparison...\n")

ci_clinical <- summary(cox_clinical)$concordance
ci_gene     <- summary(cox_gene)$concordance
ci_combined <- summary(cox_combined)$concordance

cat(sprintf("  Clinical only: C = %.3f (SE = %.3f)\n", ci_clinical[1], ci_clinical[2]))
cat(sprintf("  Gene only:     C = %.3f (SE = %.3f)\n", ci_gene[1], ci_gene[2]))
cat(sprintf("  Combined:      C = %.3f (SE = %.3f)\n", ci_combined[1], ci_combined[2]))
cat(sprintf("  Delta-C (Combined - Clinical) = %.3f\n", ci_combined[1] - ci_clinical[1]))

# Likelihood ratio test: clinical vs combined
lrt <- anova(cox_clinical, cox_combined, test = "Chisq")
lrt_p <- lrt$`Pr(>|Chi|)`[2]
cat(sprintf("  LRT p-value: %s\n", format(lrt_p, digits = 3)))

# Bootstrap delta-C-index
cat("  Computing bootstrap delta-C (1000 iterations)...\n")
set.seed(42)
n_boot <- 1000
boot_delta_c <- numeric(n_boot)

for (i in seq_len(n_boot)) {
  idx <- sample(nrow(analysis_data), replace = TRUE)
  bd  <- analysis_data[idx, ]
  tryCatch({
    cox_c  <- coxph(Surv(dfs_days, dfs_event) ~ stage_simple + grade_simple + age,
                    data = bd)
    cox_cb <- coxph(Surv(dfs_days, dfs_event) ~ stage_simple + grade_simple + age + risk_score,
                    data = bd)
    boot_delta_c[i] <- summary(cox_cb)$concordance[1] - summary(cox_c)$concordance[1]
  }, error = function(e) { boot_delta_c[i] <<- NA })
}
boot_delta_c <- boot_delta_c[!is.na(boot_delta_c)]

cat(sprintf("  Bootstrap delta-C: mean=%.4f, 95%% CI=[%.4f, %.4f]\n",
            mean(boot_delta_c),
            quantile(boot_delta_c, 0.025),
            quantile(boot_delta_c, 0.975)))

# Save C-index results
cindex_results <- data.frame(
  model = c("Clinical_Only", "Gene_Only", "Combined",
            "Delta_C", "Delta_C_CI_lower", "Delta_C_CI_upper",
            "LRT_p_value"),
  value = c(
    round(ci_clinical[1], 4), round(ci_gene[1], 4), round(ci_combined[1], 4),
    round(ci_combined[1] - ci_clinical[1], 4),
    round(quantile(boot_delta_c, 0.025), 4),
    round(quantile(boot_delta_c, 0.975), 4),
    signif(lrt_p, 3)
  )
)
write.csv(cindex_results,
          file.path(RESULTS_DIR, "incremental_cindex.csv"),
          row.names = FALSE)
cat("  Saved: incremental_cindex.csv\n")

# ============================================================================
# 5. Decision Curve Analysis (2-year landmark)
# ============================================================================
cat("\n[5/7] Decision curve analysis (2-year landmark)...\n")

# Create 2-year binary outcome
analysis_data$event_2yr <- ifelse(
  analysis_data$dfs_event == 1 & analysis_data$dfs_days <= 730, 1, 0
)

# Exclude patients censored before 2 years
analysis_2yr <- analysis_data %>%
  filter(dfs_days > 730 | (dfs_event == 1 & dfs_days <= 730))

cat("  2-year landmark samples:", nrow(analysis_2yr), "\n")
cat("  Events at 2yr:", sum(analysis_2yr$event_2yr), "\n")

# Predicted probabilities
glm_clinical <- glm(event_2yr ~ stage_simple + grade_simple + age,
                    family = binomial, data = analysis_2yr)
glm_gene     <- glm(event_2yr ~ risk_score,
                    family = binomial, data = analysis_2yr)
glm_combined <- glm(event_2yr ~ stage_simple + grade_simple + age + risk_score,
                    family = binomial, data = analysis_2yr)

analysis_2yr$pred_clinical <- predict(glm_clinical, type = "response")
analysis_2yr$pred_gene     <- predict(glm_gene,     type = "response")
analysis_2yr$pred_combined <- predict(glm_combined,  type = "response")

tryCatch({
  dca_result <- dca(
    event_2yr ~ pred_clinical + pred_combined + pred_gene,
    data  = analysis_2yr,
    label = list(
      pred_clinical = "Clinical Only",
      pred_combined = "Clinical + Gene",
      pred_gene     = "Gene Only"
    )
  )

  p_dca <- plot(dca_result) +
    labs(
      title = "Decision Curve Analysis: 2-Year Early Recurrence",
      x     = "Threshold Probability",
      y     = "Net Benefit"
    ) +
    theme_minimal(base_size = 13)

  ggsave(file.path(FIG_DIR, "fig6b_decision_curve_analysis.tiff"),
         p_dca, width = 8, height = 6, dpi = 600, compression = "lzw")
  ggsave(file.path(FIG_DIR, "fig6b_decision_curve_analysis.png"),
         p_dca, width = 8, height = 6, dpi = 300)
  cat("  Saved: fig6b_decision_curve_analysis.tiff/png\n")
}, error = function(e) {
  cat("  DCA plot error:", e$message, "\n")
  cat("  Generating manual DCA...\n")

  # Manual DCA fallback
  thresholds <- seq(0.01, 0.80, by = 0.01)
  calc_nb <- function(pred, outcome, threshold) {
    pos <- pred >= threshold
    tp  <- sum(pos & outcome == 1)
    fp  <- sum(pos & outcome == 0)
    n   <- length(outcome)
    (tp / n) - (fp / n) * (threshold / (1 - threshold))
  }

  dca_df <- do.call(rbind, lapply(thresholds, function(t) {
    data.frame(
      threshold = t,
      model = c("Clinical Only", "Clinical + Gene", "Gene Only", "Treat All"),
      net_benefit = c(
        calc_nb(analysis_2yr$pred_clinical, analysis_2yr$event_2yr, t),
        calc_nb(analysis_2yr$pred_combined, analysis_2yr$event_2yr, t),
        calc_nb(analysis_2yr$pred_gene,     analysis_2yr$event_2yr, t),
        mean(analysis_2yr$event_2yr) - (1 - mean(analysis_2yr$event_2yr)) * (t / (1 - t))
      )
    )
  }))

  p_dca <- ggplot(dca_df, aes(x = threshold, y = net_benefit, color = model)) +
    geom_line(linewidth = 1) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
    scale_color_manual(values = c(
      "Clinical Only"    = "#3498DB",
      "Clinical + Gene"  = "#E74C3C",
      "Gene Only"        = "#F39C12",
      "Treat All"        = "#95A5A6"
    )) +
    labs(title = "Decision Curve Analysis: 2-Year Early Recurrence",
         x = "Threshold Probability", y = "Net Benefit", color = "Model") +
    xlim(0, 0.8) +
    theme_minimal(base_size = 13) +
    theme(legend.position = "bottom")

  ggsave(file.path(FIG_DIR, "fig6b_decision_curve_analysis.tiff"),
         p_dca, width = 8, height = 6, dpi = 600, compression = "lzw")
  ggsave(file.path(FIG_DIR, "fig6b_decision_curve_analysis.png"),
         p_dca, width = 8, height = 6, dpi = 300)
  cat("  Saved: fig6b_decision_curve_analysis.tiff/png (manual)\n")
})

# ============================================================================
# 6. ROC Comparison with DeLong Test
# ============================================================================
cat("\n[6/7] ROC comparison with DeLong test...\n")

roc_clin <- roc(analysis_2yr$event_2yr,
                predict(glm_clinical, type = "response"), quiet = TRUE)
roc_gene <- roc(analysis_2yr$event_2yr,
                predict(glm_gene, type = "response"), quiet = TRUE)
roc_comb <- roc(analysis_2yr$event_2yr,
                predict(glm_combined, type = "response"), quiet = TRUE)

delong_test <- roc.test(roc_clin, roc_comb, method = "delong")

cat(sprintf("  AUC Clinical: %.3f\n", auc(roc_clin)))
cat(sprintf("  AUC Gene:     %.3f\n", auc(roc_gene)))
cat(sprintf("  AUC Combined: %.3f\n", auc(roc_comb)))
cat(sprintf("  DeLong p (Clinical vs Combined): %.4f\n", delong_test$p.value))

# ROC comparison plot
tiff(file.path(FIG_DIR, "fig6a_ROC_model_comparison.tiff"),
     width = 7, height = 7, units = "in", res = 600, compression = "lzw")
plot(roc_clin, col = "#3498DB", lwd = 2, legacy.axes = TRUE,
     main = "Model Comparison: 2-Year Recurrence Prediction")
plot(roc_gene, col = "#F39C12", lwd = 2, add = TRUE)
plot(roc_comb, col = "#E74C3C", lwd = 2, add = TRUE)
legend("bottomright",
       legend = c(
         paste0("Clinical (AUC=", round(auc(roc_clin), 3), ")"),
         paste0("Gene (AUC=", round(auc(roc_gene), 3), ")"),
         paste0("Combined (AUC=", round(auc(roc_comb), 3), ")")
       ),
       col = c("#3498DB", "#F39C12", "#E74C3C"), lwd = 2, cex = 0.9)
dev.off()

# Also save PNG for quick viewing
png(file.path(FIG_DIR, "fig6a_ROC_model_comparison.png"),
    width = 7, height = 7, units = "in", res = 300)
plot(roc_clin, col = "#3498DB", lwd = 2, legacy.axes = TRUE,
     main = "Model Comparison: 2-Year Recurrence Prediction")
plot(roc_gene, col = "#F39C12", lwd = 2, add = TRUE)
plot(roc_comb, col = "#E74C3C", lwd = 2, add = TRUE)
legend("bottomright",
       legend = c(
         paste0("Clinical (AUC=", round(auc(roc_clin), 3), ")"),
         paste0("Gene (AUC=", round(auc(roc_gene), 3), ")"),
         paste0("Combined (AUC=", round(auc(roc_comb), 3), ")")
       ),
       col = c("#3498DB", "#F39C12", "#E74C3C"), lwd = 2, cex = 0.9)
dev.off()
cat("  Saved: fig6a_ROC_model_comparison.tiff/png\n")

# ============================================================================
# 7. Summary Table
# ============================================================================
cat("\n[7/7] Creating model comparison summary...\n")

summary_table <- data.frame(
  Model      = c("Clinical Only", "Gene Only", "Combined"),
  AUC_2yr    = c(round(auc(roc_clin), 3), round(auc(roc_gene), 3), round(auc(roc_comb), 3)),
  C_index_DFS = c(round(ci_clinical[1], 3), round(ci_gene[1], 3), round(ci_combined[1], 3)),
  N          = rep(nrow(analysis_data), 3),
  DeLong_p   = c(NA, NA, round(delong_test$p.value, 4)),
  LRT_p      = c(NA, NA, signif(lrt_p, 3)),
  stringsAsFactors = FALSE
)

cat("\n  === Final Model Comparison ===\n")
print(summary_table, row.names = FALSE)

write.csv(summary_table,
          file.path(RESULTS_DIR, "model_comparison_summary.csv"),
          row.names = FALSE)
cat("  Saved: model_comparison_summary.csv\n")

# ============================================================================
# Summary
# ============================================================================
cat("\n======================================================================\n")
cat("  10: Incremental Value Analysis COMPLETE\n")
cat("======================================================================\n")

cat(sprintf("\nC-index: Clinical %.3f -> Combined %.3f (delta=%.3f)\n",
            ci_clinical[1], ci_combined[1], ci_combined[1] - ci_clinical[1]))
cat(sprintf("Bootstrap delta-C 95%% CI: [%.4f, %.4f]\n",
            quantile(boot_delta_c, 0.025), quantile(boot_delta_c, 0.975)))
cat(sprintf("AUC (2yr): Clinical %.3f -> Combined %.3f (DeLong p=%.4f)\n",
            auc(roc_clin), auc(roc_comb), delong_test$p.value))

cat("\nOutputs saved to:", RESULTS_DIR, "and", FIG_DIR, "\n")
cat("======================================================================\n")
