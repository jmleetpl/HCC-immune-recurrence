###############################################################################
# 09_sensitivity.R
#
# Title:       Sensitivity Analyses: Confounder Adjustment & Follow-up Robustness
# Author:      Jeong-Moo Lee
# Date:        2025
# Description: Tests the robustness of immune infiltration findings to clinical
#              confounders (stage, grade, age) and follow-up duration.
#
#              Analyses performed:
#              1. DESeq2 adjusted for stage + grade (Venn overlap with unadjusted)
#              2. Multivariable logistic regression: immune + stage + grade
#              3. Multivariable Cox regression:      immune + stage + grade + age
#              4. ssGSEA fully adjusted for purity + stage + grade
#              5. Follow-up sensitivity: restrict No Recurrence to >3yr, >5yr
#              6. Binary comparison (Early vs Non-Early)
#
# Inputs:      results/tables/clinical_with_groups.csv
#              results/tables/immune_infiltration_scores.csv
#              data/tcga_lihc_se.rds
#
# Outputs:     results/tables/immune_marker_independence.csv
#              results/tables/immune_cox_independence.csv
#              results/tables/followup_sensitivity.csv
#              results/tables/DEG_sensitivity_comparison.csv
#              results/tables/DEG_robust_overlap.csv
#              figures/fig5_forest_adjusted_immune.tiff
#              figures/sup_DEG_venn_unadj_vs_adj.png
#
# Usage:       source("R/09_sensitivity.R")
###############################################################################

# ============================================================================
# 0. Setup
# ============================================================================
cat("======================================================================\n")
cat("  09: Sensitivity Analysis -- Confounder Adjustment\n")
cat("======================================================================\n\n")

suppressPackageStartupMessages({
  library(tidyverse)
  library(DESeq2)
  library(SummarizedExperiment)
  library(survival)
  library(ggplot2)
  library(VennDiagram)
})

RESULTS_DIR  <- "results/tables"
FIG_DIR      <- "figures"
DATA_DIR     <- "data"
dir.create(RESULTS_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(FIG_DIR,     showWarnings = FALSE, recursive = TRUE)

# ============================================================================
# 1. Load Data
# ============================================================================
cat("[1/8] Loading data...\n")

clinical <- read.csv(file.path(RESULTS_DIR, "clinical_with_groups.csv"),
                     row.names = 1, stringsAsFactors = FALSE)

se_file <- file.path(DATA_DIR, "tcga_lihc_se.rds")
if (!file.exists(se_file)) stop("SummarizedExperiment RDS not found: ", se_file)

se_object    <- readRDS(se_file)
counts_full  <- assay(se_object, "unstranded")
gene_info    <- as.data.frame(rowData(se_object))
cat("  Loaded:", nrow(counts_full), "genes x", ncol(counts_full), "samples\n")

# Gene ID -> Symbol (protein-coding only)
pc_genes <- gene_info %>%
  filter(gene_type == "protein_coding", !duplicated(gene_name), gene_name != "")
common_ids     <- intersect(rownames(counts_full), pc_genes$gene_id)
counts_matrix  <- counts_full[common_ids, ]
rownames(counts_matrix) <- pc_genes$gene_name[match(common_ids, pc_genes$gene_id)]
cat("  Protein-coding genes:", nrow(counts_matrix), "\n")

# Filter to analysis samples
clinical_analysis <- clinical %>%
  filter(recurrence_group %in% c("Early_Recurrence", "Late_Recurrence", "No_Recurrence"))

matched_cols <- intersect(colnames(counts_matrix), rownames(clinical_analysis))
if (length(matched_cols) < 10) {
  short_counts <- substr(colnames(counts_matrix), 1, 15)
  short_clin   <- substr(rownames(clinical_analysis), 1, 15)
  matched_idx  <- which(short_counts %in% short_clin)
  matched_cols <- colnames(counts_matrix)[matched_idx]
}
counts_analysis <- counts_matrix[, matched_cols]
cat("  Matched samples:", ncol(counts_analysis), "\n")

# Low-expression filter
keep <- rowSums(counts_analysis >= 10) >= ceiling(ncol(counts_analysis) * 0.1)
counts_filtered <- counts_analysis[keep, ]
cat("  Genes after expression filter:", nrow(counts_filtered), "\n")

# ============================================================================
# 2. Clinical Covariates
# ============================================================================
cat("\n[2/8] Preparing clinical covariates...\n")

sample_groups <- clinical_analysis$recurrence_group[
  match(substr(matched_cols, 1, 15), substr(rownames(clinical_analysis), 1, 15))
]

stage_vals <- clinical_analysis$ajcc_pathologic_stage[
  match(substr(matched_cols, 1, 15), substr(rownames(clinical_analysis), 1, 15))
]
stage_simple <- case_when(
  grepl("^Stage I$|^Stage IA$|^Stage IB$", stage_vals) ~ "I",
  grepl("^Stage II", stage_vals)                        ~ "II",
  grepl("^Stage III|^Stage IV", stage_vals)             ~ "III_plus",
  TRUE ~ NA_character_
)

grade_vals <- clinical_analysis$tumor_grade[
  match(substr(matched_cols, 1, 15), substr(rownames(clinical_analysis), 1, 15))
]
grade_simple <- case_when(
  grepl("G1|G2", grade_vals) ~ "low",
  grepl("G3|G4", grade_vals) ~ "high",
  TRUE ~ NA_character_
)

cat("  Stage distribution:\n")
print(table(stage_simple, useNA = "always"))
cat("  Grade distribution:\n")
print(table(grade_simple, useNA = "always"))

# ============================================================================
# 3A. DESeq2: Unadjusted (Early vs No Recurrence)
# ============================================================================
cat("\n[3/8] DESeq2: Unadjusted model (Early vs No_Recurrence)...\n")

deg_comparison <- sample_groups %in% c("Early_Recurrence", "No_Recurrence")
counts_deg     <- counts_filtered[, deg_comparison]
groups_deg     <- sample_groups[deg_comparison]

col_data_unadj <- data.frame(
  condition = factor(groups_deg, levels = c("No_Recurrence", "Early_Recurrence")),
  row.names = colnames(counts_deg)
)

dds_unadj  <- DESeqDataSetFromMatrix(countData = counts_deg,
                                      colData   = col_data_unadj,
                                      design    = ~ condition)
dds_unadj  <- DESeq(dds_unadj)
res_unadj  <- results(dds_unadj,
                       contrast = c("condition", "Early_Recurrence", "No_Recurrence"))
res_unadj_df <- as.data.frame(res_unadj) %>%
  rownames_to_column("gene") %>%
  arrange(padj)

sig_unadj <- res_unadj_df %>%
  filter(!is.na(padj), padj < 0.05, abs(log2FoldChange) > 1) %>%
  pull(gene)
cat("  Unadjusted significant DEGs:", length(sig_unadj), "\n")

# ============================================================================
# 3B. DESeq2: Adjusted for stage + grade
# ============================================================================
cat("\n[4/8] DESeq2: Adjusted for stage + grade...\n")

stage_deg <- stage_simple[deg_comparison]
grade_deg <- grade_simple[deg_comparison]
has_covars <- !is.na(stage_deg) & !is.na(grade_deg)

if (sum(has_covars) >= 30) {
  counts_adj <- counts_deg[, has_covars]
  groups_adj <- groups_deg[has_covars]
  stage_adj  <- stage_deg[has_covars]
  grade_adj  <- grade_deg[has_covars]

  col_data_adj <- data.frame(
    condition = factor(groups_adj, levels = c("No_Recurrence", "Early_Recurrence")),
    stage     = factor(stage_adj),
    grade     = factor(grade_adj),
    row.names = colnames(counts_adj)
  )
  design_formula <- ~ stage + grade + condition

  cat("  Adjusted model samples:", ncol(counts_adj), "\n")

  keep_adj   <- rowSums(counts_adj >= 10) >= ceiling(ncol(counts_adj) * 0.1)
  counts_adj <- counts_adj[keep_adj, ]

  dds_adj <- DESeqDataSetFromMatrix(countData = counts_adj,
                                     colData   = col_data_adj,
                                     design    = design_formula)
  dds_adj    <- DESeq(dds_adj)
  res_adj    <- results(dds_adj,
                         contrast = c("condition", "Early_Recurrence", "No_Recurrence"))
  res_adj_df <- as.data.frame(res_adj) %>%
    rownames_to_column("gene") %>%
    arrange(padj)

  sig_adj <- res_adj_df %>%
    filter(!is.na(padj), padj < 0.05, abs(log2FoldChange) > 1) %>%
    pull(gene)
  cat("  Adjusted significant DEGs:", length(sig_adj), "\n")

  # --- Comparison: Unadjusted vs Adjusted ---
  common_genes <- intersect(sig_unadj, sig_adj)
  only_unadj   <- setdiff(sig_unadj, sig_adj)
  only_adj     <- setdiff(sig_adj, sig_unadj)
  cat("  Robust (overlap):", length(common_genes),
      " | Only unadjusted:", length(only_unadj),
      " | Only adjusted:", length(only_adj), "\n")

  # Venn diagram
  tryCatch({
    png(file.path(FIG_DIR, "sup_DEG_venn_unadj_vs_adj.png"),
        width = 6, height = 6, units = "in", res = 300)
    grid::grid.newpage()
    draw.pairwise.venn(
      area1      = length(sig_unadj),
      area2      = length(sig_adj),
      cross.area = length(common_genes),
      category   = c("Unadjusted", "Stage+Grade\nAdjusted"),
      fill       = c("#E74C3C", "#3498DB"),
      alpha      = 0.5, cat.cex = 1.2, cex = 1.5, fontface = "bold"
    )
    dev.off()
    cat("  Saved: sup_DEG_venn_unadj_vs_adj.png\n")
  }, error = function(e) cat("  Venn diagram error:", e$message, "\n"))

  # Save DEG comparison metrics
  comparison_df <- data.frame(
    metric = c("Unadjusted_DEG", "Adjusted_DEG", "Overlap_Robust",
               "Only_Unadjusted", "Only_Adjusted", "Adjusted_n_samples"),
    value  = c(length(sig_unadj), length(sig_adj), length(common_genes),
               length(only_unadj), length(only_adj), ncol(counts_adj))
  )
  write.csv(comparison_df,
            file.path(RESULTS_DIR, "DEG_sensitivity_comparison.csv"),
            row.names = FALSE)

  write.csv(res_adj_df,
            file.path(RESULTS_DIR, "DEG_early_vs_none_adjusted.csv"),
            row.names = FALSE)

  write.csv(data.frame(gene = common_genes),
            file.path(RESULTS_DIR, "DEG_robust_overlap.csv"),
            row.names = FALSE)
} else {
  cat("  WARNING: Only", sum(has_covars), "samples with stage+grade. Skipping.\n")
}

# ============================================================================
# 5. Immune Marker Independence (Multivariable Logistic Regression)
# ============================================================================
cat("\n[5/8] Immune marker independence: logistic regression...\n")

immune <- read.csv(file.path(RESULTS_DIR, "immune_infiltration_scores.csv"),
                   row.names = 1, check.names = FALSE)
immune$barcode <- rownames(immune)

immune_merged <- immune %>%
  inner_join(
    clinical_analysis %>%
      rownames_to_column("bc") %>%
      dplyr::select(bc, barcode, recurrence_group,
                    ajcc_pathologic_stage, tumor_grade),
    by = "barcode"
  )

immune_merged$early_binary <- ifelse(
  immune_merged$recurrence_group == "Early_Recurrence", 1, 0
)
immune_merged$stage_simple <- case_when(
  grepl("^Stage I$|^Stage IA$|^Stage IB$", immune_merged$ajcc_pathologic_stage) ~ "I",
  grepl("^Stage II", immune_merged$ajcc_pathologic_stage) ~ "II",
  grepl("^Stage III|^Stage IV", immune_merged$ajcc_pathologic_stage) ~ "III+",
  TRUE ~ NA_character_
)
immune_merged$grade_simple <- case_when(
  grepl("G1|G2", immune_merged$tumor_grade) ~ "low",
  grepl("G3|G4", immune_merged$tumor_grade) ~ "high",
  TRUE ~ NA_character_
)

immune_cols <- setdiff(colnames(immune), c("group", "barcode"))
cat("  Immune cell types:", length(immune_cols), "\n")

# 5A. Univariable logistic
uni_results <- list()
for (ct in immune_cols) {
  df <- immune_merged[!is.na(immune_merged[[ct]]), ]
  if (nrow(df) < 20) next
  m <- glm(early_binary ~ df[[ct]], family = binomial, data = df)
  s <- summary(m)$coefficients
  if (nrow(s) >= 2) {
    uni_results[[ct]] <- data.frame(
      cell_type = ct,
      OR_uni    = round(exp(s[2, "Estimate"]), 3),
      p_uni     = signif(s[2, "Pr(>|z|)"], 3),
      stringsAsFactors = FALSE
    )
  }
}
uni_df <- do.call(rbind, uni_results)
rownames(uni_df) <- NULL

# 5B. Multivariable logistic (immune + stage + grade)
multi_results <- list()
for (ct in immune_cols) {
  df <- immune_merged %>%
    filter(!is.na(!!sym(ct)), !is.na(stage_simple), !is.na(grade_simple))
  if (nrow(df) < 20) next
  tryCatch({
    f <- as.formula(paste0("early_binary ~ `", ct, "` + stage_simple + grade_simple"))
    m <- glm(f, family = binomial, data = df)
    s <- summary(m)$coefficients
    ct_row <- grep(ct, rownames(s), fixed = TRUE)
    if (length(ct_row) > 0) {
      ci <- confint.default(m)
      multi_results[[ct]] <- data.frame(
        cell_type = ct,
        OR_adj    = round(exp(s[ct_row, "Estimate"]), 3),
        OR_lower  = round(exp(ci[ct_row, 1]), 3),
        OR_upper  = round(exp(ci[ct_row, 2]), 3),
        p_adj     = signif(s[ct_row, "Pr(>|z|)"], 3),
        n         = nrow(df),
        stringsAsFactors = FALSE
      )
    }
  }, error = function(e) NULL)
}
multi_df <- do.call(rbind, multi_results)
rownames(multi_df) <- NULL

# Merge univariable + multivariable
independence_df <- uni_df %>%
  left_join(multi_df, by = "cell_type") %>%
  mutate(
    sig_uni = ifelse(p_uni < 0.05, "YES", "no"),
    sig_adj = ifelse(!is.na(p_adj) & p_adj < 0.05, "YES", "no")
  ) %>%
  arrange(p_adj)

write.csv(independence_df,
          file.path(RESULTS_DIR, "immune_marker_independence.csv"),
          row.names = FALSE)
cat("  Saved: immune_marker_independence.csv\n")

# ============================================================================
# 6. DFS Cox Model: Immune Score Independence
# ============================================================================
cat("\n[6/8] DFS Cox regression: immune + stage + grade + age...\n")

surv_merged <- immune_merged %>%
  inner_join(
    clinical_analysis %>%
      rownames_to_column("bc2") %>%
      dplyr::select(bc2, dfs_days, dfs_event, age_at_diagnosis),
    by = c("bc" = "bc2")
  ) %>%
  filter(!is.na(dfs_days), !is.na(dfs_event))

surv_merged$age <- as.numeric(surv_merged$age_at_diagnosis) / 365.25
cat("  Survival analysis samples:", nrow(surv_merged), "\n")

cox_results <- list()
for (ct in immune_cols) {
  df <- surv_merged %>%
    filter(!is.na(!!sym(ct)), !is.na(stage_simple), !is.na(grade_simple), !is.na(age))
  if (nrow(df) < 30) next
  tryCatch({
    # Univariate
    f_uni <- as.formula(paste0("Surv(dfs_days, dfs_event) ~ `", ct, "`"))
    cox_u <- coxph(f_uni, data = df)
    s_u   <- summary(cox_u)$coefficients

    # Multivariate
    f_multi <- as.formula(paste0(
      "Surv(dfs_days, dfs_event) ~ `", ct, "` + stage_simple + grade_simple + age"
    ))
    cox_m  <- coxph(f_multi, data = df)
    s_m    <- summary(cox_m)$coefficients
    ci_m   <- confint(cox_m)
    ct_row <- grep(ct, rownames(s_m), fixed = TRUE)

    if (length(ct_row) > 0) {
      cox_results[[ct]] <- data.frame(
        cell_type = ct,
        HR_uni    = round(exp(s_u[1, "coef"]), 3),
        p_uni     = signif(s_u[1, "Pr(>|z|)"], 3),
        HR_adj    = round(exp(s_m[ct_row, "coef"]), 3),
        HR_lower  = round(exp(ci_m[ct_row, 1]), 3),
        HR_upper  = round(exp(ci_m[ct_row, 2]), 3),
        p_adj     = signif(s_m[ct_row, "Pr(>|z|)"], 3),
        n         = nrow(df),
        stringsAsFactors = FALSE
      )
    }
  }, error = function(e) NULL)
}

cox_df <- do.call(rbind, cox_results)
rownames(cox_df) <- NULL
cox_df <- cox_df %>%
  mutate(
    sig_uni = ifelse(p_uni < 0.05, "YES", "no"),
    sig_adj = ifelse(p_adj < 0.05, "YES", "no")
  ) %>%
  arrange(p_adj)

write.csv(cox_df,
          file.path(RESULTS_DIR, "immune_cox_independence.csv"),
          row.names = FALSE)
cat("  Saved: immune_cox_independence.csv\n")

# ============================================================================
# 7. Follow-up Sensitivity & Binary Comparison
# ============================================================================
cat("\n[7/8] Follow-up duration sensitivity analysis...\n")

key_immune <- c("CD4+ T cells", "CD8+ T cells", "NK cells", "B cells")
key_immune <- intersect(key_immune, colnames(immune))

sensitivity_results <- data.frame()

for (col in key_immune) {
  # Original (all patients)
  p_orig <- kruskal.test(
    immune[[col]] ~ clinical[rownames(immune), "recurrence_group"]
  )$p.value

  # Restrict No Recurrence to >3 yr follow-up
  clin_3yr <- clinical %>%
    filter(recurrence_group != "No_Recurrence" | dfs_months > 36)
  idx_3yr  <- intersect(rownames(immune), rownames(clin_3yr))
  p_3yr    <- kruskal.test(immune[idx_3yr, col] ~ clin_3yr[idx_3yr, "recurrence_group"])$p.value

  # Restrict No Recurrence to >5 yr follow-up
  clin_5yr <- clinical %>%
    filter(recurrence_group != "No_Recurrence" | dfs_months > 60)
  idx_5yr  <- intersect(rownames(immune), rownames(clin_5yr))
  p_5yr    <- tryCatch(
    kruskal.test(immune[idx_5yr, col] ~ clin_5yr[idx_5yr, "recurrence_group"])$p.value,
    error = function(e) NA
  )

  sensitivity_results <- rbind(sensitivity_results, data.frame(
    cell_type  = col,
    p_original = round(p_orig, 6),
    n_original = length(intersect(rownames(immune), rownames(clinical))),
    p_3yr      = round(p_3yr, 6),
    n_3yr      = length(idx_3yr),
    p_5yr      = round(p_5yr, 6),
    n_5yr      = length(idx_5yr)
  ))
  cat(sprintf("  %s: Original p=%.4f, >3yr p=%.4f, >5yr p=%.4f\n",
              col, p_orig, p_3yr, ifelse(is.na(p_5yr), NA, p_5yr)))
}

# Binary comparison (Early vs Non-Early)
cat("\n  Binary comparison: Early vs Non-Early\n")
clinical$binary_group <- ifelse(
  clinical$recurrence_group == "Early_Recurrence", "Early", "Non_Early"
)

binary_results <- data.frame()
for (col in key_immune) {
  p_bin <- wilcox.test(
    immune[[col]] ~ clinical[rownames(immune), "binary_group"]
  )$p.value
  binary_results <- rbind(binary_results, data.frame(
    cell_type = col, p_binary = round(p_bin, 6)
  ))
  cat(sprintf("    %s: Wilcoxon p=%.5f\n", col, p_bin))
}

# Combine and save
followup_df <- sensitivity_results %>%
  left_join(binary_results, by = "cell_type")

write.csv(followup_df,
          file.path(RESULTS_DIR, "followup_sensitivity.csv"),
          row.names = FALSE)
cat("  Saved: followup_sensitivity.csv\n")

# ============================================================================
# 8. Forest Plot of Adjusted Immune Associations
# ============================================================================
cat("\n[8/8] Generating forest plot of adjusted immune markers...\n")

plot_df <- independence_df %>%
  filter(!is.na(OR_adj)) %>%
  mutate(
    cell_type = factor(cell_type, levels = rev(cell_type)),
    significance = ifelse(p_adj < 0.05, "p < 0.05", "NS")
  )

if (nrow(plot_df) > 0) {
  p_forest <- ggplot(plot_df, aes(x = OR_adj, y = cell_type)) +
    geom_vline(xintercept = 1, linetype = "dashed", color = "grey50") +
    geom_point(aes(color = significance), size = 3) +
    geom_errorbarh(aes(xmin = OR_lower, xmax = OR_upper, color = significance),
                   height = 0.2) +
    scale_color_manual(values = c("p < 0.05" = "#E74C3C", "NS" = "#95A5A6")) +
    labs(
      title = "Adjusted Odds Ratios for Early Recurrence",
      subtitle = "Logistic regression adjusted for stage + grade",
      x     = "Odds Ratio (95% CI)",
      y     = NULL,
      color = NULL
    ) +
    theme_bw(base_size = 12) +
    theme(
      legend.position  = "bottom",
      panel.grid.minor = element_blank()
    )

  ggsave(file.path(FIG_DIR, "fig5_forest_adjusted_immune.tiff"),
         p_forest, width = 8, height = 6, dpi = 600, compression = "lzw")
  ggsave(file.path(FIG_DIR, "fig5_forest_adjusted_immune.png"),
         p_forest, width = 8, height = 6, dpi = 300)
  cat("  Saved: fig5_forest_adjusted_immune.tiff/png\n")
}

# ============================================================================
# Summary
# ============================================================================
cat("\n======================================================================\n")
cat("  09: Sensitivity Analysis COMPLETE\n")
cat("======================================================================\n")

cat("\nDEG Sensitivity:\n")
cat("  Unadjusted DEGs:", length(sig_unadj), "\n")
if (exists("sig_adj")) {
  cat("  Adjusted DEGs:  ", length(sig_adj), "\n")
  cat("  Robust overlap: ", length(common_genes), "\n")
}

cat("\nImmune Independence (Logistic):\n")
cat("  Univariable significant:", sum(independence_df$sig_uni == "YES"),
    "/", nrow(independence_df), "\n")
cat("  Adjusted significant:  ", sum(independence_df$sig_adj == "YES", na.rm = TRUE),
    "/", nrow(independence_df), "\n")

cat("\nImmune Independence (Cox DFS):\n")
cat("  Univariable significant:", sum(cox_df$sig_uni == "YES"),
    "/", nrow(cox_df), "\n")
cat("  Adjusted significant:  ", sum(cox_df$sig_adj == "YES"),
    "/", nrow(cox_df), "\n")

cat("\nOutputs saved to:", RESULTS_DIR, "and", FIG_DIR, "\n")
cat("======================================================================\n")
