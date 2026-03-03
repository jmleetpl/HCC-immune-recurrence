###############################################################################
# 04_immune_infiltration.R
#
# Title:       Immune Cell Infiltration Scoring and Statistical Comparison
# Author:      HCC Recurrence Study Team
# Date:        2025
# Description: Computes z-score-based immune cell infiltration scores for
#              10 cell types using curated marker gene sets, performs
#              Kruskal-Wallis tests across recurrence groups, conducts
#              post-hoc Dunn's tests with Benjamini-Hochberg correction,
#              and generates a heatmap and boxplots.
#
# Input:       results/tpm_analysis_samples.csv  (or results/vst_expression.csv)
#              results/clinical_with_groups.csv
#
# Output:      results/immune_infiltration_scores.csv
#              results/immune_kruskal_wallis.csv
#              results/dunn_posthoc.csv
#              figures/immune_heatmap.png
#              figures/immune_boxplots.png
#              figures/immune_boxplots_significant.png
#
# Usage:       source("R/04_immune_infiltration.R")
###############################################################################

# ============================================================================
# 0. Setup
# ============================================================================
cat("======================================================================\n")
cat("  Step 4: Immune Cell Infiltration Scoring\n")
cat("======================================================================\n\n")

suppressPackageStartupMessages({
  library(tidyverse)
  library(pheatmap)
  library(ggpubr)
  library(dunn.test)
})

RESULTS_DIR <- "results"
FIG_DIR     <- "figures"
dir.create(RESULTS_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

# ============================================================================
# 1. Load Data
# ============================================================================
cat("[1/7] Loading expression and clinical data...\n")

# Clinical data
clin_file <- file.path(RESULTS_DIR, "clinical_with_groups.csv")
if (!file.exists(clin_file)) {
  stop("File not found: ", clin_file,
       "\n  Please run R/02_preprocess.R first.")
}
clinical <- read.csv(clin_file, row.names = 1, stringsAsFactors = FALSE)
clinical_analysis <- clinical %>%
  filter(recurrence_group %in% c("Early_Recurrence", "Late_Recurrence",
                                  "No_Recurrence"))

# Expression data (prefer TPM, fall back to VST)
tpm_file <- file.path(RESULTS_DIR, "tpm_analysis_samples.csv")
vst_file <- file.path(RESULTS_DIR, "vst_expression.csv")

if (file.exists(tpm_file)) {
  cat("  Using TPM expression matrix\n")
  expr_matrix <- as.matrix(read.csv(tpm_file, row.names = 1, check.names = FALSE))
  use_log <- TRUE  # Will log2-transform TPM
} else if (file.exists(vst_file)) {
  cat("  Using VST-normalized expression matrix\n")
  expr_matrix <- as.matrix(read.csv(vst_file, row.names = 1, check.names = FALSE))
  use_log <- FALSE  # VST is already transformed
} else {
  stop("No expression matrix found.\n",
       "  Need either: results/tpm_analysis_samples.csv\n",
       "           or: results/vst_expression.csv\n",
       "  Please run R/02_preprocess.R first.")
}

cat("  Expression matrix:", nrow(expr_matrix), "genes x",
    ncol(expr_matrix), "samples\n")
cat("  Clinical analysis:", nrow(clinical_analysis), "patients\n")

# Match samples
matched_cols <- intersect(colnames(expr_matrix), rownames(clinical_analysis))
if (length(matched_cols) < 10) {
  short_expr <- substr(colnames(expr_matrix), 1, 15)
  short_clin <- substr(rownames(clinical_analysis), 1, 15)
  matched_idx <- which(short_expr %in% short_clin)
  matched_cols <- colnames(expr_matrix)[matched_idx]
}

expr_matched <- expr_matrix[, matched_cols]
sample_groups <- clinical_analysis$recurrence_group[
  match(substr(matched_cols, 1, 15), substr(rownames(clinical_analysis), 1, 15))
]

cat("  Matched samples for scoring:", length(matched_cols), "\n")
cat("    Early:", sum(sample_groups == "Early_Recurrence"), "\n")
cat("    Late: ", sum(sample_groups == "Late_Recurrence"), "\n")
cat("    None: ", sum(sample_groups == "No_Recurrence"), "\n")

# ============================================================================
# 2. Define Marker Gene Sets (10 Cell Types)
# ============================================================================
cat("\n[2/7] Defining immune cell marker gene sets...\n")

cell_signatures <- list(
  "CD8+ T cells"     = c("CD8A", "CD8B", "GZMB", "PRF1", "IFNG"),
  "CD4+ T cells"     = c("CD4", "CD3E", "IL7R"),
  "Treg"             = c("FOXP3", "IL2RA", "CTLA4"),
  "NK cells"         = c("NKG7", "GNLY", "KLRD1", "KLRB1"),
  "B cells"          = c("CD19", "MS4A1", "CD79A"),
  "M1 Macrophages"   = c("CD68", "NOS2", "TNF"),
  "M2 Macrophages"   = c("CD163", "MRC1", "MSR1", "CSF1R", "CD68"),
  "CAF"              = c("ACTA2", "FAP", "COL1A1", "COL1A2", "TGFB1"),
  "Neutrophils"      = c("CSF3R", "FCGR3B", "S100A8", "S100A9"),
  "Exhausted T cells" = c("PDCD1", "LAG3", "HAVCR2", "TIGIT", "TOX", "CTLA4")
)

cat("  Cell types defined:", length(cell_signatures), "\n")
for (ct in names(cell_signatures)) {
  markers <- cell_signatures[[ct]]
  avail   <- sum(markers %in% rownames(expr_matched))
  cat(sprintf("    %-22s: %d / %d markers available\n",
              ct, avail, length(markers)))
}

# ============================================================================
# 3. Compute Z-Score Based Immune Scores
# ============================================================================
cat("\n[3/7] Computing z-score-based immune infiltration scores...\n")

# Log-transform TPM if needed
if (use_log) {
  expr_scored <- log2(expr_matched + 1)
} else {
  expr_scored <- expr_matched
}

# Compute scores: for each cell type, z-score each marker gene across samples,
# then take the mean z-score as the composite score
immune_scores <- data.frame(
  sample = matched_cols,
  recurrence_group = sample_groups,
  stringsAsFactors = FALSE
)

for (cell_type in names(cell_signatures)) {
  markers <- cell_signatures[[cell_type]]
  avail_markers <- markers[markers %in% rownames(expr_scored)]

  if (length(avail_markers) >= 2) {
    marker_expr <- expr_scored[avail_markers, , drop = FALSE]
    # Z-score each gene across all samples (row-wise standardization)
    marker_z <- t(scale(t(marker_expr)))
    # Mean z-score per sample
    immune_scores[[cell_type]] <- colMeans(marker_z, na.rm = TRUE)
  } else if (length(avail_markers) == 1) {
    vals <- as.numeric(expr_scored[avail_markers, ])
    immune_scores[[cell_type]] <- (vals - mean(vals, na.rm = TRUE)) /
                                    sd(vals, na.rm = TRUE)
    cat("    WARNING:", cell_type, "has only 1 marker -- using single gene z-score\n")
  } else {
    immune_scores[[cell_type]] <- NA_real_
    cat("    WARNING:", cell_type, "has no available markers\n")
  }
}

# ============================================================================
# 4. Kruskal-Wallis Tests
# ============================================================================
cat("\n[4/7] Kruskal-Wallis tests across recurrence groups...\n")

cell_types <- names(cell_signatures)

kw_results <- data.frame(
  cell_type    = character(),
  mean_early   = numeric(),
  mean_late    = numeric(),
  mean_none    = numeric(),
  kw_statistic = numeric(),
  kw_p_value   = numeric(),
  stringsAsFactors = FALSE
)

cat(sprintf("\n  %-25s %8s %8s %8s %12s  %s\n",
            "Cell Type", "Early", "Late", "None", "p-value", ""))
cat("  ", strrep("-", 75), "\n")

for (ct in cell_types) {
  if (all(is.na(immune_scores[[ct]]))) next

  early_vals <- immune_scores[[ct]][immune_scores$recurrence_group == "Early_Recurrence"]
  late_vals  <- immune_scores[[ct]][immune_scores$recurrence_group == "Late_Recurrence"]
  none_vals  <- immune_scores[[ct]][immune_scores$recurrence_group == "No_Recurrence"]

  kw <- kruskal.test(
    immune_scores[[ct]] ~ factor(immune_scores$recurrence_group)
  )

  sig_str <- ifelse(kw$p.value < 0.001, " ***",
             ifelse(kw$p.value < 0.01,  " **",
             ifelse(kw$p.value < 0.05,  " *", "")))

  cat(sprintf("  %-25s %8.3f %8.3f %8.3f %12.4e%s\n",
              ct,
              mean(early_vals, na.rm = TRUE),
              mean(late_vals, na.rm = TRUE),
              mean(none_vals, na.rm = TRUE),
              kw$p.value,
              sig_str))

  kw_results <- rbind(kw_results, data.frame(
    cell_type    = ct,
    mean_early   = mean(early_vals, na.rm = TRUE),
    mean_late    = mean(late_vals, na.rm = TRUE),
    mean_none    = mean(none_vals, na.rm = TRUE),
    kw_statistic = kw$statistic,
    kw_p_value   = kw$p.value,
    stringsAsFactors = FALSE
  ))
}

# Adjust for multiple testing
kw_results$kw_p_adj <- p.adjust(kw_results$kw_p_value, method = "BH")
kw_results$significant <- kw_results$kw_p_adj < 0.05

write.csv(kw_results,
          file.path(RESULTS_DIR, "immune_kruskal_wallis.csv"),
          row.names = FALSE)
cat("\n  Saved: results/immune_kruskal_wallis.csv\n")
cat("  Significant cell types (BH-adjusted p < 0.05):",
    sum(kw_results$significant), "/", nrow(kw_results), "\n")

# ============================================================================
# 5. Post-Hoc Dunn's Tests
# ============================================================================
cat("\n[5/7] Post-hoc Dunn's tests with BH correction...\n")

dunn_results <- data.frame()

for (ct in cell_types) {
  if (all(is.na(immune_scores[[ct]]))) next

  # Only run Dunn's if KW was significant
  kw_p <- kw_results$kw_p_value[kw_results$cell_type == ct]
  if (is.na(kw_p) || kw_p >= 0.05) next

  tryCatch({
    # dunn.test returns pairwise comparisons
    dt <- dunn.test(
      x = immune_scores[[ct]],
      g = factor(immune_scores$recurrence_group),
      method = "bh",
      kw = FALSE,
      table = FALSE
    )

    for (j in seq_along(dt$comparisons)) {
      dunn_results <- rbind(dunn_results, data.frame(
        cell_type    = ct,
        comparison   = dt$comparisons[j],
        z_statistic  = dt$Z[j],
        p_unadjusted = dt$P[j],
        p_adjusted   = dt$P.adjusted[j],
        stringsAsFactors = FALSE
      ))
    }
  }, error = function(e) {
    cat("    Dunn's test error for", ct, ":", e$message, "\n")
  })
}

if (nrow(dunn_results) > 0) {
  dunn_results$significant <- dunn_results$p_adjusted < 0.05

  write.csv(dunn_results,
            file.path(RESULTS_DIR, "dunn_posthoc.csv"),
            row.names = FALSE)

  cat("  Post-hoc results:\n")
  cat(sprintf("  %-25s %-35s %12s %12s  %s\n",
              "Cell Type", "Comparison", "Z", "p.adj", ""))
  cat("  ", strrep("-", 95), "\n")
  for (i in seq_len(nrow(dunn_results))) {
    sig <- ifelse(dunn_results$significant[i], " *", "")
    cat(sprintf("  %-25s %-35s %12.3f %12.4e%s\n",
                dunn_results$cell_type[i],
                dunn_results$comparison[i],
                dunn_results$z_statistic[i],
                dunn_results$p_adjusted[i],
                sig))
  }
  cat("\n  Saved: results/dunn_posthoc.csv\n")
} else {
  cat("  No cell types were significant at KW level; Dunn's test skipped.\n")
}

# ============================================================================
# 6. Generate Heatmap
# ============================================================================
cat("\n[6/7] Generating immune score heatmap...\n")

# Prepare heatmap matrix (cell types x samples)
score_cols <- setdiff(names(immune_scores), c("sample", "recurrence_group"))
score_cols <- score_cols[!sapply(immune_scores[score_cols], function(x) all(is.na(x)))]

hm_matrix <- t(as.matrix(immune_scores[, score_cols]))
colnames(hm_matrix) <- immune_scores$sample

# Annotation
anno_col <- data.frame(
  Group = factor(immune_scores$recurrence_group,
                 levels = c("Early_Recurrence", "Late_Recurrence",
                            "No_Recurrence")),
  row.names = immune_scores$sample
)
anno_colors <- list(
  Group = c(
    "Early_Recurrence" = "#E74C3C",
    "Late_Recurrence"  = "#F39C12",
    "No_Recurrence"    = "#2ECC71"
  )
)

# Order samples by group
sample_order <- order(immune_scores$recurrence_group)

# Clip extreme values for visualization
hm_display <- hm_matrix[, sample_order]
hm_display[hm_display > 3]  <- 3
hm_display[hm_display < -3] <- -3

png(file.path(FIG_DIR, "immune_heatmap.png"),
    width = 14, height = 6, units = "in", res = 300)
pheatmap(
  hm_display,
  annotation_col  = anno_col,
  annotation_colors = anno_colors,
  cluster_cols    = FALSE,
  cluster_rows    = TRUE,
  show_colnames   = FALSE,
  fontsize_row    = 10,
  color = colorRampPalette(c("#3498DB", "white", "#E74C3C"))(100),
  main  = "Immune Cell Infiltration Scores by Recurrence Group (Z-scored)",
  border_color = NA
)
dev.off()
cat("  Saved: figures/immune_heatmap.png\n")

# ============================================================================
# 7. Generate Boxplots
# ============================================================================
cat("\n[7/7] Generating immune score boxplots...\n")

# Reshape to long format
immune_long <- immune_scores %>%
  pivot_longer(
    cols      = all_of(score_cols),
    names_to  = "cell_type",
    values_to = "score"
  ) %>%
  filter(!is.na(score)) %>%
  mutate(
    recurrence_group = factor(recurrence_group,
                              levels = c("Early_Recurrence",
                                         "Late_Recurrence",
                                         "No_Recurrence"))
  )

# --- All cell types ---
p_all <- ggplot(immune_long,
                aes(x = recurrence_group, y = score, fill = recurrence_group)) +
  geom_boxplot(alpha = 0.7, outlier.size = 0.5) +
  facet_wrap(~ cell_type, scales = "free_y", ncol = 5) +
  scale_fill_manual(
    values = c("Early_Recurrence" = "#E74C3C",
               "Late_Recurrence"  = "#F39C12",
               "No_Recurrence"    = "#2ECC71"),
    name = "Recurrence Group"
  ) +
  stat_compare_means(method = "kruskal.test", label = "p.format", size = 3) +
  labs(
    title = "Immune Cell Infiltration by Recurrence Group",
    x = "",
    y = "Enrichment Score (Z-scored)"
  ) +
  theme_bw() +
  theme(
    axis.text.x   = element_text(angle = 45, hjust = 1, size = 7),
    strip.text     = element_text(size = 9, face = "bold"),
    legend.position = "bottom"
  )

ggsave(file.path(FIG_DIR, "immune_boxplots.png"),
       p_all, width = 16, height = 10, dpi = 300)
cat("  Saved: figures/immune_boxplots.png\n")

# --- Significant cell types only ---
sig_types <- kw_results$cell_type[kw_results$kw_p_value < 0.05]

if (length(sig_types) > 0) {
  immune_sig <- immune_long %>%
    filter(cell_type %in% sig_types)

  # Create comparison list for stat_compare_means
  group_comparisons <- list(
    c("Early_Recurrence", "No_Recurrence"),
    c("Early_Recurrence", "Late_Recurrence"),
    c("Late_Recurrence", "No_Recurrence")
  )

  p_sig <- ggplot(immune_sig,
                  aes(x = recurrence_group, y = score, fill = recurrence_group)) +
    geom_boxplot(alpha = 0.7, outlier.size = 0.5) +
    geom_jitter(width = 0.15, alpha = 0.3, size = 0.5) +
    facet_wrap(~ cell_type, scales = "free_y",
               ncol = min(length(sig_types), 5)) +
    scale_fill_manual(
      values = c("Early_Recurrence" = "#E74C3C",
                 "Late_Recurrence"  = "#F39C12",
                 "No_Recurrence"    = "#2ECC71"),
      name = "Recurrence Group"
    ) +
    stat_compare_means(
      comparisons = group_comparisons,
      method = "wilcox.test",
      label = "p.signif",
      size = 3,
      step.increase = 0.08
    ) +
    labs(
      title = "Significant Immune Cell Differences by Recurrence Group",
      subtitle = "Kruskal-Wallis p < 0.05 with pairwise Wilcoxon tests",
      x = "",
      y = "Enrichment Score (Z-scored)"
    ) +
    theme_bw() +
    theme(
      axis.text.x   = element_text(angle = 45, hjust = 1, size = 8),
      strip.text     = element_text(size = 10, face = "bold"),
      legend.position = "bottom"
    )

  ggsave(file.path(FIG_DIR, "immune_boxplots_significant.png"),
         p_sig, width = max(8, length(sig_types) * 3), height = 6, dpi = 300)
  cat("  Saved: figures/immune_boxplots_significant.png\n")
}

# Save final immune scores
write.csv(immune_scores,
          file.path(RESULTS_DIR, "immune_infiltration_scores.csv"),
          row.names = FALSE)
cat("  Saved: results/immune_infiltration_scores.csv\n")

# ============================================================================
# Summary
# ============================================================================
cat("\n======================================================================\n")
cat("  Immune Infiltration Analysis Complete\n")
cat("======================================================================\n")
cat("  Cell types scored:", length(score_cols), "\n")
cat("  Significant (KW p < 0.05):", sum(kw_results$kw_p_value < 0.05), "\n")
cat("  Significant (KW BH-adj p < 0.05):", sum(kw_results$significant), "\n")
if (nrow(dunn_results) > 0) {
  cat("  Significant pairwise comparisons (Dunn's BH p < 0.05):",
      sum(dunn_results$significant), "\n")
}
cat("\n  Output files:\n")
for (f in c("immune_infiltration_scores.csv", "immune_kruskal_wallis.csv",
            "dunn_posthoc.csv")) {
  if (file.exists(file.path(RESULTS_DIR, f))) {
    cat("    results/", f, "\n", sep = "")
  }
}
for (f in list.files(FIG_DIR, pattern = "immune")) {
  cat("    figures/", f, "\n", sep = "")
}
cat("\nAnalysis pipeline complete.\n")
cat("======================================================================\n")
