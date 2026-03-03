###############################################################################
# 13_generate_figures.R
#
# Title:       Generate Publication-Quality Figures
# Author:      Jeong-Moo Lee
# Date:        2025
# Description: Collects, standardizes, and (re)generates all publication-quality
#              figures for the manuscript. Outputs are 600 DPI TIFF files
#              suitable for Frontiers in Immunology submission.
#
#              Figure inventory:
#              - Figure 1: Volcano plots (Early vs None, Early vs Late)     [03]
#              - Figure 2: Immune infiltration heatmap                      [04]
#              - Figure 3: GSEA Hallmark dotplot + enrichment curves        [06]
#              - Figure 4: LASSO validation (holdout ROC + nested CV ROC)   [07,08]
#              - Figure 5: Forest plot -- adjusted immune associations      [09]
#              - Figure 6: Incremental value (ROC + DCA panels)             [10]
#              - Figure 7: GSE14520 validation boxplots                     [11]
#
# Inputs:      results/tables/ (DEG results, immune scores, GSEA, LASSO, etc.)
#              figures/ (previously generated figures from scripts 03-11)
#
# Outputs:     figures/Figure_1_volcano.tiff
#              figures/Figure_2_immune_heatmap.tiff
#              figures/Figure_3_GSEA_hallmark.tiff
#              figures/Figure_4_LASSO_validation.tiff
#              figures/Figure_5_forest_adjusted.tiff
#              figures/Figure_6_incremental_value.tiff
#              figures/Figure_7_GSE14520_validation.tiff
#
# Usage:       source("R/13_generate_figures.R")
###############################################################################

# ============================================================================
# 0. Setup
# ============================================================================
cat("======================================================================\n")
cat("  13: Generate Publication-Quality Figures\n")
cat("======================================================================\n\n")

suppressPackageStartupMessages({
  library(tidyverse)
  library(ggplot2)
  library(ggrepel)
  library(pheatmap)
  library(pROC)
  library(survival)
  library(ggpubr)
})

RESULTS_DIR <- "results/tables"
FIG_DIR     <- "figures"
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

# Common theme for publication figures
theme_pub <- theme_bw(base_size = 11) +
  theme(
    plot.title       = element_text(face = "bold", size = 12),
    strip.background = element_rect(fill = "grey95"),
    legend.position  = "bottom",
    panel.grid.minor = element_blank()
  )

DPI  <- 600
COMP <- "lzw"

# ============================================================================
# Figure 1: Volcano Plots (DEG Analysis)
# ============================================================================
cat("[1/7] Figure 1: Volcano plots...\n")

deg_early_none <- tryCatch(
  read.csv(file.path(RESULTS_DIR, "DEG_early_vs_none.csv"), stringsAsFactors = FALSE),
  error = function(e) NULL
)
deg_early_late <- tryCatch(
  read.csv(file.path(RESULTS_DIR, "DEG_early_vs_late.csv"), stringsAsFactors = FALSE),
  error = function(e) NULL
)

make_volcano <- function(df, title_text) {
  df <- df %>%
    mutate(
      significance = case_when(
        padj < 0.05 & log2FoldChange >  1 ~ "Up",
        padj < 0.05 & log2FoldChange < -1 ~ "Down",
        TRUE ~ "NS"
      ),
      neg_log10p = -log10(pmax(padj, 1e-300))
    )

  # Label top genes
  top_genes <- df %>%
    filter(significance != "NS") %>%
    arrange(padj) %>%
    head(15)

  ggplot(df, aes(x = log2FoldChange, y = neg_log10p, color = significance)) +
    geom_point(alpha = 0.4, size = 0.8) +
    geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "grey50") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey50") +
    geom_text_repel(
      data = top_genes,
      aes(label = gene),
      size = 2.5, max.overlaps = 20, segment.size = 0.2
    ) +
    scale_color_manual(values = c("Up" = "#E74C3C", "Down" = "#3498DB", "NS" = "grey70")) +
    labs(title = title_text, x = "log2 Fold Change", y = "-log10(adjusted p-value)") +
    theme_pub +
    theme(legend.title = element_blank())
}

if (!is.null(deg_early_none) && !is.null(deg_early_late)) {
  p1a <- make_volcano(deg_early_none, "A: Early Recurrence vs No Recurrence")
  p1b <- make_volcano(deg_early_late, "B: Early Recurrence vs Late Recurrence")

  p1 <- ggarrange(p1a, p1b, ncol = 2, common.legend = TRUE, legend = "bottom")

  ggsave(file.path(FIG_DIR, "Figure_1_volcano.tiff"),
         p1, width = 14, height = 7, dpi = DPI, compression = COMP)
  cat("  Saved: Figure_1_volcano.tiff\n")
} else {
  cat("  DEG result files not found. Run 03_differential_expression.R first.\n")
}

# ============================================================================
# Figure 2: Immune Infiltration Heatmap
# ============================================================================
cat("\n[2/7] Figure 2: Immune infiltration heatmap...\n")

immune_file <- file.path(RESULTS_DIR, "immune_infiltration_scores.csv")
clinical_file <- file.path(RESULTS_DIR, "clinical_with_groups.csv")

if (file.exists(immune_file) && file.exists(clinical_file)) {
  immune   <- read.csv(immune_file, row.names = 1, check.names = FALSE)
  clinical <- read.csv(clinical_file, row.names = 1, stringsAsFactors = FALSE)

  common_ids <- intersect(rownames(immune), rownames(clinical))
  immune_sub <- immune[common_ids, ]
  groups_sub <- clinical[common_ids, "recurrence_group"]

  # Order by group
  ord <- order(factor(groups_sub,
                      levels = c("Early_Recurrence", "Late_Recurrence", "No_Recurrence")))
  immune_ordered <- immune_sub[ord, ]
  groups_ordered <- groups_sub[ord]

  # Remove non-numeric columns
  numeric_cols <- sapply(immune_ordered, is.numeric)
  immune_mat   <- as.matrix(immune_ordered[, numeric_cols])

  # Scale for heatmap
  immune_scaled <- scale(immune_mat)
  immune_scaled[immune_scaled >  3] <-  3
  immune_scaled[immune_scaled < -3] <- -3

  annotation_row <- data.frame(
    Group = factor(groups_ordered,
                   levels = c("Early_Recurrence", "Late_Recurrence", "No_Recurrence")),
    row.names = rownames(immune_ordered)
  )
  ann_colors <- list(
    Group = c(
      "Early_Recurrence" = "#E74C3C",
      "Late_Recurrence"  = "#F39C12",
      "No_Recurrence"    = "#2ECC71"
    )
  )

  tiff(file.path(FIG_DIR, "Figure_2_immune_heatmap.tiff"),
       width = 10, height = 8, units = "in", res = DPI, compression = COMP)
  pheatmap(
    t(immune_scaled),
    annotation_col    = annotation_row,
    annotation_colors = ann_colors,
    cluster_cols      = FALSE,
    cluster_rows      = TRUE,
    show_colnames     = FALSE,
    fontsize          = 9,
    main              = "Immune Cell Infiltration by Recurrence Group",
    color             = colorRampPalette(c("#3498DB", "white", "#E74C3C"))(100)
  )
  dev.off()
  cat("  Saved: Figure_2_immune_heatmap.tiff\n")
} else {
  cat("  Immune or clinical file not found. Run 04_immune_infiltration.R first.\n")
}

# ============================================================================
# Figure 3: GSEA Hallmark Dotplot + Enrichment Curves
# ============================================================================
cat("\n[3/7] Figure 3: GSEA Hallmark results...\n")

# Check if pre-generated GSEA figures exist
gsea_dotplot <- file.path(FIG_DIR, "fig_GSEA_hallmark_dotplot.png")
if (file.exists(gsea_dotplot)) {
  cat("  GSEA dotplot already exists. Copying to Figure_3 format...\n")
  # Re-save as TIFF at publication DPI
  # We read the existing image and re-save; if not possible, note it
  tryCatch({
    img <- png::readPNG(gsea_dotplot)
    tiff(file.path(FIG_DIR, "Figure_3_GSEA_hallmark.tiff"),
         width = dim(img)[2], height = dim(img)[1],
         units = "px", res = DPI, compression = COMP)
    grid::grid.raster(img)
    dev.off()
    cat("  Saved: Figure_3_GSEA_hallmark.tiff\n")
  }, error = function(e) {
    cat("  Could not convert to TIFF. Figures from 06_gsea_enrichment.R should be\n")
    cat("  regenerated directly for best quality. File available as PNG.\n")
    file.copy(gsea_dotplot,
              file.path(FIG_DIR, "Figure_3_GSEA_hallmark.png"),
              overwrite = TRUE)
  })
} else {
  cat("  GSEA figure not found. Run 06_gsea_enrichment.R first.\n")
  cat("  This script will not regenerate GSEA plots (requires clusterProfiler objects).\n")
}

# ============================================================================
# Figure 4: LASSO Validation (Holdout ROC + Nested CV ROC)
# ============================================================================
cat("\n[4/7] Figure 4: LASSO model validation...\n")

holdout_file  <- file.path(RESULTS_DIR, "holdout_results.csv")
nestedcv_file <- file.path(RESULTS_DIR, "nested_cv_results.csv")

if (file.exists(holdout_file) && file.exists(nestedcv_file)) {
  holdout   <- read.csv(holdout_file, stringsAsFactors = FALSE)
  nested_cv <- read.csv(nestedcv_file, stringsAsFactors = FALSE)

  # Panel A: Holdout ROC (if AUC columns available)
  cat("  Holdout AUC:", holdout$AUC[1], "\n")
  cat("  Nested CV AUC: mean=", round(mean(nested_cv$AUC), 3),
      " SD=", round(sd(nested_cv$AUC), 3), "\n")

  # Panel B: Nested CV AUC distribution
  p4b <- ggplot(nested_cv, aes(x = AUC)) +
    geom_histogram(bins = 8, fill = "#3498DB", alpha = 0.7, color = "white") +
    geom_vline(xintercept = mean(nested_cv$AUC), linetype = "dashed", color = "#E74C3C") +
    labs(
      title    = "B: Nested Cross-Validation AUC Distribution",
      subtitle = sprintf("Mean AUC = %.3f (SD = %.3f)", mean(nested_cv$AUC), sd(nested_cv$AUC)),
      x = "AUC", y = "Count"
    ) +
    theme_pub

  ggsave(file.path(FIG_DIR, "Figure_4B_nested_cv_auc.tiff"),
         p4b, width = 6, height = 5, dpi = DPI, compression = COMP)
  cat("  Saved: Figure_4B_nested_cv_auc.tiff\n")
  cat("  Note: Figure 4A (holdout ROC curve) generated in 07_lasso_cox.R.\n")
  cat("  Combine panels A+B externally or use the pre-generated files.\n")
} else {
  cat("  Holdout or nested CV files not found. Run 07/08 first.\n")
}

# ============================================================================
# Figure 5: Forest Plot -- Adjusted Immune Associations
# ============================================================================
cat("\n[5/7] Figure 5: Forest plot (adjusted immune associations)...\n")

indep_file <- file.path(RESULTS_DIR, "immune_marker_independence.csv")
if (file.exists(indep_file)) {
  independence_df <- read.csv(indep_file, stringsAsFactors = FALSE)

  plot_df <- independence_df %>%
    filter(!is.na(OR_adj)) %>%
    mutate(
      cell_type    = factor(cell_type, levels = rev(cell_type)),
      significance = ifelse(p_adj < 0.05, "p < 0.05", "NS")
    )

  if (nrow(plot_df) > 0 && all(c("OR_lower", "OR_upper") %in% names(plot_df))) {
    p5 <- ggplot(plot_df, aes(x = OR_adj, y = cell_type)) +
      geom_vline(xintercept = 1, linetype = "dashed", color = "grey50") +
      geom_point(aes(color = significance), size = 3) +
      geom_errorbarh(aes(xmin = OR_lower, xmax = OR_upper, color = significance),
                     height = 0.2) +
      scale_color_manual(values = c("p < 0.05" = "#E74C3C", "NS" = "#95A5A6")) +
      labs(
        title    = "Adjusted Odds Ratios for Early Recurrence",
        subtitle = "Multivariable logistic regression adjusted for stage + grade",
        x = "Odds Ratio (95% CI)", y = NULL, color = NULL
      ) +
      theme_pub

    ggsave(file.path(FIG_DIR, "Figure_5_forest_adjusted.tiff"),
           p5, width = 8, height = 6, dpi = DPI, compression = COMP)
    cat("  Saved: Figure_5_forest_adjusted.tiff\n")
  } else {
    cat("  Insufficient data for forest plot (missing CI columns).\n")
  }
} else {
  cat("  Independence file not found. Run 09_sensitivity.R first.\n")
}

# ============================================================================
# Figure 6: Incremental Value (ROC + DCA)
# ============================================================================
cat("\n[6/7] Figure 6: Incremental value panels...\n")

# These are generated in 10_incremental_value.R. Check and copy to Figure_ naming.
roc_src <- file.path(FIG_DIR, "fig6a_ROC_model_comparison.tiff")
dca_src <- file.path(FIG_DIR, "fig6b_decision_curve_analysis.tiff")

if (file.exists(roc_src)) {
  file.copy(roc_src,
            file.path(FIG_DIR, "Figure_6A_ROC_comparison.tiff"),
            overwrite = TRUE)
  cat("  Copied: Figure_6A_ROC_comparison.tiff\n")
} else {
  cat("  ROC comparison figure not found. Run 10_incremental_value.R first.\n")
}

if (file.exists(dca_src)) {
  file.copy(dca_src,
            file.path(FIG_DIR, "Figure_6B_DCA.tiff"),
            overwrite = TRUE)
  cat("  Copied: Figure_6B_DCA.tiff\n")
} else {
  cat("  DCA figure not found. Run 10_incremental_value.R first.\n")
}

# ============================================================================
# Figure 7: GSE14520 Validation Boxplots
# ============================================================================
cat("\n[7/7] Figure 7: GSE14520 validation boxplots...\n")

val_src <- file.path(FIG_DIR, "fig7_validation_GSE14520_immune.tiff")
if (file.exists(val_src)) {
  file.copy(val_src,
            file.path(FIG_DIR, "Figure_7_GSE14520_validation.tiff"),
            overwrite = TRUE)
  cat("  Copied: Figure_7_GSE14520_validation.tiff\n")
} else {
  # Try to regenerate from saved scores
  val_scores_file <- file.path(RESULTS_DIR, "GSE14520_immune_scores.csv")
  if (file.exists(val_scores_file)) {
    val_analysis <- read.csv(val_scores_file, stringsAsFactors = FALSE)

    val_long <- val_analysis %>%
      select(-sample) %>%
      pivot_longer(-group, names_to = "cell_type", values_to = "score") %>%
      filter(!is.na(score)) %>%
      mutate(group = factor(group,
                            levels = c("Early_Recurrence", "Late_Recurrence", "No_Recurrence")))

    p7 <- ggplot(val_long, aes(x = group, y = score, fill = group)) +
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
        x = "", y = "Enrichment Score (Z)"
      ) +
      theme_pub +
      theme(
        axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
        strip.text  = element_text(size = 8),
        legend.position = "none"
      )

    ggsave(file.path(FIG_DIR, "Figure_7_GSE14520_validation.tiff"),
           p7, width = 16, height = 8, dpi = DPI, compression = COMP)
    cat("  Regenerated: Figure_7_GSE14520_validation.tiff\n")
  } else {
    cat("  Validation scores not found. Run 11_external_validation.R first.\n")
  }
}

# ============================================================================
# Summary
# ============================================================================
cat("\n======================================================================\n")
cat("  13: Figure Generation COMPLETE\n")
cat("======================================================================\n")

cat("\nFigure inventory:\n")
fig_files <- list.files(FIG_DIR, pattern = "^Figure_.*\\.tiff$")
if (length(fig_files) > 0) {
  for (f in sort(fig_files)) {
    fsize <- file.size(file.path(FIG_DIR, f))
    cat(sprintf("  %-50s  %.1f MB\n", f, fsize / 1e6))
  }
} else {
  cat("  No Figure_ TIFF files found. Run upstream scripts first.\n")
}

cat("\nAll figures saved to:", FIG_DIR, "\n")
cat("Format: 600 DPI TIFF with LZW compression (journal submission)\n")
cat("======================================================================\n")
