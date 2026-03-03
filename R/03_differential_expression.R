###############################################################################
# 03_differential_expression.R
#
# Title:       Differential Expression Analysis (DESeq2)
# Author:      HCC Recurrence Study Team
# Date:        2025
# Description: Performs DESeq2 differential expression analysis for three
#              pairwise comparisons (Early vs No Recurrence, Early vs Late,
#              Late vs No Recurrence). Also runs a confounder-adjusted
#              analysis controlling for tumor stage and grade. Generates
#              volcano plots and a sensitivity comparison.
#
# Input:       data/tcga_lihc_se.rds
#              results/clinical_with_groups.csv
#
# Output:      results/DEG_early_vs_none.csv
#              results/DEG_early_vs_late.csv
#              results/DEG_late_vs_none.csv
#              results/DEG_adjusted.csv
#              results/DEG_sensitivity_comparison.csv
#              figures/volcano_early_vs_none.png
#              figures/volcano_early_vs_late.png
#              figures/volcano_late_vs_none.png
#              figures/DEG_Venn_unadj_vs_adj.png
#
# Usage:       source("R/03_differential_expression.R")
###############################################################################

# ============================================================================
# 0. Setup
# ============================================================================
cat("======================================================================\n")
cat("  Step 3: Differential Expression Analysis (DESeq2)\n")
cat("======================================================================\n\n")

suppressPackageStartupMessages({
  library(tidyverse)
  library(DESeq2)
  library(SummarizedExperiment)
  library(ggrepel)
  library(VennDiagram)
})

DATA_DIR    <- "data"
RESULTS_DIR <- "results"
FIG_DIR     <- "figures"
dir.create(RESULTS_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

# ============================================================================
# 1. Load Data
# ============================================================================
cat("[1/7] Loading data...\n")

# SummarizedExperiment
se_file <- file.path(DATA_DIR, "tcga_lihc_se.rds")
if (!file.exists(se_file)) {
  stop("File not found: ", se_file, "\n  Please run R/01_download_data.R first.")
}
se <- readRDS(se_file)

# Count matrix
if ("unstranded" %in% assayNames(se)) {
  counts_full <- assay(se, "unstranded")
} else {
  counts_full <- assay(se, 1)
}
gene_info <- as.data.frame(rowData(se))

# Clinical with groups
clin_file <- file.path(RESULTS_DIR, "clinical_with_groups.csv")
if (!file.exists(clin_file)) {
  stop("File not found: ", clin_file,
       "\n  Please run R/02_preprocess.R first.")
}
clinical <- read.csv(clin_file, row.names = 1, stringsAsFactors = FALSE)

cat("  Counts:", nrow(counts_full), "genes x", ncol(counts_full), "samples\n")
cat("  Clinical:", nrow(clinical), "patients\n")

# ============================================================================
# 2. Prepare Expression Matrix
# ============================================================================
cat("\n[2/7] Preparing expression matrix...\n")

# Gene ID -> Symbol (protein-coding only)
pc_genes <- gene_info %>%
  filter(gene_type == "protein_coding") %>%
  filter(!duplicated(gene_name)) %>%
  filter(gene_name != "")

common_ids <- intersect(rownames(counts_full), pc_genes$gene_id)
counts_matrix <- counts_full[common_ids, ]
rownames(counts_matrix) <- pc_genes$gene_name[match(common_ids, pc_genes$gene_id)]
cat("  Protein-coding genes:", nrow(counts_matrix), "\n")

# Filter to analysis samples
clinical_analysis <- clinical %>%
  filter(recurrence_group %in% c("Early_Recurrence", "Late_Recurrence",
                                  "No_Recurrence"))

# Match barcodes
matched_cols <- intersect(colnames(counts_matrix), rownames(clinical_analysis))
if (length(matched_cols) < 10) {
  short_counts <- substr(colnames(counts_matrix), 1, 15)
  short_clin   <- substr(rownames(clinical_analysis), 1, 15)
  matched_idx  <- which(short_counts %in% short_clin)
  matched_cols <- colnames(counts_matrix)[matched_idx]
  clinical_analysis <- clinical_analysis[
    substr(rownames(clinical_analysis), 1, 15) %in%
      substr(matched_cols, 1, 15), ]
}

counts_analysis <- counts_matrix[, matched_cols]
cat("  Matched samples:", ncol(counts_analysis), "\n")

# Low expression filter
keep <- rowSums(counts_analysis >= 10) >= ceiling(ncol(counts_analysis) * 0.1)
counts_filtered <- counts_analysis[keep, ]
cat("  Genes after low-expression filter:", nrow(counts_filtered), "\n")

# Sample group labels
sample_groups <- clinical_analysis$recurrence_group[
  match(substr(matched_cols, 1, 15), substr(rownames(clinical_analysis), 1, 15))
]

col_data <- data.frame(
  condition = factor(sample_groups,
                     levels = c("No_Recurrence", "Early_Recurrence",
                                "Late_Recurrence")),
  row.names = matched_cols
)

cat("  Group sizes:\n")
print(table(col_data$condition))

# ============================================================================
# 3. DESeq2: Three Pairwise Comparisons
# ============================================================================
cat("\n[3/7] Running DESeq2 (unadjusted model: ~ condition)...\n")

dds <- DESeqDataSetFromMatrix(
  countData = round(counts_filtered),
  colData   = col_data,
  design    = ~ condition
)
dds <- DESeq(dds)

# --- Comparison 1: Early vs No Recurrence ---
cat("  [1] Early Recurrence vs No Recurrence\n")
res_early_none <- results(dds,
  contrast = c("condition", "Early_Recurrence", "No_Recurrence"))
res_early_none_df <- as.data.frame(res_early_none) %>%
  rownames_to_column("gene") %>%
  arrange(padj) %>%
  mutate(significant = !is.na(padj) & padj < 0.05 & abs(log2FoldChange) > 1)

n_sig1 <- sum(res_early_none_df$significant, na.rm = TRUE)
n_up1  <- sum(res_early_none_df$significant & res_early_none_df$log2FoldChange > 0,
              na.rm = TRUE)
n_down1 <- sum(res_early_none_df$significant & res_early_none_df$log2FoldChange < 0,
               na.rm = TRUE)
cat("      DEGs:", n_sig1, "(Up:", n_up1, ", Down:", n_down1, ")\n")

# --- Comparison 2: Early vs Late Recurrence ---
cat("  [2] Early Recurrence vs Late Recurrence\n")
res_early_late <- results(dds,
  contrast = c("condition", "Early_Recurrence", "Late_Recurrence"))
res_early_late_df <- as.data.frame(res_early_late) %>%
  rownames_to_column("gene") %>%
  arrange(padj) %>%
  mutate(significant = !is.na(padj) & padj < 0.05 & abs(log2FoldChange) > 1)

n_sig2 <- sum(res_early_late_df$significant, na.rm = TRUE)
n_up2  <- sum(res_early_late_df$significant & res_early_late_df$log2FoldChange > 0,
              na.rm = TRUE)
n_down2 <- sum(res_early_late_df$significant & res_early_late_df$log2FoldChange < 0,
               na.rm = TRUE)
cat("      DEGs:", n_sig2, "(Up:", n_up2, ", Down:", n_down2, ")\n")

# --- Comparison 3: Late vs No Recurrence ---
cat("  [3] Late Recurrence vs No Recurrence\n")
res_late_none <- results(dds,
  contrast = c("condition", "Late_Recurrence", "No_Recurrence"))
res_late_none_df <- as.data.frame(res_late_none) %>%
  rownames_to_column("gene") %>%
  arrange(padj) %>%
  mutate(significant = !is.na(padj) & padj < 0.05 & abs(log2FoldChange) > 1)

n_sig3 <- sum(res_late_none_df$significant, na.rm = TRUE)
n_up3  <- sum(res_late_none_df$significant & res_late_none_df$log2FoldChange > 0,
              na.rm = TRUE)
n_down3 <- sum(res_late_none_df$significant & res_late_none_df$log2FoldChange < 0,
               na.rm = TRUE)
cat("      DEGs:", n_sig3, "(Up:", n_up3, ", Down:", n_down3, ")\n")

# Save unadjusted results
write.csv(res_early_none_df,
          file.path(RESULTS_DIR, "DEG_early_vs_none.csv"), row.names = FALSE)
write.csv(res_early_late_df,
          file.path(RESULTS_DIR, "DEG_early_vs_late.csv"), row.names = FALSE)
write.csv(res_late_none_df,
          file.path(RESULTS_DIR, "DEG_late_vs_none.csv"), row.names = FALSE)
cat("  Saved 3 DEG result files to results/\n")

# ============================================================================
# 4. DESeq2: Adjusted for Stage + Grade
# ============================================================================
cat("\n[4/7] Running confounder-adjusted DESeq2 (~ stage + grade + condition)...\n")

# Extract covariates
stage_vals <- clinical_analysis$ajcc_pathologic_stage[
  match(substr(matched_cols, 1, 15), substr(rownames(clinical_analysis), 1, 15))
]
stage_simple <- case_when(
  grepl("^Stage I$|^Stage IA$|^Stage IB$", stage_vals) ~ "I",
  grepl("^Stage II", stage_vals)                         ~ "II",
  grepl("^Stage III|^Stage IV", stage_vals)              ~ "III_plus",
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

# Determine which covariates can be used
has_both   <- !is.na(stage_simple) & !is.na(grade_simple)
has_stage  <- !is.na(stage_simple)

adjusted_result <- NULL

if (sum(has_both) >= 30) {
  cat("  Using both stage + grade (n=", sum(has_both), ")\n")
  adj_idx  <- which(has_both)
  adj_cols <- matched_cols[adj_idx]

  col_data_adj <- data.frame(
    condition = factor(sample_groups[adj_idx],
                       levels = c("No_Recurrence", "Early_Recurrence",
                                  "Late_Recurrence")),
    stage     = factor(stage_simple[adj_idx]),
    grade     = factor(grade_simple[adj_idx]),
    row.names = adj_cols
  )
  design_formula <- ~ stage + grade + condition
} else if (sum(has_stage) >= 30) {
  cat("  Using stage only (n=", sum(has_stage), ") -- grade has too many NAs\n")
  adj_idx  <- which(has_stage)
  adj_cols <- matched_cols[adj_idx]

  col_data_adj <- data.frame(
    condition = factor(sample_groups[adj_idx],
                       levels = c("No_Recurrence", "Early_Recurrence",
                                  "Late_Recurrence")),
    stage     = factor(stage_simple[adj_idx]),
    row.names = adj_cols
  )
  design_formula <- ~ stage + condition
} else {
  cat("  WARNING: Not enough samples with covariates for adjusted analysis\n")
  adj_cols <- NULL
}

sig_unadj <- res_early_none_df %>%
  filter(significant) %>%
  pull(gene)

if (!is.null(adj_cols)) {
  counts_adj <- counts_filtered[, adj_cols]

  # Re-filter low expression for this subset
  keep_adj <- rowSums(counts_adj >= 10) >= ceiling(ncol(counts_adj) * 0.1)
  counts_adj <- counts_adj[keep_adj, ]

  cat("  Adjusted model:", deparse(design_formula), "\n")
  cat("  Samples:", ncol(counts_adj), "  Genes:", nrow(counts_adj), "\n")

  dds_adj <- DESeqDataSetFromMatrix(
    countData = round(counts_adj),
    colData   = col_data_adj,
    design    = design_formula
  )
  dds_adj <- DESeq(dds_adj)

  res_adj <- results(dds_adj,
    contrast = c("condition", "Early_Recurrence", "No_Recurrence"))
  res_adj_df <- as.data.frame(res_adj) %>%
    rownames_to_column("gene") %>%
    arrange(padj) %>%
    mutate(significant = !is.na(padj) & padj < 0.05 & abs(log2FoldChange) > 1)

  sig_adj <- res_adj_df %>% filter(significant) %>% pull(gene)
  cat("  Adjusted DEGs (Early vs None):", length(sig_adj), "\n")

  # Save adjusted results
  write.csv(res_adj_df,
            file.path(RESULTS_DIR, "DEG_adjusted.csv"), row.names = FALSE)

  # Compare unadjusted vs adjusted
  common_genes <- intersect(sig_unadj, sig_adj)
  only_unadj   <- setdiff(sig_unadj, sig_adj)
  only_adj     <- setdiff(sig_adj, sig_unadj)

  cat("\n  Sensitivity comparison:\n")
  cat("    Unadjusted DEGs:", length(sig_unadj), "\n")
  cat("    Adjusted DEGs:  ", length(sig_adj), "\n")
  cat("    Robust overlap: ", length(common_genes), "\n")
  cat("    Only unadjusted:", length(only_unadj), "\n")
  cat("    Only adjusted:  ", length(only_adj), "\n")

  # Key immune gene check
  key_genes <- c("GZMB", "S100A9", "MRC1", "S100A8", "CD8A", "CD4", "FOXP3")
  cat("\n  Key immune gene robustness:\n")
  for (g in key_genes) {
    p_u <- res_early_none_df$padj[res_early_none_df$gene == g]
    p_a <- res_adj_df$padj[res_adj_df$gene == g]
    lfc_u <- res_early_none_df$log2FoldChange[res_early_none_df$gene == g]
    lfc_a <- res_adj_df$log2FoldChange[res_adj_df$gene == g]

    if (length(p_u) > 0 && length(p_a) > 0) {
      status <- ifelse(g %in% sig_adj, "ROBUST", "lost")
      cat(sprintf("    %-10s: unadj p=%.4f (lfc=%.2f) -> adj p=%.4f (lfc=%.2f) [%s]\n",
                  g, p_u, lfc_u, p_a, lfc_a, status))
    }
  }

  # Save sensitivity comparison
  comparison_df <- data.frame(
    metric = c("Unadjusted_DEG", "Adjusted_DEG", "Overlap_Robust",
               "Only_Unadjusted", "Only_Adjusted", "Adjusted_n_samples",
               "Design_formula"),
    value = c(length(sig_unadj), length(sig_adj), length(common_genes),
              length(only_unadj), length(only_adj), ncol(counts_adj),
              deparse(design_formula))
  )
  write.csv(comparison_df,
            file.path(RESULTS_DIR, "DEG_sensitivity_comparison.csv"),
            row.names = FALSE)

  # Venn diagram
  if (length(sig_unadj) > 0 || length(sig_adj) > 0) {
    tryCatch({
      png(file.path(FIG_DIR, "DEG_Venn_unadj_vs_adj.png"),
          width = 6, height = 6, units = "in", res = 300)
      grid::grid.newpage()
      draw.pairwise.venn(
        area1 = length(sig_unadj),
        area2 = length(sig_adj),
        cross.area = length(common_genes),
        category = c("Unadjusted", "Stage+Grade\nAdjusted"),
        fill = c("#E74C3C", "#3498DB"),
        alpha = 0.5,
        cat.cex = 1.2,
        cex = 1.5,
        fontface = "bold"
      )
      dev.off()
      cat("  Saved: figures/DEG_Venn_unadj_vs_adj.png\n")
    }, error = function(e) {
      cat("  Venn diagram error:", e$message, "\n")
    })
  }
} else {
  cat("  Adjusted analysis skipped (insufficient covariate data)\n")
}

# ============================================================================
# 5. Volcano Plots
# ============================================================================
cat("\n[5/7] Generating volcano plots...\n")

# Key immune genes for labeling
immune_genes <- c("CD8A", "CD8B", "CD4", "CD3E", "FOXP3", "IL2RA", "CTLA4",
                   "PDCD1", "LAG3", "HAVCR2", "TIGIT", "TOX", "CD19", "MS4A1",
                   "NKG7", "GNLY", "GZMB", "PRF1", "IFNG", "TNF",
                   "CD68", "CD163", "MRC1", "CSF1R",
                   "ACTA2", "FAP", "TGFB1", "VEGFA",
                   "S100A8", "S100A9", "MKI67", "TOP2A")

make_volcano <- function(deg_df, title, filename) {
  plot_df <- deg_df %>%
    filter(!is.na(padj)) %>%
    mutate(
      direction = case_when(
        significant & log2FoldChange > 0 ~ "Up",
        significant & log2FoldChange < 0 ~ "Down",
        TRUE ~ "NS"
      )
    )

  # Select top genes + immune genes for labels
  top_sig <- plot_df %>%
    filter(significant) %>%
    arrange(padj) %>%
    head(10)
  immune_sig <- plot_df %>%
    filter(gene %in% immune_genes & significant)
  label_df <- bind_rows(top_sig, immune_sig) %>%
    distinct(gene, .keep_all = TRUE) %>%
    head(20)

  p <- ggplot(plot_df, aes(x = log2FoldChange, y = -log10(padj))) +
    geom_point(aes(color = direction), alpha = 0.5, size = 1) +
    scale_color_manual(
      values = c("Up" = "#E74C3C", "Down" = "#3498DB", "NS" = "grey70"),
      name = "Direction"
    ) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed",
               color = "grey40", linewidth = 0.4) +
    geom_vline(xintercept = c(-1, 1), linetype = "dashed",
               color = "grey40", linewidth = 0.4) +
    geom_text_repel(
      data = label_df,
      aes(label = gene),
      size = 3, max.overlaps = 25,
      fontface = "italic"
    ) +
    labs(
      title    = title,
      subtitle = sprintf("DEGs: %d (Up: %d, Down: %d) | adj.p<0.05, |log2FC|>1",
                          sum(plot_df$direction != "NS"),
                          sum(plot_df$direction == "Up"),
                          sum(plot_df$direction == "Down")),
      x = expression(log[2]~"Fold Change"),
      y = expression(-log[10]~"(adjusted p-value)")
    ) +
    theme_bw() +
    theme(
      plot.title    = element_text(size = 14, face = "bold"),
      plot.subtitle = element_text(size = 10, color = "grey30"),
      legend.position = "top"
    )

  ggsave(filename, p, width = 10, height = 8, dpi = 300)
  return(invisible(p))
}

make_volcano(
  res_early_none_df,
  "Early Recurrence vs No Recurrence",
  file.path(FIG_DIR, "volcano_early_vs_none.png")
)
cat("  Saved: figures/volcano_early_vs_none.png\n")

make_volcano(
  res_early_late_df,
  "Early Recurrence vs Late Recurrence",
  file.path(FIG_DIR, "volcano_early_vs_late.png")
)
cat("  Saved: figures/volcano_early_vs_late.png\n")

make_volcano(
  res_late_none_df,
  "Late Recurrence vs No Recurrence",
  file.path(FIG_DIR, "volcano_late_vs_none.png")
)
cat("  Saved: figures/volcano_late_vs_none.png\n")

# ============================================================================
# 6. Top Immune DEGs Report
# ============================================================================
cat("\n[6/7] Top immune-related DEGs (Early vs No Recurrence):\n")

immune_deg <- res_early_none_df %>%
  filter(gene %in% immune_genes) %>%
  arrange(padj) %>%
  head(20)

cat(sprintf("  %-12s %10s %12s %12s\n",
            "Gene", "log2FC", "padj", "Significant"))
cat("  ", strrep("-", 50), "\n")
for (i in seq_len(nrow(immune_deg))) {
  cat(sprintf("  %-12s %10.2f %12.2e %12s\n",
              immune_deg$gene[i],
              immune_deg$log2FoldChange[i],
              immune_deg$padj[i],
              ifelse(immune_deg$significant[i], "YES", "no")))
}

# ============================================================================
# 7. Summary
# ============================================================================
cat("\n[7/7] Summary\n")
cat("======================================================================\n")
cat("  DEG Results (adj.p < 0.05, |log2FC| > 1):\n")
cat("    Early vs No Recurrence:", n_sig1,
    "(Up:", n_up1, ", Down:", n_down1, ")\n")
cat("    Early vs Late Recurrence:", n_sig2,
    "(Up:", n_up2, ", Down:", n_down2, ")\n")
cat("    Late vs No Recurrence:", n_sig3,
    "(Up:", n_up3, ", Down:", n_down3, ")\n")
if (exists("sig_adj")) {
  cat("    Adjusted (Early vs None):", length(sig_adj),
      " -- Robust overlap:", length(common_genes), "\n")
}
cat("\n  Output files:\n")
for (f in list.files(RESULTS_DIR, pattern = "DEG")) {
  cat("    results/", f, "\n", sep = "")
}
for (f in list.files(FIG_DIR, pattern = "volcano|Venn")) {
  cat("    figures/", f, "\n", sep = "")
}
cat("\nNext step: source('R/04_immune_infiltration.R')\n")
cat("======================================================================\n")
