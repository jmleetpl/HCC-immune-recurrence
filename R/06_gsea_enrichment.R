###############################################################################
# 06_gsea_enrichment.R
#
# Title:       Gene Set Enrichment and Pathway Analysis
# Author:      HCC Recurrence Study Team
# Date:        2025
# Description: Performs comprehensive pathway and gene set enrichment analyses
#              on DEGs from the early vs no recurrence comparison:
#              (1) GO Biological Process & Molecular Function (ORA)
#              (2) KEGG pathway enrichment (ORA)
#              (3) GSEA against MSigDB Hallmark gene sets
#              (4) GSEA against C2 Canonical Pathways (CP)
#              (5) GSEA against C7 ImmuneSigDB
#              Ranking for GSEA uses the DESeq2 Wald statistic when available,
#              otherwise -log10(p) * sign(log2FC).
#
# Input:       results/DEG_early_vs_none.csv
#              results/DEG_early_vs_late.csv  (optional)
# Output:      results/GO_BP_enrichment.csv
#              results/GO_MF_enrichment.csv
#              results/KEGG_enrichment.csv
#              results/GSEA_hallmark_results.csv
#              results/GSEA_C2_canonical_results.csv
#              results/GSEA_C7_results.csv
#              figures/fig_gsea_GO_BP_dotplot.png
#              figures/fig_gsea_KEGG_dotplot.png
#              figures/fig_gsea_hallmark_dotplot.png
#              figures/fig_gsea_C2_canonical_dotplot.png
#              figures/fig_gsea_<pathway>.png  (top individual enrichment plots)
#
# Usage:       source("R/06_gsea_enrichment.R")
###############################################################################

# ============================================================================
# 0. Setup
# ============================================================================
cat("======================================================================\n")
cat("  Step 6: GSEA / GO / KEGG Enrichment Analysis\n")
cat("======================================================================\n\n")

suppressPackageStartupMessages({
  library(tidyverse)
  library(ggrepel)
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(enrichplot)
  library(DOSE)
  library(msigdbr)
})

RESULTS_DIR <- "results"
FIG_DIR     <- "figures"
dir.create(RESULTS_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(FIG_DIR,     showWarnings = FALSE, recursive = TRUE)


# ============================================================================
# 1. Load DEG Results
# ============================================================================
cat("[1/6] Loading DEG results...\n")

deg_file <- file.path(RESULTS_DIR, "DEG_early_vs_none.csv")
stopifnot(file.exists(deg_file))
deg_en <- read.csv(deg_file, stringsAsFactors = FALSE)

cat("  Early vs None:", nrow(deg_en), "genes\n")

# Also load Early vs Late if available (informational only)
deg_el_file <- file.path(RESULTS_DIR, "DEG_early_vs_late.csv")
if (file.exists(deg_el_file)) {
  deg_el <- read.csv(deg_el_file, stringsAsFactors = FALSE)
  cat("  Early vs Late:", nrow(deg_el), "genes\n")
}
cat("\n")


# ============================================================================
# 2. GO Enrichment (Over-Representation Analysis)
# ============================================================================
cat("[2/6] GO enrichment (ORA)...\n")

# Significant DEGs for ORA
sig_genes_en <- deg_en %>%
  filter(!is.na(padj), padj < 0.05, abs(log2FoldChange) > 1) %>%
  pull(gene)
cat("  Significant DEGs (|log2FC|>1, padj<0.05):", length(sig_genes_en), "\n")

# Convert gene symbols to Entrez IDs
gene_map <- bitr(sig_genes_en, fromType = "SYMBOL", toType = "ENTREZID",
                 OrgDb = org.Hs.eg.db)
cat("  Mapped to Entrez:", nrow(gene_map), "/", length(sig_genes_en), "\n")

# --- GO Biological Process ---
cat("\n  Running GO Biological Process...\n")
ego_bp <- enrichGO(gene         = gene_map$ENTREZID,
                   OrgDb        = org.Hs.eg.db,
                   ont          = "BP",
                   pAdjustMethod = "BH",
                   pvalueCutoff = 0.05,
                   readable     = TRUE)

if (nrow(as.data.frame(ego_bp)) > 0) {
  cat("  Significant GO-BP terms:", nrow(as.data.frame(ego_bp)), "\n")

  top_bp <- as.data.frame(ego_bp) %>% head(20)
  cat("\n  Top 20 GO-BP terms:\n")
  for (i in 1:nrow(top_bp)) {
    cat(sprintf("    %2d. %s (p.adj=%.2e, n=%d)\n", i,
                substr(top_bp$Description[i], 1, 60),
                top_bp$p.adjust[i], top_bp$Count[i]))
  }

  p_go <- dotplot(ego_bp, showCategory = 20, font.size = 8) +
    ggtitle("GO Biological Process - Early vs No Recurrence DEGs")
  ggsave(file.path(FIG_DIR, "fig_gsea_GO_BP_dotplot.png"),
         p_go, width = 10, height = 8, dpi = 300)
  cat("  Saved: figures/fig_gsea_GO_BP_dotplot.png\n")

  write.csv(as.data.frame(ego_bp),
            file.path(RESULTS_DIR, "GO_BP_enrichment.csv"),
            row.names = FALSE)
  cat("  Saved: results/GO_BP_enrichment.csv\n")
} else {
  cat("  No significant GO-BP terms found\n")
}

# --- GO Molecular Function ---
cat("\n  Running GO Molecular Function...\n")
ego_mf <- enrichGO(gene         = gene_map$ENTREZID,
                   OrgDb        = org.Hs.eg.db,
                   ont          = "MF",
                   pAdjustMethod = "BH",
                   pvalueCutoff = 0.05,
                   readable     = TRUE)

if (nrow(as.data.frame(ego_mf)) > 0) {
  cat("  Significant GO-MF terms:", nrow(as.data.frame(ego_mf)), "\n")
  write.csv(as.data.frame(ego_mf),
            file.path(RESULTS_DIR, "GO_MF_enrichment.csv"),
            row.names = FALSE)
  cat("  Saved: results/GO_MF_enrichment.csv\n")
} else {
  cat("  No significant GO-MF terms found\n")
}


# ============================================================================
# 3. KEGG Pathway Enrichment
# ============================================================================
cat("\n[3/6] KEGG pathway enrichment...\n")

ekegg <- tryCatch({
  enrichKEGG(gene          = gene_map$ENTREZID,
             organism      = "hsa",
             pvalueCutoff  = 0.05)
}, error = function(e) {
  cat("  KEGG query failed (network issue?):", conditionMessage(e), "\n")
  NULL
})

if (!is.null(ekegg) && nrow(as.data.frame(ekegg)) > 0) {
  cat("  Significant KEGG pathways:", nrow(as.data.frame(ekegg)), "\n")

  top_kegg <- as.data.frame(ekegg) %>% head(15)
  cat("\n  Top KEGG pathways:\n")
  for (i in 1:nrow(top_kegg)) {
    cat(sprintf("    %2d. %s (p.adj=%.2e, n=%d)\n", i,
                top_kegg$Description[i],
                top_kegg$p.adjust[i], top_kegg$Count[i]))
  }

  p_kegg <- dotplot(ekegg, showCategory = 15, font.size = 8) +
    ggtitle("KEGG Pathway - Early vs No Recurrence")
  ggsave(file.path(FIG_DIR, "fig_gsea_KEGG_dotplot.png"),
         p_kegg, width = 10, height = 7, dpi = 300)
  cat("  Saved: figures/fig_gsea_KEGG_dotplot.png\n")

  write.csv(as.data.frame(ekegg),
            file.path(RESULTS_DIR, "KEGG_enrichment.csv"),
            row.names = FALSE)
  cat("  Saved: results/KEGG_enrichment.csv\n")
} else {
  cat("  No significant KEGG pathways found\n")
}


# ============================================================================
# 4. Build Ranked Gene List for GSEA
# ============================================================================
cat("\n[4/6] Building ranked gene list for GSEA...\n")

# Prefer DESeq2 Wald statistic; fall back to -log10(p)*sign(log2FC)
if ("stat" %in% names(deg_en)) {
  cat("  Ranking method: DESeq2 Wald statistic\n")
  gene_list <- deg_en %>%
    filter(!is.na(stat)) %>%
    mutate(rank_score = stat) %>%
    arrange(desc(rank_score))
} else {
  cat("  Ranking method: -log10(pvalue) * sign(log2FC)\n")
  gene_list <- deg_en %>%
    filter(!is.na(pvalue), !is.na(log2FoldChange), pvalue > 0) %>%
    mutate(rank_score = -log10(pvalue) * sign(log2FoldChange)) %>%
    arrange(desc(rank_score))
}

# Map symbols to Entrez IDs
gene_list_map <- bitr(gene_list$gene, fromType = "SYMBOL",
                      toType = "ENTREZID", OrgDb = org.Hs.eg.db)
gene_list_merged <- gene_list %>%
  inner_join(gene_list_map, by = c("gene" = "SYMBOL"))

ranked_genes <- gene_list_merged$rank_score
names(ranked_genes) <- gene_list_merged$ENTREZID
ranked_genes <- sort(ranked_genes, decreasing = TRUE)
ranked_genes <- ranked_genes[!duplicated(names(ranked_genes))]
ranked_genes <- ranked_genes[is.finite(ranked_genes)]

cat("  Ranked gene list:", length(ranked_genes), "genes\n")
cat("  Score range:", round(min(ranked_genes), 2), "to",
    round(max(ranked_genes), 2), "\n")


# ============================================================================
# 5. GSEA - MSigDB Hallmark
# ============================================================================
cat("\n[5/6] GSEA against MSigDB Hallmark gene sets...\n")

hallmark <- msigdbr(species = "Homo sapiens", collection = "H") %>%
  dplyr::select(gs_name, entrez_gene = ncbi_gene)
cat("  Hallmark gene sets:", length(unique(hallmark$gs_name)), "\n")

gsea_hallmark <- GSEA(ranked_genes,
                      TERM2GENE    = hallmark,
                      pvalueCutoff = 1.0,
                      minGSSize    = 15,
                      maxGSSize    = 500,
                      eps          = 0,
                      verbose      = FALSE)

gsea_h_df <- as.data.frame(gsea_hallmark)
if (nrow(gsea_h_df) > 0) {
  n_fdr05  <- sum(gsea_h_df$p.adjust < 0.05)
  n_fdr25  <- sum(gsea_h_df$p.adjust < 0.25)
  cat("  Significant Hallmark sets: ", n_fdr05, " (FDR<0.05), ",
      n_fdr25, " (FDR<0.25)\n")

  cat("\n  Top 25 Hallmark GSEA results:\n")
  top_show <- gsea_h_df %>% arrange(pvalue) %>% head(25)
  for (i in 1:nrow(top_show)) {
    dir_lbl <- ifelse(top_show$NES[i] > 0, "UP", "DN")
    sig_mark <- ifelse(top_show$p.adjust[i] < 0.05, " **",
                       ifelse(top_show$p.adjust[i] < 0.25, " *", ""))
    cat(sprintf("    %2d. [%s] %s (NES=%.2f, padj=%.3f)%s\n", i,
                dir_lbl,
                gsub("HALLMARK_", "", top_show$ID[i]),
                top_show$NES[i], top_show$p.adjust[i], sig_mark))
  }

  # Dotplot
  gsea_sig <- gsea_h_df %>% filter(p.adjust < 0.25)
  if (nrow(gsea_sig) > 0) {
    p_gsea <- dotplot(gsea_hallmark,
                      showCategory = min(20, nrow(gsea_sig)),
                      font.size = 7, split = ".sign") +
      facet_grid(. ~ .sign) +
      ggtitle("GSEA Hallmark - Early Recurrence (Enriched Pathways)")
    ggsave(file.path(FIG_DIR, "fig_gsea_hallmark_dotplot.png"),
           p_gsea, width = 14, height = 8, dpi = 300)
    cat("  Saved: figures/fig_gsea_hallmark_dotplot.png\n")

    # Individual GSEA running-score plots for top pathways
    top_ids <- gsea_sig$ID[1:min(4, nrow(gsea_sig))]
    for (pw in top_ids) {
      tryCatch({
        p_es   <- gseaplot2(gsea_hallmark, geneSetID = pw,
                            title = gsub("HALLMARK_", "", pw))
        fname  <- paste0("fig_gsea_", gsub("HALLMARK_", "", pw), ".png")
        ggsave(file.path(FIG_DIR, fname), p_es,
               width = 8, height = 6, dpi = 300)
        cat("  Saved: figures/", fname, "\n")
      }, error = function(e) {
        cat("  Could not plot:", pw, "\n")
      })
    }
  }

  write.csv(gsea_h_df,
            file.path(RESULTS_DIR, "GSEA_hallmark_results.csv"),
            row.names = FALSE)
  cat("  Saved: results/GSEA_hallmark_results.csv\n")
} else {
  cat("  No enriched Hallmark sets found\n")
}


# ============================================================================
# 5b. GSEA - C2 Canonical Pathways
# ============================================================================
cat("\n  GSEA against C2 Canonical Pathways...\n")

c2_cp <- msigdbr(species = "Homo sapiens", collection = "C2",
                 subcollection = "CP") %>%
  dplyr::select(gs_name, entrez_gene = ncbi_gene)
cat("  C2 Canonical gene sets:", length(unique(c2_cp$gs_name)), "\n")

gsea_c2 <- GSEA(ranked_genes,
                TERM2GENE    = c2_cp,
                pvalueCutoff = 0.25,
                minGSSize    = 15,
                maxGSSize    = 500,
                eps          = 0,
                verbose      = FALSE)

c2_df <- as.data.frame(gsea_c2)
if (nrow(c2_df) > 0) {
  c2_df <- c2_df %>% arrange(p.adjust)
  cat("  Significant C2 sets (FDR<0.25):", nrow(c2_df), "\n")

  cat("\n  Top 15 C2 Canonical:\n")
  for (i in 1:min(15, nrow(c2_df))) {
    dir_lbl <- ifelse(c2_df$NES[i] > 0, "UP", "DN")
    cat(sprintf("    %2d. [%s] %s (NES=%.2f, padj=%.3f)\n", i, dir_lbl,
                substr(c2_df$ID[i], 1, 65),
                c2_df$NES[i], c2_df$p.adjust[i]))
  }

  p_c2 <- dotplot(gsea_c2, showCategory = 20, font.size = 7) +
    ggtitle("GSEA C2 Canonical Pathways - Early Recurrence")
  ggsave(file.path(FIG_DIR, "fig_gsea_C2_canonical_dotplot.png"),
         p_c2, width = 12, height = 8, dpi = 300)
  cat("  Saved: figures/fig_gsea_C2_canonical_dotplot.png\n")

  write.csv(c2_df,
            file.path(RESULTS_DIR, "GSEA_C2_canonical_results.csv"),
            row.names = FALSE)
  cat("  Saved: results/GSEA_C2_canonical_results.csv\n")
} else {
  cat("  No enriched C2 sets found\n")
}


# ============================================================================
# 6. GSEA - C7 ImmuneSigDB
# ============================================================================
cat("\n[6/6] GSEA against C7 ImmuneSigDB...\n")

immune_sets <- msigdbr(species = "Homo sapiens", collection = "C7",
                       subcollection = "IMMUNESIGDB") %>%
  dplyr::select(gs_name, entrez_gene = ncbi_gene)
cat("  C7 ImmuneSigDB sets:", length(unique(immune_sets$gs_name)), "\n")

gsea_immune <- GSEA(ranked_genes,
                    TERM2GENE    = immune_sets,
                    pvalueCutoff = 0.05,
                    minGSSize    = 15,
                    maxGSSize    = 500,
                    verbose      = FALSE)

immune_df <- as.data.frame(gsea_immune)
if (nrow(immune_df) > 0) {
  immune_df <- immune_df %>% arrange(p.adjust)
  cat("  Significant immune gene sets (FDR<0.05):", nrow(immune_df), "\n")

  cat("\n  Top 10 ImmuneSigDB GSEA:\n")
  for (i in 1:min(10, nrow(immune_df))) {
    dir_lbl <- ifelse(immune_df$NES[i] > 0, "UP", "DN")
    cat(sprintf("    %2d. [%s] %s (NES=%.2f)\n", i, dir_lbl,
                substr(immune_df$ID[i], 1, 70), immune_df$NES[i]))
  }

  write.csv(immune_df,
            file.path(RESULTS_DIR, "GSEA_C7_results.csv"),
            row.names = FALSE)
  cat("  Saved: results/GSEA_C7_results.csv\n")
} else {
  cat("  No significant C7 immune gene sets found\n")
}


# ============================================================================
# Summary
# ============================================================================
cat("\n======================================================================\n")
cat("  Step 6 complete: GSEA / GO / KEGG enrichment analysis\n")
cat("  Results: ", RESULTS_DIR, "\n")
cat("  Figures: ", FIG_DIR, "\n")
cat("======================================================================\n")
