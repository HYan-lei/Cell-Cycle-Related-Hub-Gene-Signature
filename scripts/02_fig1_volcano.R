###############################################################################
# 02_deseq_analysis_fig1_styled_v2.R
# Purpose: Differential expression analysis for TCGA-BRCA with JEI-style plots
# Outputs:
#   - results/tcga_brca_deseq2_all_genes.csv
#   - results/tcga_brca_deseq2_significant_genes.csv
#   - results/tcga_brca_top50_de_genes.csv
#   - results/sessionInfo_02_deseq_analysis.txt
#   - figures_02_deseq/Fig1_tcga_brca_volcano.png
###############################################################################

# -------------------------------
# Package setup
# -------------------------------
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")

pkgs_cran <- c("tidyverse", "ggplot2")
pkgs_bioc <- c("DESeq2", "apeglm", "org.Hs.eg.db", "AnnotationDbi")

for (p in pkgs_cran) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
for (p in pkgs_bioc) {
  if (!requireNamespace(p, quietly = TRUE)) BiocManager::install(p, ask = FALSE, update = FALSE)
}

library(tidyverse)
library(DESeq2)
library(apeglm)
library(org.Hs.eg.db)
library(AnnotationDbi)
library(ggplot2)

# -------------------------------
# Paths and style
# -------------------------------
outdir_results <- "results"
outdir_figures <- "figures_02_deseq"
outdir_data <- "data"

invisible(dir.create(outdir_results, showWarnings = FALSE, recursive = TRUE))
invisible(dir.create(outdir_figures, showWarnings = FALSE, recursive = TRUE))

# Use your shared figure style if available
if (file.exists("00_figure_style.R")) {
  source("00_figure_style.R")
} else {
  theme_jei <- function(base_size = 11) {
    theme_classic(base_size = base_size) +
      theme(
        plot.title = element_text(size = base_size, hjust = 0.5),
        plot.subtitle = element_text(size = base_size - 1, hjust = 0.5),
        axis.title = element_text(size = base_size),
        axis.text = element_text(size = base_size - 1, color = "black"),
        legend.title = element_text(size = base_size - 1),
        legend.text = element_text(size = base_size - 2),
        plot.margin = margin(8, 8, 8, 8),
        legend.key.width = unit(14, "pt"),
        panel.grid = element_blank()
      )
  }
  save_jei_fig <- function(plot, filename, width = 6, height = 6) {
    ggsave(filename = filename, plot = plot, width = width, height = height, dpi = 600, bg = "white")
  }
}

# -------------------------------
# Load cached data
# -------------------------------
if (file.exists(file.path(outdir_data, "counts.rds")) && file.exists(file.path(outdir_data, "metadata.rds"))) {
  counts <- readRDS(file.path(outdir_data, "counts.rds"))
  metadata <- readRDS(file.path(outdir_data, "metadata.rds"))
} else if (file.exists(file.path(outdir_data, "tcga_brca_se.rds"))) {
  se <- readRDS(file.path(outdir_data, "tcga_brca_se.rds"))
  counts <- assay(se)
  metadata <- as.data.frame(colData(se))
} else {
  stop("No cached data found in data/. Run 01_download_tcga_data.R first.")
}

# -------------------------------
# Match samples and keep only tumor/normal
# -------------------------------
common_samples <- intersect(colnames(counts), rownames(metadata))
counts <- counts[, common_samples, drop = FALSE]
metadata <- metadata[common_samples, , drop = FALSE]

if (!"sample_type" %in% colnames(metadata)) {
  stop("metadata must contain a sample_type column.")
}

keep_idx <- metadata$sample_type %in% c("Primary Tumor", "Solid Tissue Normal")
counts <- counts[, keep_idx, drop = FALSE]
metadata <- metadata[keep_idx, , drop = FALSE]

metadata$group <- factor(
  ifelse(metadata$sample_type == "Primary Tumor", "Tumor", "Normal"),
  levels = c("Normal", "Tumor")
)

# Basic sanity checks
stopifnot(ncol(counts) == nrow(metadata))
stopifnot(all(colnames(counts) == rownames(metadata)))

# -------------------------------
# Build DESeq2 object
# -------------------------------
dds <- DESeqDataSetFromMatrix(
  countData = round(counts),
  colData = metadata,
  design = ~ group
)

dds <- dds[rowSums(counts(dds)) >= 10, ]
dds <- DESeq(dds)

# -------------------------------
# Differential expression results
# -------------------------------
res <- results(dds, contrast = c("group", "Tumor", "Normal"))
res_shrunk <- lfcShrink(dds, coef = "group_Tumor_vs_Normal", res = res, type = "apeglm")

res_df <- as.data.frame(res_shrunk) %>%
  rownames_to_column("ensembl_gene_id") %>%
  mutate(ensembl_clean = sub("\\..*$", "", ensembl_gene_id))

# Map Ensembl IDs to gene symbols
symbols <- mapIds(
  org.Hs.eg.db,
  keys = res_df$ensembl_clean,
  column = "SYMBOL",
  keytype = "ENSEMBL",
  multiVals = "first"
)

res_df$gene_symbol <- unname(symbols)

# Save full results
write.csv(res_df, file.path(outdir_results, "tcga_brca_deseq2_all_genes.csv"), row.names = FALSE)

# Significant genes
sig_df <- res_df %>%
  dplyr::filter(!is.na(gene_symbol)) %>%
  dplyr::filter(padj < 0.05, abs(log2FoldChange) > 1) %>%
  dplyr::arrange(padj)

write.csv(sig_df, file.path(outdir_results, "tcga_brca_deseq2_significant_genes.csv"), row.names = FALSE)
message("Significant genes: ", nrow(sig_df))

# -------------------------------
# Volcano plot
# -------------------------------
volcano_df <- res_df %>%
  mutate(
    neglog10padj = -log10(padj),
    signif = case_when(
      padj < 0.05 & log2FoldChange > 1 ~ "Upregulated in Tumor",
      padj < 0.05 & log2FoldChange < -1 ~ "Downregulated in Tumor",
      TRUE ~ "Not significant"
    )
  )

volcano_df$signif <- factor(
  volcano_df$signif,
  levels = c("Downregulated in Tumor", "Not significant", "Upregulated in Tumor")
)

# Optional labels for the most significant genes
label_df <- volcano_df %>%
  dplyr::filter(!is.na(gene_symbol), signif != "Not significant") %>%
  dplyr::arrange(padj) %>%
  dplyr::slice_head(n = 12)

p1 <- ggplot(volcano_df, aes(x = log2FoldChange, y = neglog10padj, color = signif)) +
  geom_point(alpha = 0.65, size = 1.2) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", linewidth = 0.4, color = "grey55") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", linewidth = 0.4, color = "grey55") +
  scale_color_manual(values = c(
    "Upregulated in Tumor" = "#D62728",
    "Downregulated in Tumor" = "#1F77B4",
    "Not significant" = "gray70"
  )) +
  labs(
    title = "TCGA-BRCA Volcano Plot",
    subtitle = "Red = upregulated in tumor, blue = downregulated in tumor",
    x = "log2 fold change (Tumor vs Normal)",
    y = expression(-log[10](adjusted~p-value)),
    color = NULL
  ) +
  theme_jei(base_size = 11) +
  theme(
    legend.position = "right",
    plot.subtitle = element_text(size = 10, hjust = 0.5)
  )

# Save volcano figure
save_jei_fig(
  p1,
  file.path(outdir_figures, "Fig1_tcga_brca_volcano.png"),
  width = 8,
  height = 6
)

# -------------------------------
# Top differentially expressed genes
# -------------------------------
top_df <- res_df %>%
  dplyr::filter(!is.na(gene_symbol)) %>%
  dplyr::arrange(padj) %>%
  dplyr::select(gene_symbol, log2FoldChange, padj, baseMean) %>%
  dplyr::slice_head(n = 50)

write.csv(top_df, file.path(outdir_results, "tcga_brca_top50_de_genes.csv"), row.names = FALSE)

# -------------------------------
# Session info
# -------------------------------
writeLines(capture.output(sessionInfo()), file.path(outdir_results, "sessionInfo_02_deseq_analysis.txt"))

message("Step 2 complete. Volcano plot saved to: ", file.path(outdir_figures, "Fig1_tcga_brca_volcano.png"))
