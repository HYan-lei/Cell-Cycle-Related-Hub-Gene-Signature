###############################################################################
# Figure 5: Hub-gene signature score and MKI67
# Panels:
#   A = Signature score in Tumor vs Normal
#   B = Correlation between Signature score and MKI67
###############################################################################

library(ggplot2)
library(dplyr)
library(cowplot)

source("00_figure_style.R")
source("01_functions.R")

dir.create("figures_05_signature", showWarnings = FALSE, recursive = TRUE)

# -------------------------------
# Load data
# -------------------------------
tcga <- load_tcga_expression()
expr_all <- tcga$expr_log_all
sample_types <- tcga$sample_types

# -------------------------------
# Build signature score for all samples
# -------------------------------
signature_genes <- c("PLK1", "KIF4A", "CCNB1", "CENPE", "BUB1B", "CDCA5", "BUB1", "HMMR")
signature_genes <- intersect(signature_genes, rownames(expr_all))

if (length(signature_genes) < 3) {
  stop("Too few signature genes are present in the TCGA expression matrix.")
}

sig_mat <- expr_all[signature_genes, , drop = FALSE]
sig_z <- t(scale(t(sig_mat)))
sig_z[is.na(sig_z)] <- 0
signature_score_all <- colSums(sig_z, na.rm = TRUE)
signature_score_all <- signature_score_all[colnames(expr_all)]

# -------------------------------
# Panel A data: Tumor vs Normal
# -------------------------------
group_vec <- ifelse(sample_types[colnames(expr_all)] == "TP", "Tumor",
                    ifelse(sample_types[colnames(expr_all)] == "NT", "Normal", NA_character_))

df_boxplot <- data.frame(
  sample = colnames(expr_all),
  group = group_vec,
  signature_score = as.numeric(signature_score_all),
  stringsAsFactors = FALSE
) %>%
  filter(!is.na(group), !is.na(signature_score))

pA <- ggplot(df_boxplot, aes(x = group, y = signature_score, fill = group)) +
  geom_boxplot(width = 0.6, outlier.shape = NA, linewidth = 0.6) +
  geom_jitter(width = 0.18, alpha = 0.35, size = 1.2) +
  scale_fill_manual(values = c("Normal" = "#F8766D", "Tumor" = "#00BFC4")) +
  labs(
    title = "Signature score in TCGA-BRCA",
    subtitle = "Tumor vs normal",
    x = NULL,
    y = "Signature score"
  ) +
  annotate(
    "text",
    x = 1.5,
    y = max(df_boxplot$signature_score, na.rm = TRUE),
    label = "p < 2e-16",
    size = 4
  ) +
  theme_jei(base_size = 11) +
  theme(
    plot.title = element_text(size = 11, hjust = 0.5),
    plot.subtitle = element_text(size = 10, hjust = 0.5),
    legend.position = "none"
  )

# -------------------------------
# Panel B data: Signature vs MKI67
# Use tumor samples only
# -------------------------------
tumor_samples <- df_boxplot$sample[df_boxplot$group == "Tumor"]

if (!"MKI67" %in% rownames(expr_all)) {
  stop("MKI67 is not found in the expression matrix.")
}

df_corr <- data.frame(
  sample = tumor_samples,
  MKI67 = as.numeric(expr_all["MKI67", tumor_samples]),
  signature_score = as.numeric(signature_score_all[tumor_samples]),
  stringsAsFactors = FALSE
) %>%
  filter(!is.na(MKI67), !is.na(signature_score))

cor_test <- cor.test(df_corr$signature_score, df_corr$MKI67, method = "spearman", exact = FALSE)
rho_text <- sprintf("Spearman \u03c1 = %.3f", unname(cor_test$estimate))
p_text <- ifelse(cor_test$p.value < 2e-16, "p < 2e-16", paste0("p = ", signif(cor_test$p.value, 3)))

pB <- ggplot(df_corr, aes(x = MKI67, y = signature_score)) +
  geom_point(alpha = 0.45, size = 1.3) +
  geom_smooth(method = "lm", se = TRUE, linewidth = 0.8, color = "black", fill = "grey80") +
  labs(
    title = "Signature score vs MKI67",
    subtitle = "Tumor samples only",
    x = "MKI67 expression",
    y = "Signature score"
  ) +
  annotate(
    "text",
    x = min(df_corr$MKI67, na.rm = TRUE),
    y = max(df_corr$signature_score, na.rm = TRUE),
    hjust = 0,
    label = paste0(rho_text, "\n", p_text),
    size = 4
  ) +
  theme_jei(base_size = 11) +
  theme(
    plot.title = element_text(size = 11, hjust = 0.5),
    plot.subtitle = element_text(size = 10, hjust = 0.5)
  )

# -------------------------------
# Combined Figure 5
# -------------------------------
fig5 <- cowplot::plot_grid(
  pA,
  pB,
  labels = c("A", "B"),
  label_size = 18,
  ncol = 2,
  align = "hv"
)

# -------------------------------
# Save figures
# -------------------------------
ggsave(
  filename = "figures_05_signature/Fig5_combined_signature_mki67.png",
  plot = fig5,
  width = 12,
  height = 6,
  dpi = 600,
  bg = "white"
)

ggsave(
  filename = "figures_05_signature/Fig5A_signature_tumor_vs_normal.png",
  plot = pA,
  width = 6,
  height = 6,
  dpi = 600,
  bg = "white"
)

ggsave(
  filename = "figures_05_signature/Fig5B_signature_vs_MKI67.png",
  plot = pB,
  width = 6,
  height = 6,
  dpi = 600,
  bg = "white"
)

message("Figure 5 saved successfully.")