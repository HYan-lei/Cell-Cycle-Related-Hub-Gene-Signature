###############################################################################
# 04_fig3_validation_combined_styled.R
# Purpose: Combine GEO validation boxplots for Figure 3 in a consistent style.
# Inputs:
#   - 06_validate_hub_genes_GSE42568.R
#   - 06_validate_hub_genes_GSE45827.R
# Outputs:
#   - figures_03_validation/Fig3A_GSE42568_validation.png
#   - figures_03_validation/Fig3B_GSE45827_validation.png
#   - figures_03_validation/Fig3_combined_validation.png
###############################################################################

# -------------------------------
# Packages
# -------------------------------
if (!requireNamespace("patchwork", quietly = TRUE)) install.packages("patchwork")
if (!requireNamespace("ggplot2", quietly = TRUE)) install.packages("ggplot2")
if (!requireNamespace("scales", quietly = TRUE)) install.packages("scales")

library(ggplot2)
library(patchwork)
library(scales)

# -------------------------------
# Style helpers
# -------------------------------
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
        legend.key.width = grid::unit(14, "pt"),
        panel.grid = element_blank()
      )
  }
}

save_jei_fig <- function(plot, filename, width = 6, height = 6) {
  ggsave(filename = filename, plot = plot, width = width, height = height,
         dpi = 600, bg = "white")
}

dir.create("figures_03_validation", showWarnings = FALSE, recursive = TRUE)

# -------------------------------
# Helper to source a validation script and capture its p_box
# -------------------------------
run_validation_script <- function(script_path) {
  if (!file.exists(script_path)) {
    stop("Missing script: ", script_path)
  }

  # Source into a clean temporary environment so objects do not overwrite each other
  e <- new.env(parent = globalenv())
  source(script_path, local = e, echo = FALSE)

  if (!exists("p_box", envir = e, inherits = FALSE)) {
    stop("The script did not create a p_box object: ", script_path)
  }

  list(
    p_box = get("p_box", envir = e),
    p_scatter = if (exists("p_scatter", envir = e, inherits = FALSE)) get("p_scatter", envir = e) else NULL,
    validated = if (exists("validated", envir = e, inherits = FALSE)) get("validated", envir = e) else NULL
  )
}

# -------------------------------
# Run both validation scripts
# -------------------------------
res42568 <- run_validation_script("06_validate_hub_genes_GSE42568.R")
res45827 <- run_validation_script("06_validate_hub_genes_GSE45827.R")

# -------------------------------
# Apply shared style to the captured plots
# -------------------------------
pA <- res42568$p_box +
  theme_jei(base_size = 11) +
  theme(
    legend.position = "none",
    strip.background = element_rect(fill = "grey95", color = "grey80"),
    strip.text = element_text(size = 9, face = "plain")
  ) +
  labs(
    title = "GSE42568 validation of top hub genes",
    x = NULL,
    y = "Expression"
  )

pB <- res45827$p_box +
  theme_jei(base_size = 11) +
  theme(
    legend.position = "none",
    strip.background = element_rect(fill = "grey95", color = "grey80"),
    strip.text = element_text(size = 9, face = "plain")
  ) +
  labs(
    title = "GSE45827 validation of top hub genes",
    x = NULL,
    y = "Expression"
  )

# -------------------------------
# Combined figure
# -------------------------------
fig3 <- pA + pB + plot_layout(ncol = 2) + plot_annotation(tag_levels = "A")

# -------------------------------
# Save
# -------------------------------
save_jei_fig(pA, "figures_03_validation/Fig3A_GSE42568_validation.png", width = 13, height = 8)
save_jei_fig(pB, "figures_03_validation/Fig3B_GSE45827_validation.png", width = 13, height = 8)
save_jei_fig(fig3, "figures_03_validation/Fig3_combined_validation.png", width = 18, height = 8)

message("Figure 3 validation panels saved successfully.")
