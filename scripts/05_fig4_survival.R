###############################################################################
# Figure 4: Kaplan-Meier survival analysis
# Panels:
#   A = PLK1
#   B = Hub-gene signature
# Each panel includes the survival curve + risk table below it.
###############################################################################

library(ggplot2)
library(dplyr)
library(survival)
library(survminer)
library(gridExtra)
library(cowplot)
library(grid)

# Shared style + functions
source("00_figure_style.R")
source("01_functions.R")

# Output folder
dir.create("figures_04_survival", showWarnings = FALSE, recursive = TRUE)

# -------------------------------
# Load data
# -------------------------------
tcga <- load_tcga_expression()
clin <- load_clinical(tcga$clin_file)
surv_bundle <- make_surv_df(tcga$expr_log_all, tcga$sample_types, clin)

expr_log <- surv_bundle$expr_log
surv_df <- surv_bundle$surv_df

# -------------------------------
# Build signature score
# -------------------------------
sig <- build_signature_score(expr_log, surv_df)

surv_df <- surv_df %>%
  mutate(
    signature_score = sig$signature_score[match(sample, names(sig$signature_score))],
    PLK1 = if ("PLK1" %in% rownames(expr_log)) as.numeric(expr_log["PLK1", sample]) else NA_real_
  )

# Remove missing values for each analysis
surv_df_plk1 <- surv_df %>%
  filter(!is.na(PLK1), !is.na(OS_time), !is.na(OS_event))

surv_df_sig <- surv_df %>%
  filter(!is.na(signature_score), !is.na(OS_time), !is.na(OS_event))

# -------------------------------
# Helper to make one KM panel
# -------------------------------
make_km_panel <- function(dat, score_col, panel_title) {
  dat <- dat %>%
    mutate(
      group = ifelse(.data[[score_col]] >= median(.data[[score_col]], na.rm = TRUE), "High", "Low"),
      group = factor(group, levels = c("Low", "High"))
    )

  fit <- survfit(Surv(OS_time, OS_event) ~ group, data = dat)

  km <- ggsurvplot(
    fit,
    data = dat,
    risk.table = TRUE,
    pval = TRUE,
    conf.int = FALSE,
    palette = c("Low" = "#F8766D", "High" = "#00BFC4"),
    legend.title = NULL,
    legend.labs = c("Low", "High"),
    xlab = "Days",
    ylab = "Overall survival probability",
    risk.table.height = 0.25,
    risk.table.col = "strata",
    ggtheme = theme_jei(base_size = 11),
    tables.theme = theme_jei(base_size = 9)
  )

  km$plot <- km$plot +
    labs(title = panel_title) +
    theme(
      plot.title = element_text(size = 11, hjust = 0.5),
      legend.position = "right"
    )

  km$table <- km$table +
    theme(
      axis.text = element_text(size = 8),
      plot.title = element_text(size = 9, hjust = 0.5),
      legend.position = "none"
    )

  panel <- arrangeGrob(
    grobs = list(km$plot, km$table),
    ncol = 1,
    heights = c(3, 1)
  )

  return(panel)
}

# -------------------------------
# Build panels
# -------------------------------
panelA <- make_km_panel(surv_df_plk1, "PLK1", "TCGA-BRCA OS: PLK1")
panelB <- make_km_panel(surv_df_sig, "signature_score", "TCGA-BRCA OS: hub-gene signature")

# -------------------------------
# Combine A + B
# -------------------------------
fig4 <- cowplot::plot_grid(
  panelA,
  panelB,
  labels = c("A", "B"),
  label_size = 18,
  ncol = 2,
  align = "hv"
)

# -------------------------------
# Save figures
# -------------------------------
ggsave(
  filename = "figures_04_survival/Fig4_combined_KM.png",
  plot = fig4,
  width = 12,
  height = 7,
  dpi = 600,
  bg = "white"
)

ggsave(
  filename = "figures_04_survival/Fig4A_PLK1_KM.png",
  plot = panelA,
  width = 6,
  height = 7,
  dpi = 600,
  bg = "white"
)

ggsave(
  filename = "figures_04_survival/Fig4B_signature_KM.png",
  plot = panelB,
  width = 6,
  height = 7,
  dpi = 600,
  bg = "white"
)

message("Figure 4 saved successfully.")