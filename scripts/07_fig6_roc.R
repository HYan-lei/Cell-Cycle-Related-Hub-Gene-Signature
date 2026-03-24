###############################################################################
# Figure 6: Time-dependent ROC analysis
# Panels:
#   A = Hub-gene signature
#   B = Signature vs PLK1
###############################################################################

library(ggplot2)
library(dplyr)
library(cowplot)
library(scales)
library(timeROC)

source("00_figure_style.R")
source("01_functions.R")

dir.create("figures_06_roc", showWarnings = FALSE, recursive = TRUE)
dir.create("results_06_roc", showWarnings = FALSE, recursive = TRUE)
dir.create("data", showWarnings = FALSE, recursive = TRUE)

cache_file <- "data/TCGA_BRCA_ROC_cache_fig6.rds"
force_recompute <- FALSE

read_cached_roc <- function(cache_file) {
  if (file.exists(cache_file) && !force_recompute) {
    obj <- tryCatch(readRDS(cache_file), error = function(e) NULL)
    if (is.list(obj) && all(c("roc_times", "roc_sig_df", "roc_compare", "auc_df", "auc_compare") %in% names(obj))) {
      message("Loading cached ROC results: ", cache_file)
      return(obj)
    }
  }
  NULL
}

roc_curve_df <- function(roc_obj, roc_times, curve_prefix) {
  bind_rows(lapply(seq_along(roc_times), function(i) {
    data.frame(
      fpr = as.numeric(roc_obj$FP[, i]),
      tpr = as.numeric(roc_obj$TP[, i]),
      curve = paste0(curve_prefix, " ", roc_times[i] / 365, "-year"),
      year = roc_times[i] / 365,
      auc = as.numeric(roc_obj$AUC[i]),
      stringsAsFactors = FALSE
    )
  }))
}

make_common_theme <- function(base_size = 11) {
  theme_classic(base_size = base_size) +
    theme(
      plot.title = element_text(size = base_size, hjust = 0.5),
      plot.subtitle = element_text(size = base_size - 1, hjust = 0.5),
      axis.title = element_text(size = base_size),
      axis.text = element_text(size = base_size - 1),
      legend.title = element_text(size = base_size - 1),
      legend.text = element_text(size = base_size - 2),
      plot.margin = margin(t = 8, r = 8, b = 8, l = 8)
    )
}

plot_roc_panel <- function(df, title_text, palette, labels_map = NULL) {
  p <- ggplot(df, aes(x = fpr, y = tpr, color = curve)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey65", linewidth = 0.5) +
    geom_step(linewidth = 0.9) +
    coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
    scale_color_manual(values = palette, labels = labels_map) +
    labs(
      title = title_text,
      x = "1 - Specificity",
      y = "Sensitivity",
      color = NULL
    ) +
    make_common_theme(base_size = 11) +
    theme(
      legend.position = c(0.78, 0.22),
      legend.background = element_rect(fill = alpha("white", 0.85), color = NA),
      legend.key.width = unit(14, "pt"),
      plot.title = element_text(size = 11, hjust = 0.5)
    )
  p
}

roc_cached <- read_cached_roc(cache_file)

if (is.null(roc_cached)) {
  message("Computing ROC analysis from scratch...")

  tcga <- load_tcga_expression()
  clin <- load_clinical(tcga$clin_file)
  surv_bundle <- make_surv_df(tcga$expr_log_all, tcga$sample_types, clin)

  expr_log <- surv_bundle$expr_log
  surv_df <- surv_bundle$surv_df

  sig <- build_signature_score(expr_log, surv_df)

  roc_dat <- surv_df %>%
    mutate(
      signature_score = sig$signature_score[match(sample, names(sig$signature_score))],
      PLK1 = if ("PLK1" %in% rownames(expr_log)) as.numeric(expr_log["PLK1", sample]) else NA_real_
    )

  roc_dat <- roc_dat %>%
    filter(!is.na(OS_time), !is.na(OS_event), !is.na(signature_score))

  roc_times <- c(365, 3 * 365, 5 * 365)
  roc_times <- roc_times[roc_times < max(roc_dat$OS_time, na.rm = TRUE)]

  if (length(roc_times) == 0) {
    stop("No valid ROC time points available.")
  }

  roc_obj <- build_time_roc(
    T = roc_dat$OS_time,
    delta = roc_dat$OS_event,
    marker = roc_dat$signature_score,
    times = roc_times
  )

  roc_sig_df <- roc_curve_df(roc_obj, roc_times, "Signature")

  auc_df <- data.frame(
    model = "Signature",
    time_days = roc_times,
    time_years = round(roc_times / 365, 1),
    AUC = as.numeric(roc_obj$AUC),
    stringsAsFactors = FALSE
  )

  roc_obj_plk1 <- NULL
  roc_compare <- NULL
  auc_compare <- NULL

  if (!all(is.na(roc_dat$PLK1))) {
    roc_obj_plk1 <- build_time_roc(
      T = roc_dat$OS_time,
      delta = roc_dat$OS_event,
      marker = roc_dat$PLK1,
      times = roc_times
    )

    roc_compare <- bind_rows(
      roc_curve_df(roc_obj, roc_times, "Signature"),
      roc_curve_df(roc_obj_plk1, roc_times, "PLK1")
    )

    auc_compare <- bind_rows(
      data.frame(
        model = "Signature",
        time_days = roc_times,
        time_years = round(roc_times / 365, 1),
        AUC = as.numeric(roc_obj$AUC),
        stringsAsFactors = FALSE
      ),
      data.frame(
        model = "PLK1",
        time_days = roc_times,
        time_years = round(roc_times / 365, 1),
        AUC = as.numeric(roc_obj_plk1$AUC),
        stringsAsFactors = FALSE
      )
    )
  }

  roc_cached <- list(
    roc_times = roc_times,
    roc_sig_df = roc_sig_df,
    roc_compare = roc_compare,
    auc_df = auc_df,
    auc_compare = auc_compare,
    created_at = Sys.time()
  )

  saveRDS(roc_cached, cache_file)
  message("Saved ROC cache to: ", cache_file)
}

write_csv(roc_cached$auc_df, "results_06_roc/TCGA_BRCA_ROC_summary.csv")
if (!is.null(roc_cached$auc_compare)) {
  write_csv(roc_cached$auc_compare, "results_06_roc/TCGA_BRCA_ROC_signature_vs_PLK1.csv")
}

# -------------------------------
# Panel A: Signature only
# -------------------------------
sig_auc_labels <- roc_cached$auc_df %>%
  mutate(
    curve = paste0("Signature ", time_years, "-year"),
    label = paste0(time_years, "-year AUC = ", sprintf("%.3f", AUC))
  )

sig_label_map <- setNames(sig_auc_labels$label, sig_auc_labels$curve)

sig_palette <- c(
  "Signature 1-year" = "#F8766D",
  "Signature 3-year" = "#00BA38",
  "Signature 5-year" = "#619CFF"
)

df_sig <- roc_cached$roc_sig_df
df_sig$curve <- factor(df_sig$curve, levels = names(sig_palette))

pA <- plot_roc_panel(
  df = df_sig,
  title_text = "TCGA-BRCA time-dependent ROC\nfor hub-gene signature",
  palette = sig_palette,
  labels_map = sig_label_map
)

# -------------------------------
# Panel B: Signature vs PLK1
# -------------------------------
comp_palette <- c(
  "PLK1 1-year" = "#F8766D",
  "PLK1 3-year" = "#B79F00",
  "PLK1 5-year" = "#00BA38",
  "Signature 1-year" = "#00BFC4",
  "Signature 3-year" = "#619CFF",
  "Signature 5-year" = "#F564E3"
)

pB <- NULL
if (!is.null(roc_cached$roc_compare)) {
  df_comp <- roc_cached$roc_compare
  df_comp$curve <- factor(
    df_comp$curve,
    levels = c(
      "PLK1 1-year", "PLK1 3-year", "PLK1 5-year",
      "Signature 1-year", "Signature 3-year", "Signature 5-year"
    )
  )

  pB <- plot_roc_panel(
    df = df_comp,
    title_text = "TCGA-BRCA time-dependent ROC:\nsignature vs PLK1",
    palette = comp_palette
  )
} else {
  pB <- ggplot() + theme_void() + labs(title = "PLK1 ROC not available")
}

# -------------------------------
# Combined figure
# -------------------------------
fig6 <- cowplot::plot_grid(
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
  filename = "figures_06_roc/Fig6_combined_ROC.png",
  plot = fig6,
  width = 12,
  height = 6,
  dpi = 600,
  bg = "white"
)

ggsave(
  filename = "figures_06_roc/Fig6A_signature_ROC.png",
  plot = pA,
  width = 6,
  height = 6,
  dpi = 600,
  bg = "white"
)

ggsave(
  filename = "figures_06_roc/Fig6B_signature_vs_PLK1_ROC.png",
  plot = pB,
  width = 6,
  height = 6,
  dpi = 600,
  bg = "white"
)

message("Figure 6 saved successfully.")