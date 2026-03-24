# 00_figure_style.R
library(ggplot2)
library(grid)
library(scales)

theme_jei <- function(base_size = 11) {
  theme_classic(base_size = base_size) +
    theme(
      plot.title = element_text(size = base_size, hjust = 0.5),
      plot.subtitle = element_text(size = base_size - 1, hjust = 0.5),
      axis.title = element_text(size = base_size),
      axis.text = element_text(size = base_size - 1, color = "black"),
      legend.title = element_text(size = base_size - 1),
      legend.text = element_text(size = base_size - 2),
      strip.text = element_text(size = base_size - 1),
      plot.margin = margin(8, 8, 8, 8),
      legend.key.width = unit(14, "pt"),
      panel.grid = element_blank()
    )
}

scale_fill_jei_tumor_normal <- function() {
  scale_fill_manual(values = c(Normal = "#F8766D", Tumor = "#00BFC4"))
}

scale_color_jei_tumor_normal <- function() {
  scale_color_manual(values = c(Normal = "#F8766D", Tumor = "#00BFC4"))
}

save_jei_fig <- function(plot, filename, width = 6, height = 6) {
  ggsave(
    filename = filename,
    plot = plot,
    width = width,
    height = height,
    dpi = 600,
    bg = "white"
  )
}