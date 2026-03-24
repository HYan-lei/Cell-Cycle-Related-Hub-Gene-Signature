###############################################################################
# 03_fig2_ppi_go_combined_styled_v2.R
# Purpose: Combine Figure 2 panels:
#   A) STRING PPI network of hub genes
#   B) GO Biological Process enrichment dot plot
#
# Inputs (from prior steps):
#   - results/step3_string_node_table.csv
#   - results/step3_string_edges_raw.csv
#   - results/step4_GO_enrichment.csv
#   - optional: 00_figure_style.R
#
# Outputs:
#   - figures_02_deseq/Fig2A_PPI_network.png
#   - figures_02_deseq/Fig2B_GO_enrichment.png
#   - figures_02_deseq/Fig2_combined_PPI_GO.png
###############################################################################

# -------------------------------
# Package setup
# -------------------------------
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")

pkgs_cran <- c(
  "tidyverse", "igraph", "ggraph", "patchwork", "scales",
  "stringr", "readr", "grid"
)

for (p in pkgs_cran) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}

library(tidyverse)
library(igraph)
library(ggraph)
library(patchwork)
library(scales)
library(stringr)
library(readr)
library(grid)

# -------------------------------
# Shared figure style
# -------------------------------
if (file.exists("00_figure_style.R")) {
  source("00_figure_style.R")
}

if (!exists("theme_jei")) {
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
}

if (!exists("save_jei_fig")) {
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
}

# -------------------------------
# Settings
# -------------------------------
outdir_results <- "results"
outdir_figures <- "figures_02_deseq"

dir.create(outdir_results, showWarnings = FALSE, recursive = TRUE)
dir.create(outdir_figures, showWarnings = FALSE, recursive = TRUE)

node_file <- file.path(outdir_results, "step3_string_node_table.csv")
edge_file <- file.path(outdir_results, "step3_string_edges_raw.csv")
go_file   <- file.path(outdir_results, "step4_GO_enrichment.csv")

fig_ppi      <- file.path(outdir_figures, "Fig2A_PPI_network.png")
fig_go       <- file.path(outdir_figures, "Fig2B_GO_enrichment.png")
fig_combined <- file.path(outdir_figures, "Fig2_combined_PPI_GO.png")

# -------------------------------
# Input checks
# -------------------------------
if (!file.exists(node_file)) stop("Missing file: ", node_file, ". Run Step 3 first.")
if (!file.exists(edge_file)) stop("Missing file: ", edge_file, ". Run Step 3 first.")
if (!file.exists(go_file))   stop("Missing file: ", go_file, ". Run Step 4 first.")

node_df <- read.csv(node_file, stringsAsFactors = FALSE)
edge_df <- read.csv(edge_file, stringsAsFactors = FALSE)
go_df   <- read.csv(go_file, stringsAsFactors = FALSE)

# -------------------------------
# Helpers
# -------------------------------
parse_gene_ratio <- function(x) {
  x <- as.character(x)
  sapply(x, function(z) {
    parts <- strsplit(z, "/", fixed = TRUE)[[1]]
    if (length(parts) != 2) return(NA_real_)
    num <- suppressWarnings(as.numeric(parts[1]))
    den <- suppressWarnings(as.numeric(parts[2]))
    if (is.na(num) || is.na(den) || den == 0) return(NA_real_)
    num / den
  })
}

wrap_term <- function(x, width = 35) {
  stringr::str_wrap(x, width = width)
}

# -------------------------------
# Clean node and edge tables
# -------------------------------
required_node_cols <- c("STRING_id", "gene_symbol", "degree", "log2FoldChange")
missing_node_cols <- setdiff(required_node_cols, colnames(node_df))
if (length(missing_node_cols) > 0) {
  stop("Node table is missing columns: ", paste(missing_node_cols, collapse = ", "))
}

required_edge_cols <- c("from", "to")
missing_edge_cols <- setdiff(required_edge_cols, colnames(edge_df))
if (length(missing_edge_cols) > 0) {
  stop("Edge table is missing columns: ", paste(missing_edge_cols, collapse = ", "))
}

node_df <- node_df %>%
  dplyr::mutate(
    name = STRING_id,
    label = ifelse(is.na(gene_symbol) | gene_symbol == "", STRING_id, gene_symbol),
    degree = as.numeric(degree),
    log2FoldChange = as.numeric(log2FoldChange)
  ) %>%
  dplyr::distinct(name, .keep_all = TRUE)

edge_df <- edge_df %>%
  dplyr::filter(!is.na(from), !is.na(to))

# Build graph
ppi_graph <- igraph::graph_from_data_frame(
  d = edge_df,
  vertices = node_df,
  directed = FALSE
)

# Keep the top hubs only for readability
hub_nodes <- node_df %>%
  dplyr::arrange(dplyr::desc(degree), dplyr::desc(abs(log2FoldChange))) %>%
  dplyr::slice_head(n = 40)

hub_ids <- hub_nodes$name
ppi_graph_plot <- induced_subgraph(ppi_graph, vids = V(ppi_graph)[name %in% hub_ids])

# Subgraph annotations
hub_deg <- degree(ppi_graph_plot)
V(ppi_graph_plot)$degree_plot <- as.numeric(hub_deg[V(ppi_graph_plot)$name])
V(ppi_graph_plot)$label_plot <- ifelse(is.na(V(ppi_graph_plot)$label) | V(ppi_graph_plot)$label == "",
                                       V(ppi_graph_plot)$name,
                                       V(ppi_graph_plot)$label)
V(ppi_graph_plot)$label_plot[is.na(V(ppi_graph_plot)$degree_plot)] <- V(ppi_graph_plot)$name[is.na(V(ppi_graph_plot)$degree_plot)]

label_threshold <- quantile(V(ppi_graph_plot)$degree_plot, 0.85, na.rm = TRUE)
V(ppi_graph_plot)$show_label <- ifelse(V(ppi_graph_plot)$degree_plot >= label_threshold,
                                       V(ppi_graph_plot)$label_plot,
                                       "")

# -------------------------------
# Panel A: PPI network
# -------------------------------
set.seed(42)
p_ppi <- ggraph(ppi_graph_plot, layout = "fr") +
  geom_edge_link(alpha = 0.20, colour = "grey75", linewidth = 0.35) +
  geom_node_point(aes(size = degree_plot, color = log2FoldChange), alpha = 0.95) +
  geom_node_text(aes(label = show_label), repel = TRUE, size = 3, color = "black",
                 max.overlaps = Inf, box.padding = 0.35, point.padding = 0.2) +
  scale_size_continuous(range = c(2.5, 8), guide = "none") +
  scale_color_gradient2(
    low = "#2C7BB6",
    mid = "grey85",
    high = "#D7191C",
    midpoint = 0,
    name = "log2FC"
  ) +
  labs(
    title = "Protein-protein interaction network of hub genes",
    subtitle = "Top 40 hub genes from STRING network",
    x = NULL,
    y = NULL,
    color = NULL
  ) +
  theme_jei(base_size = 11) +
  theme(
    legend.position = "right",
    plot.title = element_text(size = 11, hjust = 0.5),
    plot.subtitle = element_text(size = 10, hjust = 0.5)
  )

# -------------------------------
# Prepare GO data for a cleaner dot plot
# -------------------------------
go_top <- go_df %>%
  dplyr::filter(!is.na(Description), !is.na(GeneRatio), !is.na(p.adjust)) %>%
  dplyr::mutate(
    gene_ratio = parse_gene_ratio(GeneRatio),
    neglog10_padj = -log10(p.adjust),
    term = wrap_term(Description, width = 40)
  ) %>%
  dplyr::filter(!is.na(gene_ratio)) %>%
  dplyr::arrange(p.adjust) %>%
  dplyr::slice_head(n = 15)

if (nrow(go_top) == 0) {
  stop("GO table is empty after filtering. Check step4_GO_enrichment.csv.")
}

# -------------------------------
# Panel B: GO enrichment dot plot
# -------------------------------
p_go <- ggplot(go_top, aes(x = gene_ratio, y = reorder(term, gene_ratio))) +
  geom_point(aes(size = Count, color = neglog10_padj), alpha = 0.95) +
  scale_color_gradient(
    low = "#FDE0DD",
    high = "#CB181D",
    name = expression(-log[10](adj~p))
  ) +
  scale_size_continuous(range = c(2.5, 8), name = "Gene count") +
  scale_x_continuous(labels = percent_format(accuracy = 1)) +
  labs(
    title = "GO biological process enrichment of hub genes",
    subtitle = "Top 15 terms by adjusted p-value",
    x = "Gene ratio",
    y = NULL
  ) +
  theme_jei(base_size = 11) +
  theme(
    axis.text.y = element_text(size = 9),
    plot.title = element_text(size = 11, hjust = 0.5),
    plot.subtitle = element_text(size = 10, hjust = 0.5),
    legend.position = "right"
  )

# -------------------------------
# Combined figure (keep legends separate so GO does not inherit log2FC)
# -------------------------------
# Use guides = "keep" so each panel retains its own legend area.
fig2 <- p_ppi + p_go + plot_layout(ncol = 2, widths = c(1.15, 1), guides = "keep") +
  plot_annotation(tag_levels = "A")

# -------------------------------
# Save outputs
# -------------------------------
save_jei_fig(p_ppi, fig_ppi, width = 6.5, height = 6)
save_jei_fig(p_go, fig_go, width = 6.5, height = 6)
save_jei_fig(fig2, fig_combined, width = 13, height = 6.2)

message("Figure 2 saved successfully to: ", outdir_figures)
writeLines(capture.output(sessionInfo()), file.path(outdir_results, "sessionInfo_03_fig2_combined.txt"))
