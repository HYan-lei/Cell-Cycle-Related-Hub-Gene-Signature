###############################################################################
# 01_download_tcga_data.R
# Purpose: Download TCGA-BRCA RNA-seq data and cache locally
###############################################################################

# Install packages if needed
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")

packages <- c("TCGAbiolinks", "SummarizedExperiment")
for (p in packages) {
  if (!requireNamespace(p, quietly = TRUE)) {
    BiocManager::install(p)
  }
}

library(TCGAbiolinks)
library(SummarizedExperiment)

# Create data folder
dir.create("data", showWarnings = FALSE)

# File path
data_file <- "data/tcga_brca_se.rds"

# Check if data already exists
if (file.exists(data_file)) {
  message("✅ Loading cached TCGA data...")
  se <- readRDS(data_file)
  
} else {
  message("⬇️ Downloading TCGA-BRCA data from GDC...")

  query <- GDCquery(
    project = "TCGA-BRCA",
    data.category = "Transcriptome Profiling",
    data.type = "Gene Expression Quantification",
    workflow.type = "STAR - Counts"
  )

  GDCdownload(query)
  se <- GDCprepare(query)

  # Save for reuse
  saveRDS(se, data_file)
  message("💾 Data saved to: ", data_file)
}

# Quick summary
cat("\n📊 Dataset summary:\n")
cat("Genes:", nrow(se), "\n")
cat("Samples:", ncol(se), "\n")

# Save a lightweight version too (optional but useful)
counts <- assay(se)
coldata <- as.data.frame(colData(se))

saveRDS(counts, "data/counts.rds")
saveRDS(coldata, "data/metadata.rds")

message("✅ Done.")
writeLines(capture.output(sessionInfo()), "data/sessionInfo_01_download.txt")