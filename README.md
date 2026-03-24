# A Cell Cycle–Related Hub Gene Signature Predicts Survival in Breast Cancer

## Overview
This project identifies a cell cycle–related gene signature associated with breast cancer prognosis using TCGA data and validates findings in independent GEO datasets.

The analysis includes:
- Differential expression analysis
- Protein–protein interaction (PPI) network construction
- Gene Ontology (GO) enrichment
- External dataset validation
- Survival analysis
- Gene signature construction
- Time-dependent ROC analysis

---

## Project Structure
BRCA_hub_gene_signature/
├── 00_figure_style.R
├── 01_functions.R
├── scripts/
├── figures/
├── results/
├── data/
└── docs/


---

## How to Run

Run scripts in the following order:

1. Download and preprocess data

Rscript scripts/01_download_tcga_data.R
Rscript 00_figure_style.R
Rscript 01_functions.R


2. Generate figures

Rscript scripts/02_fig1_volcano.R
Rscript scripts/03_fig2_ppi_go.R
Rscript scripts/04_fig3_validation.R
Rscript scripts/05_fig4_survival.R
Rscript scripts/06_fig5_signature_mki67.R
Rscript scripts/07_fig6_roc.R


---

## Figures

| Figure | Description |
|------|-------------|
| Fig 1 | Volcano plot of differentially expressed genes |
| Fig 2 | PPI network and GO enrichment |
| Fig 3 | Validation in GEO datasets |
| Fig 4 | Kaplan–Meier survival analysis |
| Fig 5 | Signature score and MKI67 correlation |
| Fig 6 | Time-dependent ROC curves |

---

## Data Sources

- TCGA-BRCA (via TCGAbiolinks)
- GEO datasets: GSE42568, GSE45827

---

## Requirements

R packages:
- TCGAbiolinks
- SummarizedExperiment
- dplyr
- ggplot2
- survminer
- survival
- timeROC
- patchwork
- cowplot

---

## Notes

- Large raw data files are not included in this repository.
- Data will be downloaded automatically when scripts are run.
- Cached data is stored in the `data/` directory.

---

## Authors
Christopher Wang  
Montgomery Blair High School