###############################################################################
# Shared functions for TCGA BRCA analysis
###############################################################################

library(TCGAbiolinks)
library(SummarizedExperiment)
library(dplyr)

# -------------------------------
# Safe numeric conversion
# -------------------------------
safe_numeric <- function(x) {
  suppressWarnings(as.numeric(as.character(x)))
}

# -------------------------------
# Extract gene symbol
# -------------------------------
extract_gene_symbol <- function(row_annot) {
  if ("gene_name" %in% colnames(row_annot)) {
    return(row_annot$gene_name)
  } else if ("external_gene_name" %in% colnames(row_annot)) {
    return(row_annot$external_gene_name)
  } else if ("gene_id" %in% colnames(row_annot)) {
    return(row_annot$gene_id)
  } else {
    stop("No gene symbol column found in row annotation.")
  }
}

# -------------------------------
# Load TCGA expression
# -------------------------------
load_tcga_expression <- function() {
  dir.create("data", showWarnings = FALSE, recursive = TRUE)

  se_file <- "data/tcga_brca_se.rds"

  if (file.exists(se_file)) {
    message("Loading cached TCGA data...")
    se <- readRDS(se_file)
  } else {
    message("Downloading TCGA data...")
    query <- GDCquery(
      project = "TCGA-BRCA",
      data.category = "Transcriptome Profiling",
      data.type = "Gene Expression Quantification",
      workflow.type = "STAR - Counts"
    )
    GDCdownload(query)
    se <- GDCprepare(query)
    saveRDS(se, se_file)
  }

  counts <- assay(se)
  metadata <- as.data.frame(colData(se))
  row_annot <- as.data.frame(rowData(se))

  gene_symbol <- extract_gene_symbol(row_annot)
  keep <- !is.na(gene_symbol) & gene_symbol != ""

  counts <- counts[keep, , drop = FALSE]
  gene_symbol <- gene_symbol[keep]

  expr_df <- data.frame(gene_symbol = gene_symbol, counts, check.names = FALSE)
  expr_df <- aggregate(. ~ gene_symbol, data = expr_df, FUN = mean)

  rownames(expr_df) <- expr_df$gene_symbol
  expr_df$gene_symbol <- NULL

  expr_mat <- as.matrix(expr_df)
  expr_log <- log2(expr_mat + 1)

  all_samples <- colnames(expr_log)

  # Try to use metadata sample type first
  sample_types <- NULL
  if ("shortLetterCode" %in% colnames(metadata) && nrow(metadata) == length(all_samples)) {
    sample_types <- metadata$shortLetterCode
    names(sample_types) <- all_samples
  } else if ("sample_type" %in% colnames(metadata) && nrow(metadata) == length(all_samples)) {
    sample_types <- metadata$sample_type
    names(sample_types) <- all_samples
  } else {
    # Fallback: use TCGA sample type parser and align by sample IDs
    sample_types <- rep(NA_character_, length(all_samples))
    names(sample_types) <- all_samples

    tp <- TCGAbiolinks::TCGAquery_SampleTypes(all_samples, typesample = "TP")
    nt <- TCGAbiolinks::TCGAquery_SampleTypes(all_samples, typesample = "NT")

    sample_types[all_samples %in% tp] <- "TP"
    sample_types[all_samples %in% nt] <- "NT"
  }

  list(
    expr_log_all = expr_log,
    sample_types = sample_types,
    clin_file = "data/tcga_brca_clinical.rds"
  )
}

# -------------------------------
# Load clinical data
# -------------------------------
load_clinical <- function(clin_file) {
  if (file.exists(clin_file)) {
    message("Loading cached clinical data...")
    clin <- readRDS(clin_file)
  } else {
    message("Downloading TCGA-BRCA clinical data...")
    clin <- GDCquery_clinic(project = "TCGA-BRCA", type = "clinical")
    saveRDS(clin, clin_file)
  }

  if ("submitter_id" %in% colnames(clin)) {
    clin$patient <- substr(clin$submitter_id, 1, 12)
  } else if ("bcr_patient_barcode" %in% colnames(clin)) {
    clin$patient <- substr(clin$bcr_patient_barcode, 1, 12)
  } else {
    stop("Could not find a patient identifier column in clinical data.")
  }

  clin$OS_time <- NA_real_
  clin$OS_event <- NA_integer_

  if ("days_to_death" %in% colnames(clin)) {
    idx_dead <- !is.na(clin$days_to_death)
    clin$OS_time[idx_dead] <- safe_numeric(clin$days_to_death[idx_dead])
  }
  if ("days_to_last_follow_up" %in% colnames(clin)) {
    idx_follow <- is.na(clin$OS_time) & !is.na(clin$days_to_last_follow_up)
    clin$OS_time[idx_follow] <- safe_numeric(clin$days_to_last_follow_up[idx_follow])
  }
  if ("days_to_last_contact" %in% colnames(clin)) {
    idx_contact <- is.na(clin$OS_time) & !is.na(clin$days_to_last_contact)
    clin$OS_time[idx_contact] <- safe_numeric(clin$days_to_last_contact[idx_contact])
  }

  if ("vital_status" %in% colnames(clin)) {
    clin$OS_event <- ifelse(tolower(clin$vital_status) == "dead", 1, 0)
  } else {
    stop("Could not find vital_status in clinical data.")
  }

  clin %>%
    filter(!is.na(patient), !is.na(OS_time), !is.na(OS_event)) %>%
    distinct(patient, .keep_all = TRUE)
}

# -------------------------------
# Build survival dataframe
# -------------------------------
make_surv_df <- function(expr_log_all, sample_types, clin) {
  all_samples <- colnames(expr_log_all)

  tumor_samples <- names(sample_types)[sample_types == "TP"]
  tumor_samples <- intersect(all_samples, tumor_samples)

  # Fallback if the names are not aligned
  if (length(tumor_samples) == 0) {
    tumor_samples <- TCGAbiolinks::TCGAquery_SampleTypes(all_samples, typesample = "TP")
    tumor_samples <- intersect(all_samples, tumor_samples)
  }

  if (length(tumor_samples) == 0) {
    stop("No tumor samples were matched to the expression matrix.")
  }

  expr_log <- expr_log_all[, tumor_samples, drop = FALSE]

  sample_map <- data.frame(
    sample = colnames(expr_log),
    patient = substr(colnames(expr_log), 1, 12),
    stringsAsFactors = FALSE
  ) %>%
    distinct(patient, .keep_all = TRUE)

  expr_log <- expr_log[, sample_map$sample, drop = FALSE]

  surv_df <- inner_join(sample_map, clin, by = "patient") %>%
    filter(sample %in% colnames(expr_log))

  list(
    expr_log = expr_log,
    surv_df = surv_df
  )
}

# -------------------------------
# Build signature score
# -------------------------------
build_signature_score <- function(expr_log, surv_df) {
  genes <- c("PLK1", "KIF4A", "CCNB1", "CENPE", "BUB1B", "CDCA5", "BUB1", "HMMR")
  genes <- intersect(genes, rownames(expr_log))

  if (length(genes) < 3) {
    stop("Too few signature genes are present in the expression matrix.")
  }

  common_samples <- intersect(surv_df$sample, colnames(expr_log))
  if (length(common_samples) == 0) {
    stop("No overlapping samples between survival table and expression matrix.")
  }

  mat <- expr_log[genes, common_samples, drop = FALSE]
  mat_z <- t(scale(t(mat)))
  mat_z[is.na(mat_z)] <- 0

  score <- colSums(mat_z, na.rm = TRUE)

  list(
    signature_score = score,
    signature_genes = genes
  )
}

# -------------------------------
# Time-dependent ROC
# -------------------------------
build_time_roc <- function(T, delta, marker, times) {
  timeROC::timeROC(
    T = as.numeric(T),
    delta = as.numeric(delta),
    marker = as.numeric(marker),
    cause = 1,
    weighting = "marginal",
    times = as.numeric(times),
    iid = TRUE
  )
}