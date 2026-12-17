###############################################################
# Myeloid subpopulation analysis
###############################################################

# Libraries ----
library(Seurat)
library(SeuratObject)
library(dplyr)
library(ggplot2)
library(tidyr)
library(tibble)
library(svglite)
library(UCell)
library(readr)
library(purrr)
library(scales)

# Set up directories
input_dir <- "Path_to_file"
output_dir <- "Path_to_file"
gene_list_dir <- "Path_to_file"

###############################################################################
# Load and subset Myeloid cells from scRNAseq objects
###############################################################################

# scRNAseq DATASET FILTERING CRITERIA:
# Retains only primary tumour glioblastoma samples
# Harmonises cell type annotations across the six datasets
# Creates Seurat objects containing only Myeloid cells

###############################################################################
# DATASET FILTERING CRITERIA
###############################################################################

dataset_filters <- list(
  Ebert = list(),
  LeBlanc = list(
    sample = c(
      "JK124_reg1_tis_1", "JK124_reg1_tis_2",
      "JK124_reg2_tis_1", "JK124_reg2_tis_2",
      "JK125_reg1_tis_1.1", "JK125_reg1_tis_1.2",
      "JK125_reg2_tis_1", "JK125_reg2_tis_2_r1",
      "JK126_reg1_tis_1.1", "JK126_reg1_tis_1.2",
      "JK126_reg2_tis_1",
      "JK134_reg1_tis_1", "JK134_reg2_tis_1",
      "JK136_reg1_tis_1", "JK136_reg2_tis_1",
      "JK136_reg2_tis_2_br",
      "JK142_reg1_tis_1", "JK142_reg2_tis_1",
      "JK142_reg2_tis_2.1_br", "JK142_reg2_tis_2.2_br",
      "JK152_reg1_tis_1", "JK152_reg2_tis_1",
      "JK153_reg1_tis_1", "JK153_reg2_tis_1",
      "JK156_reg1_tis_1", "JK156_reg2_tis_1",
      "JK156_reg2_tis_2_br",
      "JK163_reg1_tis_1", "JK163_reg2_tis_1"
    )
  ),
  Abdelfattah = list(Type = "GBM"),
  Chen = list(
    orig.ident = c(
      "PDC001", "PJ052", "PJ053",
      "PW016-703", "PW017-703", "PW032-710",
      "PW035-710", "PW039-705"
    )
  ),
  Couturier = list(
    orig.ident = c(
      "BT333", "BT338_1of2", "BT338_2of2",
      "BT346", "BT363_1of2", "BT363_2of2",
      "BT364_1of2", "BT364_2of2", "BT368",
      "BT389", "BT390", "BT397_1of2",
      "BT397_2of2", "BT400", "BT402",
      "BT407", "BT409"
    )
  ),
  Nomura = list(PvsR = "Primary")
)

# Original cell type metadata for each dataset
celltype_metadata <- c(
  Ebert = "combined_clusters_annot",
  LeBlanc = "cell_type",
  Abdelfattah = "Assignment",
  Chen = "cellkb",
  Couturier = "cellkb",
  Nomura = "CellType"
)

###############################################################################
# HARMONISE CELL TYPE ANNOTATIONS
###############################################################################

map_to_pooled_celltype <- function(original_celltype, dataset_name) {
  mapping <- list(
    "Ebert" = c(
      "Endothelial cells_2" = "Endothelial",
      "Macrophages_5" = "Myeloid",
      "Pericyte cells_4" = "Pericyte",
      "T cells_1" = "Lymphocyte",
      "Tumor cells_0" = "Malignant",
      "Tumor/prolif. cells_3" = "Myeloid"
    ),
    "LeBlanc" = c(
      "endothelial" = "Endothelial",
      "fibroblast" = "Pericyte",
      "immune" = "Myeloid",
      "malignant" = "Malignant",
      "neuron" = "Other",
      "oligodendrocyte" = "Oligodendrocyte"
    ),
    "Abdelfattah" = c(
      "BCells" = "Lymphocyte",
      "Endo" = "Endothelial",
      "Glioma" = "Malignant",
      "Myeloid" = "Myeloid",
      "Oligo" = "Oligodendrocyte",
      "Other" = "Other",
      "Pericytes" = "Pericyte",
      "TCells" = "Lymphocyte"
    ),
    "Chen" = c(
      "Tumor" = "Malignant",
      "Monocyte/microglia" = "Myeloid",
      "Oligodendrocyte" = "Oligodendrocyte",
      "Endothelial cell" = "Endothelial",
      "Pericyte" = "Pericyte"
    ),
    "Couturier" = c(
      "Tumor" = "Malignant",
      "Myeloid" = "Myeloid",
      "Endothelial" = "Endothelial",
      "T cell" = "Lymphocyte"
    ),
    "Nomura" = c(
      "Malignant" = "Malignant",
      "TAM" = "Myeloid",
      "Endothel" = "Endothelial",
      "Lymphocyte" = "Lymphocyte",
      "Astrocyte" = "Astrocyte",
      "Pericyte" = "Pericyte",
      "OPC" = "OPC_non_malignant",
      "Oligodendrocyte" = "Oligodendrocyte",
      "Excitatory neuron" = "Neuron",
      "Inhibitory neuron" = "Neuron",
      "Other" = "Other"
    )
  )
  
  if (is.na(original_celltype)) {
    return("Other")
  }
  
  standardized <- mapping[[dataset_name]][as.character(original_celltype)]
  
  return(ifelse(is.na(standardized), "Other", standardized))
}

# Add Pooled_celltype to each dataset
add_pooled_celltype <- function(seurat_obj, original_metadata, dataset_name) {
  seurat_obj@meta.data$Pooled_celltype <- sapply(
    seurat_obj@meta.data[[original_metadata]],
    map_to_pooled_celltype,
    dataset_name
  )
  return(seurat_obj)
}

###############################################################################
# LOAD, FILTER AND SUBSET DATASETS
###############################################################################

for (dataset in names(dataset_filters)) {
  message("Processing: ", dataset)
  
  # Load dataset
  obj <- readRDS(file.path(input_dir, paste0(dataset, ".rds")))
  n_original <- ncol(obj)
  metadata <- obj@meta.data
  filters <- dataset_filters[[dataset]]
  
  # Check required metadata columns
  required_cols <- c(names(filters), celltype_metadata[[dataset]])
  missing_cols <- setdiff(required_cols, colnames(metadata))
  
  if (length(missing_cols)) {
    stop("Missing metadata in ", dataset, ": ",
         paste(missing_cols, collapse = ", "))
  }
  
  # Retain selected patient cohort
  if (length(filters)) {
    keep <- rep(TRUE, nrow(metadata))
    
    for (column in names(filters)) {
      keep <- keep & metadata[[column]] %in% filters[[column]]
    }
    
    obj <- subset(obj, cells = rownames(metadata)[keep])
  }
  
  n_filtered <- ncol(obj)
  
  message("  Cohort filtering: ", n_filtered, " of ", n_original,
          " cells retained (",
          round(100 * n_filtered / n_original, 2), "%)")
  
  # Harmonise cell type annotations
  obj <- add_pooled_celltype(obj, celltype_metadata[[dataset]], dataset)
  
  # Check harmonised annotations
  print(table(obj$Pooled_celltype))
  
  # Retain cohort-filtered object
  assign(paste0("obj_", dataset), obj, envir = .GlobalEnv)
  
  # Subset Myeloid cells
  obj_Myeloid <- subset(obj, subset = Pooled_celltype == "Myeloid")
  
  # Assign Myeloid Seurat object
  object_name <- paste0("obj_", dataset, "_Myeloid")
  assign(object_name, obj_Myeloid, envir = .GlobalEnv)
  
  message(
    "Completed: ", object_name,
    " | Retained ", ncol(obj_Myeloid), " of ", n_filtered, " cells",
    " (", round(100 * ncol(obj_Myeloid) / n_filtered, 2), "%)"
  )
  
  rm(obj, obj_Myeloid, metadata)
  gc()
}

###############################################################################
# Annotate Myeloid sub populations using Nomura et al metaprograms
###############################################################################

# Nomura et al. myeloid metaprograms
Myeloid.tab <- read_csv("Path_to_file/Nomura_macrophage_metaprograms.csv")

# Reformat table ----

Myeloid.genes.lst <- Myeloid.tab %>%
  tidyr::pivot_longer(cols = everything(), names_to = "program", values_to = "gene") %>%
  dplyr::mutate(gene = stringr::str_trim(gene)) %>%
  dplyr::filter(!is.na(gene), gene != "")

# QC
Myeloid.genes.uniq <- unique(Myeloid.genes.lst$gene)
table(Myeloid.genes.lst$program)

# Select object ----

seurat_obj <- obj_Nomura_Myeloid

# Extract expression matrix ----

seurat_obj.df <- GetAssayData(seurat_obj[["RNA"]], layer = "data")

# Keep expressed genes only
genes.aggregate.expr <- Matrix::rowMeans(seurat_obj.df)
seurat_obj.df <- seurat_obj.df[genes.aggregate.expr > 0, , drop = FALSE]

# Score each program ----

programs <- unique(Myeloid.genes.lst$program)

state_scores <- matrix(
  NA_real_,
  nrow = ncol(seurat_obj.df),
  ncol = length(programs),
  dimnames = list(colnames(seurat_obj.df), programs))
for (p in programs) {
  cat(p, "\n")
  genes <- Myeloid.genes.lst %>%
    dplyr::filter(program == p) %>%
    dplyr::pull(gene) %>%
    unique()
  genes <- intersect(genes, rownames(seurat_obj.df))
  if (length(genes) == 0) next
  seurat_obj.state    <- seurat_obj.df[genes, , drop = FALSE]
  seurat_obj.nonstate <- seurat_obj.df[setdiff(rownames(seurat_obj.df), genes), , drop = FALSE]
  if (nrow(seurat_obj.nonstate) == 0) next
  
  # Relative expression for state genes
  mean_exp_state <- Matrix::rowMeans(seurat_obj.state)
  mean_exp_state[mean_exp_state == 0] <- NA_real_
  seurat_obj.state.rel <- sweep(seurat_obj.state, 1, mean_exp_state, "/")
  mean_rel_state <- Matrix::colMeans(seurat_obj.state.rel, na.rm = TRUE)
  
  # Relative expression for non-state genes
  mean_exp_nonstate <- Matrix::rowMeans(seurat_obj.nonstate)
  mean_exp_nonstate[mean_exp_nonstate == 0] <- NA_real_
  seurat_obj.nonstate.rel <- sweep(seurat_obj.nonstate, 1, mean_exp_nonstate, "/")
  mean_rel_nonstate <- Matrix::colMeans(seurat_obj.nonstate.rel, na.rm = TRUE)
  
  state_scores[, p] <- mean_rel_state / mean_rel_nonstate
}

# Hard-call cell state from raw scores ----

cellstate <- apply(state_scores, 1, function(x) {
  if (all(is.na(x))) return("None_Myeloid")
  if (max(x, na.rm = TRUE) > 1) names(which.max(x)) else "None_Myeloid"
})

seurat_obj <- AddMetaData(seurat_obj, metadata = cellstate, col.name = "Nomura_myeloid_metaprograms")

# UCell smoothing workflow ----

state_scores <- state_scores[colnames(seurat_obj), , drop = FALSE]

# Add raw per-signature scores to metadata
score_df <- as.data.frame(state_scores)
seurat_obj <- AddMetaData(seurat_obj, metadata = score_df)

# Smooth the per-signature scores
seurat_obj <- SmoothKNN(seurat_obj, signature.names = colnames(state_scores), reduction = "pca")

FeaturePlot(seurat_obj, features = paste0(colnames(state_scores), "_kNN"))

# Call smoothed cell states from the smoothed columns

knn_cols <- paste0(colnames(state_scores), "_kNN")
knn_mat <- seurat_obj[[]] %>%
  dplyr::select(dplyr::all_of(knn_cols)) %>%
  as.matrix()
max_scores_knn <- apply(knn_mat, 1, function(x) {
  if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)
})
max_idx_knn <- apply(knn_mat, 1, function(x) {
  if (all(is.na(x))) return(NA_integer_)
  which.max(replace(x, is.na(x), -Inf))
})
cutoff_knn <- 1
signature_names <- colnames(state_scores)
state_assignment_knn <- ifelse(
  is.na(max_scores_knn) | max_scores_knn <= cutoff_knn,
  "None_Myeloid",
  signature_names[max_idx_knn]
)

seurat_obj$Nomura_myeloid_metaprograms <- state_assignment_knn

# QC
table(seurat_obj$Nomura_myeloid_metaprograms)

# Update myeloid object
obj_Nomura_Myeloid <- seurat_obj


###############################################################################
# Add Myeloid annotations to original Seurat objects
###############################################################################

# Names of original objects in the environment
full_object_names <- c(
  Ebert       = "obj_Ebert",
  Abdelfattah = "obj_Abdelfattah",
  LeBlanc     = "obj_LeBlanc",
  Chen        = "obj_Chen",
  Nomura      = "obj_Nomura",
  Couturier   = "obj_Couturier"
)

# Matched Myeloid subset objects
Myeloid_objects <- list(
  Ebert       = obj_Ebert_Myeloid,
  Abdelfattah = obj_Abdelfattah_Myeloid,
  LeBlanc     = obj_LeBlanc_Myeloid,
  Chen        = obj_Chen_Myeloid,
  Nomura      = obj_Nomura_Myeloid,
  Couturier   = obj_Couturier_Myeloid
)

transfer_Myeloid_metadata <- function(full_obj, Myeloid_obj, dataset_name = NULL) {
  column_mapping <- c("Nomura_myeloid_metaprograms" = "Nomura_myeloid_metaprograms")
  missing_columns <- setdiff(names(column_mapping), colnames(Myeloid_obj@meta.data))
  if (length(missing_columns) > 0) {
    stop(
      "Missing metadata column(s) in ",
      dataset_name,
      ": ",
      paste(missing_columns, collapse = ", "))}
  full_cells <- colnames(full_obj)
  Myeloid_cells <- colnames(Myeloid_obj)
  unmatched_cells <- setdiff(Myeloid_cells, full_cells)
  if (length(unmatched_cells) > 0) {
    stop(
      length(unmatched_cells),
      " Myeloid cells were not found in the full object for ",
      dataset_name)}
  for (source_column in names(column_mapping)) {
    target_column <- column_mapping[[source_column]]
    transferred_values <- rep("Non_Myeloid", length(full_cells))
    names(transferred_values) <- full_cells
    transferred_values[Myeloid_cells] <- as.character(
      Myeloid_obj@meta.data[Myeloid_cells, source_column])
    full_obj[[target_column]] <- transferred_values[colnames(full_obj)]}
  full_obj
}

purrr::iwalk(
  full_object_names,
  function(full_object_name, dataset_name) {
    message("Updating: ", full_object_name)
    full_obj <- get(full_object_name, envir = .GlobalEnv)
    updated_obj <- transfer_Myeloid_metadata(
      full_obj = full_obj,
      Myeloid_obj = Myeloid_objects[[dataset_name]],
      dataset_name = dataset_name)
    assign(full_object_name, updated_obj, envir = .GlobalEnv)})

# QC
table(obj_Nomura$Nomura_myeloid_metaprograms, useNA = "ifany")


###############################################################################
# Combine malignant and Myeloid cell-state annotations
###############################################################################

# Add combined cell-state metadata ----

for (object_name in full_object_names) {
  message("Updating: ", object_name)
  seurat_obj <- get(object_name, envir = .GlobalEnv)
  
  # Check required metadata
  required_columns <- c(
    "Pooled_celltype",
    "Neftel_cellstate",
    "Nomura_myeloid_metaprograms"
  )
  
  missing_columns <- setdiff(required_columns, colnames(seurat_obj@meta.data))
  if (length(missing_columns) > 0) {
    stop("Missing metadata in ", object_name, ": ",
         paste(missing_columns, collapse = ", "))
  }
  
  # Combine broad cell types and cell-state annotations
  seurat_obj$cellstate_all_2026 <- dplyr::case_when(
    seurat_obj$Pooled_celltype == "Malignant" ~
      as.character(seurat_obj$Neftel_cellstate),
    
    seurat_obj$Pooled_celltype == "Myeloid" ~
      as.character(seurat_obj$Nomura_myeloid_metaprograms),
    
    TRUE ~ as.character(seurat_obj$Pooled_celltype)
  )
  
  # Update original Seurat object
  assign(object_name, seurat_obj, envir = .GlobalEnv)
  
  # QC
  print(table(seurat_obj$cellstate_all_2026, useNA = "ifany"))
}

# QC
table(obj_Nomura$cellstate_all_2026, useNA = "ifany")


###############################################################################
# Co-abundance analysis: Malignant and Myeloid cell states
###############################################################################

# Original, un-subsetted Seurat objects
original_objects <- list(
  Ebert       = obj_Ebert,
  Abdelfattah = obj_Abdelfattah,
  LeBlanc     = obj_LeBlanc,
  Chen        = obj_Chen,
  Nomura      = obj_Nomura,
  Couturier   = obj_Couturier
)

# Required metadata columns
required_metadata <- c(
  "Patient_ID",
  "Pooled_celltype",
  "Neftel_cellstate",
  "Nomura_myeloid_metaprograms"
)

# Check required metadata
metadata_check <- purrr::imap_dfr(
  original_objects,
  function(obj, dataset_name) {
    tibble(
      Dataset = dataset_name,
      Metadata = required_metadata,
      Present = required_metadata %in% colnames(obj@meta.data)
    )
  }
)

missing_metadata <- metadata_check %>%
  dplyr::filter(!Present)
if (nrow(missing_metadata) > 0) {
  print(missing_metadata)
  stop("One or more required metadata columns are missing.")
}

# Combine metadata from original Seurat objects ----

combined_metadata <- purrr::imap_dfr(
  original_objects,
  function(obj, dataset_name) {
    obj@meta.data %>%
      dplyr::transmute(
        Dataset = dataset_name,
        Patient_ID = as.character(Patient_ID),
        Pooled_celltype = as.character(Pooled_celltype),
        Neftel_cellstate = as.character(Neftel_cellstate),
        Nomura_myeloid_metaprograms = as.character(Nomura_myeloid_metaprograms)
      )
  }
) %>%
  dplyr::filter(!is.na(Patient_ID), Patient_ID != "")

# Extract Myeloid cells ----

combined_myeloid_metadata <- combined_metadata %>%
  dplyr::filter(
    Pooled_celltype == "Myeloid",
    !is.na(Nomura_myeloid_metaprograms),
    Nomura_myeloid_metaprograms != "",
    Nomura_myeloid_metaprograms != "None"
  )

# Extract malignant cells ----

combined_malignant_metadata <- combined_metadata %>%
  dplyr::filter(
    Pooled_celltype == "Malignant",
    !is.na(Neftel_cellstate),
    Neftel_cellstate != "",
    Neftel_cellstate != "None"
  )

# Count annotated cells per patient for both cell types ----

myeloid_patient_totals <- combined_myeloid_metadata %>%
  dplyr::count(Dataset, Patient_ID, name = "Total_annotated_myeloid_cells")

malignant_patient_totals <- combined_malignant_metadata %>%
  dplyr::count(Dataset, Patient_ID, name = "Total_annotated_malignant_cells")

# Retain patients with at least 30 cells per cell type compartment ----

patient_cell_totals <- dplyr::full_join(
  myeloid_patient_totals,
  malignant_patient_totals,
  by = c("Dataset", "Patient_ID")
) %>%
  dplyr::mutate(
    Total_annotated_myeloid_cells =
      tidyr::replace_na(Total_annotated_myeloid_cells, 0L),
    
    Total_annotated_malignant_cells =
      tidyr::replace_na(Total_annotated_malignant_cells, 0L),
    
    Retain_patient =
      Total_annotated_myeloid_cells >= 30 &
      Total_annotated_malignant_cells >= 30
  ) %>%
  dplyr::arrange(Dataset, Patient_ID)

print(patient_cell_totals)

# Patients retained in both analyses
patients_retained <- patient_cell_totals %>%
  dplyr::filter(Retain_patient) %>%
  dplyr::select(
    Dataset,
    Patient_ID,
    Total_annotated_myeloid_cells,
    Total_annotated_malignant_cells
  )

print(patients_retained)

# Patients excluded by the cell-count threshold
patients_removed <- patient_cell_totals %>%
  dplyr::filter(!Retain_patient) %>%
  dplyr::mutate(
    Removal_reason = dplyr::case_when(
      Total_annotated_myeloid_cells < 30 &
        Total_annotated_malignant_cells < 30 ~
        "Both myeloid and malignant counts <30",
      
      Total_annotated_myeloid_cells < 30 ~
        "Myeloid count <30",
      
      Total_annotated_malignant_cells < 30 ~
        "Malignant count <30"
    )
  )

print(patients_removed)

# Filter both cell types using the retained patients ----

combined_myeloid_metadata_filtered <- combined_myeloid_metadata %>%
  dplyr::semi_join(patients_retained, by = c("Dataset", "Patient_ID"))

combined_malignant_metadata_filtered <- combined_malignant_metadata %>%
  dplyr::semi_join(patients_retained, by = c("Dataset", "Patient_ID"))

# Quantify Myeloid cell-state populations ----

myeloid_counts_long <- combined_myeloid_metadata_filtered %>%
  dplyr::count(Dataset, Patient_ID, Nomura_myeloid_metaprograms, name = "Cell_number") %>%
  dplyr::group_by(Dataset, Patient_ID) %>%
  dplyr::mutate(
    Total_cells_per_patient = sum(Cell_number),
    Proportion = Cell_number / Total_cells_per_patient,
    Percentage = 100 * Proportion
  ) %>%
  dplyr::ungroup() %>%
  dplyr::arrange(Dataset, Patient_ID, dplyr::desc(Cell_number))

print(myeloid_counts_long)

# Quantify malignant cell-state populations ----

malignant_counts_long <- combined_malignant_metadata_filtered %>%
  dplyr::count(Dataset, Patient_ID, Neftel_cellstate, name = "Cell_number") %>%
  dplyr::group_by(Dataset, Patient_ID) %>%
  dplyr::mutate(
    Total_cells_per_patient = sum(Cell_number),
    Proportion = Cell_number / Total_cells_per_patient,
    Percentage = 100 * Proportion
  ) %>%
  dplyr::ungroup() %>%
  dplyr::arrange(Dataset, Patient_ID, dplyr::desc(Cell_number))

print(malignant_counts_long)

# Format matrices ----

# Myeloid raw counts
myeloid_counts_wide <- myeloid_counts_long %>%
  dplyr::select(Dataset, Patient_ID, Nomura_myeloid_metaprograms, Cell_number) %>%
  tidyr::pivot_wider(
    names_from = Nomura_myeloid_metaprograms,
    values_from = Cell_number,
    values_fill = 0
  )

# Myeloid percentages
myeloid_percentages_wide <- myeloid_counts_long %>%
  dplyr::select(Dataset, Patient_ID, Nomura_myeloid_metaprograms, Percentage) %>%
  tidyr::pivot_wider(
    names_from = Nomura_myeloid_metaprograms,
    values_from = Percentage,
    values_fill = 0
  )

# Malignant raw counts
malignant_counts_wide <- malignant_counts_long %>%
  dplyr::select(Dataset, Patient_ID, Neftel_cellstate, Cell_number) %>%
  tidyr::pivot_wider(names_from = Neftel_cellstate, values_from = Cell_number, values_fill = 0)

# Malignant percentages
malignant_percentages_wide <- malignant_counts_long %>%
  dplyr::select(Dataset, Patient_ID, Neftel_cellstate, Percentage) %>%
  tidyr::pivot_wider(names_from = Neftel_cellstate, values_from = Percentage, values_fill = 0)

# Convert malignant percentages to wide format ----

malignant_wide <- malignant_counts_long %>%
  dplyr::select(Dataset, Patient_ID, Neftel_cellstate, Percentage) %>%
  tidyr::pivot_wider(
    names_from = Neftel_cellstate,
    values_from = Percentage,
    values_fill = 0,
    names_prefix = "Malignant_"
  )

# Convert Myeloid percentages to wide format ----

myeloid_wide <- myeloid_counts_long %>%
  dplyr::select(Dataset, Patient_ID, Nomura_myeloid_metaprograms, Percentage) %>%
  tidyr::pivot_wider(
    names_from = Nomura_myeloid_metaprograms,
    values_from = Percentage,
    values_fill = 0,
    names_prefix = "Myeloid_"
  )

# Merge malignant and Myeloid data by patient ----

combined_cellstate_percentages <- dplyr::inner_join(
  malignant_wide,
  myeloid_wide,
  by = c("Dataset", "Patient_ID")
)

# Check the number of patients included
n_patients <- nrow(combined_cellstate_percentages)

message("Number of patients included in the correlation analysis: ", n_patients)

# Identify malignant and Myeloid state columns ----

malignant_states <- grep("^Malignant_", colnames(combined_cellstate_percentages), value = TRUE)

myeloid_states <- grep("^Myeloid_", colnames(combined_cellstate_percentages), value = TRUE)

# Correlation function ----

safe_cor_test <- function(x, y, method) {
  
  # Retain complete observations
  complete_rows <- stats::complete.cases(x, y)
  
  x_complete <- x[complete_rows]
  y_complete <- y[complete_rows]
  
  n_complete <- length(x_complete)
  
  # Correlation cannot be calculated with fewer than 3 patients
  if (n_complete < 3) {
    return(tibble::tibble(Correlation = NA_real_, P_value = NA_real_, N_patients = n_complete))
  }
  
  # Correlation is undefined if either variable has no variation
  if (stats::sd(x_complete) == 0 || stats::sd(y_complete) == 0) {
    return(tibble::tibble(Correlation = NA_real_, P_value = NA_real_, N_patients = n_complete))
  }
  
  test_result <- suppressWarnings(
    stats::cor.test(x_complete, y_complete, method = method, exact = FALSE)
  )
  
  tibble::tibble(
    Correlation = unname(test_result$estimate),
    P_value = test_result$p.value,
    N_patients = n_complete
  )
}

# Spearman correlations ----

correlations_both <- tidyr::crossing(
  Malignant = malignant_states,
  Myeloid = myeloid_states,
  Method = "spearman"
) %>%
  dplyr::mutate(
    Results = purrr::pmap(
      list(Malignant, Myeloid, Method),
      function(Malignant, Myeloid, Method) {
        safe_cor_test(
          x = combined_cellstate_percentages[[Malignant]],
          y = combined_cellstate_percentages[[Myeloid]],
          method = Method
        )
      }
    )
  ) %>%
  tidyr::unnest(Results) %>%
  dplyr::mutate(
    Malignant = sub("^Malignant_", "", Malignant),
    Myeloid = sub("^Myeloid_", "", Myeloid),
    Method = dplyr::recode(Method, spearman = "Spearman")
  ) %>%
  dplyr::arrange(Method, P_value, dplyr::desc(abs(Correlation)))

print(correlations_both)

# Significant correlations ----

significant_correlations <- correlations_both %>%
  dplyr::filter(!is.na(P_value), P_value < 0.05)

print(significant_correlations)

# Plot correlation coefficients ----

# Add significance labels based on raw p-values
correlations_both <- correlations_both %>%
  dplyr::mutate(
    Significance = dplyr::case_when(
      is.na(P_value)  ~ "",
      P_value < 0.001 ~ "***",
      P_value < 0.01  ~ "**",
      P_value < 0.05  ~ "*",
      TRUE            ~ ""
    )
  )

malignant_order <- c("NPC2", "NPC1", "OPC", "AC", "MES1", "MES2")

myeloid_order <- c(
  "Macrophage_MP_5",
  "Macrophage_MP_15",
  "Macrophage_MP_9",
  "Macrophage_MP_6",
  "Macrophage_MP_3",
  "Macrophage_MP_14",
  "Macrophage_MP_11",
  "Macrophage_MP_13",
  "Macrophage_MP_2",
  "Macrophage_MP_7",
  "Macrophage_MP_16",
  "Macrophage_MP_4",
  "Macrophage_MP_1",
  "Macrophage_MP_10",
  "Macrophage_MP_12",
  "Macrophage_MP_8",
  "None_Myeloid"
)

correlations_both <- correlations_both %>%
  dplyr::mutate(
    Malignant = factor(Malignant, levels = malignant_order),
    Myeloid = factor(Myeloid, levels = myeloid_order)
  )

# Correlation plot with raw p-value significance labels
correlation_plot <- ggplot(
  correlations_both %>%
    dplyr::filter(!is.na(Correlation)),
  aes(x = Myeloid, y = Malignant, size = abs(Correlation), fill = Correlation)
) +
  geom_point(shape = 21, colour = "black", stroke = 0.3) +
  geom_text(
    aes(label = Significance),
    size = 4,
    colour = "black",
    fontface = "bold",
    show.legend = FALSE
  ) +
  scale_x_discrete(limits = myeloid_order) +
  scale_y_discrete(limits = rev(malignant_order)) +
  scale_size_continuous(name = "|Correlation|", range = c(3, 12), limits = c(0, 1)) +
  scale_fill_gradient2(
    name = "Correlation",
    low = "blue",
    mid = "white",
    high = "red",
    midpoint = 0,
    limits = c(-1, 1)
  ) +
  coord_fixed() +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 60, hjust = 1, vjust = 1),
    axis.title = element_blank(),
    strip.background = element_blank(),
    strip.text = element_text(face = "bold")
  )

print(correlation_plot)

# Save as SVG
ggsave(
  filename = "Path_to_file/cellstate_correlation_Malignant_Myeloid_MP_pvalue_spearman.svg",
  plot = correlation_plot,
  device = svglite,
  width = 12, height = 6, units = "in"
)

###############################################################################
# Metabolic and transporter gene expression across Myeloid cell states
###############################################################################

# Analysis settings ----

# Options: "metabolism" or "transporters"
analysis_type <- "metabolism"

stopifnot(analysis_type %in% c("metabolism", "transporters"))

state_column <- "Nomura_myeloid_metaprograms"
expression_assay <- "RNA"
expression_layer <- "data"

minimum_cells_per_state <- 10
zscore_threshold <- 0.5
minimum_supporting_datasets <- 4

excluded_states <- c("None_Myeloid")

# Load genes of interest ----

if (analysis_type == "metabolism") {
  KEGG_metabolism_genes_all <- read_csv(
    file.path(gene_list_dir, "KEGG metabolism genes all.csv"))
  
  genes_of_interest <- KEGG_metabolism_genes_all[["KEGG metabolism gene list"]]
  
  output_prefix <- "metabolism"
}

if (analysis_type == "transporters") {
  Plasma_membrane_transporters_2026 <- read_csv(
    file.path(gene_list_dir, "Plasma_membrane_transporters_2026.csv"))
  
  genes_of_interest <- Plasma_membrane_transporters_2026[["Gene"]]
  
  output_prefix <- "transporter"
}

# Select Myeloid Seurat objects ----

myeloid_objects <- list(
  Ebert       = obj_Ebert_Myeloid,
  Abdelfattah = obj_Abdelfattah_Myeloid,
  LeBlanc     = obj_LeBlanc_Myeloid,
  Chen        = obj_Chen_Myeloid,
  Nomura      = obj_Nomura_Myeloid,
  Couturier   = obj_Couturier_Myeloid
)

# Define Myeloid state and dataset order ----

desired_state_order <- c(
  "Macrophage_MP_9",
  "Macrophage_MP_11",
  "Macrophage_MP_5",
  "Macrophage_MP_13",
  "Macrophage_MP_2",
  "Macrophage_MP_7",
  "Macrophage_MP_15",
  "Macrophage_MP_14",
  "Macrophage_MP_6",
  "Macrophage_MP_4",
  "Macrophage_MP_8",
  "Macrophage_MP_12",
  "Macrophage_MP_3",
  "Macrophage_MP_1",
  "Macrophage_MP_16",
  "Macrophage_MP_10"
)

desired_dataset_order <- c(
  "Ebert", "LeBlanc", "Abdelfattah", "Chen", "Couturier", "Nomura"
)

# Standardise state names ----

standardise_state_name <- function(x) {
  x <- as.character(x)
  x <- gsub("[-\\. ]+", "_", x)
  x <- gsub("_+", "_", x)
  x <- gsub("^_|_$", "", x)
  x
}

excluded_states <- standardise_state_name(excluded_states)

# Calculate state-level z-scores per dataset ----

calculate_dataset_state_zscores <- function(
    seurat_object,
    dataset_name,
    genes,
    state_column = "Nomura_myeloid_metaprograms",
    assay = "RNA",
    layer = "data",
    minimum_cells_per_state = 10,
    excluded_states = "None_Myeloid") {
  
  message("Processing dataset: ", dataset_name)
  
  # Check assay
  if (!assay %in% Assays(seurat_object)) {
    warning("Assay '", assay, "' is absent from dataset: ", dataset_name)
    return(NULL)
  }
  
  # Check metadata column
  if (!state_column %in% colnames(seurat_object@meta.data)) {
    warning(dataset_name, " does not contain metadata column: ", state_column)
    return(NULL)
  }
  
  DefaultAssay(seurat_object) <- assay
  
  # Check expression layer
  available_layers <- Layers(seurat_object[[assay]])
  
  if (!layer %in% available_layers) {
    warning("Layer '", layer, "' is absent from the ", assay,
            " assay in dataset: ", dataset_name,
            ". Available layers: ", paste(available_layers, collapse = ", "))
    return(NULL)
  }
  
  # Standardise state labels
  seurat_object@meta.data[[state_column]] <-
    standardise_state_name(seurat_object@meta.data[[state_column]])
  
  excluded_states <- standardise_state_name(excluded_states)
  state_values <- as.character(seurat_object@meta.data[[state_column]])
  
  # Exclude None_Myeloid before averaging and z-scoring
  valid_cells <- rownames(seurat_object@meta.data)[
    !is.na(state_values) &
      trimws(state_values) != "" &
      !state_values %in% excluded_states
  ]
  
  if (length(valid_cells) == 0) {
    warning("No valid cells remained after exclusions in ", dataset_name)
    return(NULL)
  }
  
  seurat_object <- subset(seurat_object, cells = valid_cells)
  
  # Count cells per remaining state
  state_counts <- table(as.character(seurat_object@meta.data[[state_column]]))
  retained_states <- names(state_counts[state_counts >= minimum_cells_per_state])
  
  if (length(retained_states) < 2) {
    warning(dataset_name, " has fewer than two non-excluded states with at least ",
            minimum_cells_per_state, " cells.")
    return(NULL)
  }
  
  # Retain states with sufficient cells
  cells_to_keep <- rownames(seurat_object@meta.data)[
    as.character(seurat_object@meta.data[[state_column]]) %in% retained_states
  ]
  
  seurat_object <- subset(seurat_object, cells = cells_to_keep)
  
  # Extract expression matrix
  expression_matrix <- GetAssayData(
    object = seurat_object, assay = assay, layer = layer)
  
  genes_present <- intersect(genes, rownames(expression_matrix))
  
  if (length(genes_present) == 0) {
    warning("None of the requested genes were found in ", dataset_name)
    return(NULL)
  }
  
  # Calculate mean log-normalised expression per state
  state_annotations <- as.character(
    seurat_object@meta.data[colnames(expression_matrix), state_column])
  
  state_indices <- split(
    seq_len(ncol(expression_matrix)), state_annotations)
  
  average_expression <- vapply(
    state_indices,
    function(indices) {
      Matrix::rowMeans(
        expression_matrix[genes_present, indices, drop = FALSE],
        na.rm = TRUE)
    },
    numeric(length(genes_present))
  )
  
  rownames(average_expression) <- genes_present
  
  # Ensure excluded states are absent
  if (any(colnames(average_expression) %in% excluded_states)) {
    stop("Excluded state was retained in AverageExpression for ", dataset_name)
  }
  
  # Z-score each gene across the remaining cell states
  state_zscores <- t(apply(average_expression, 1, function(x) {
    gene_sd <- sd(x, na.rm = TRUE)
    if (all(is.na(x)) || is.na(gene_sd) || gene_sd == 0) {
      return(rep(NA_real_, length(x)))
    }
    as.numeric(scale(x))
  }))
  
  rownames(state_zscores) <- rownames(average_expression)
  colnames(state_zscores) <- colnames(average_expression)
  
  # Convert z-scores to long format
  zscore_long <- as.data.frame(state_zscores, check.names = FALSE) %>%
    tibble::rownames_to_column("gene") %>%
    tidyr::pivot_longer(
      cols = -gene, names_to = "cell_state", values_to = "zscore") %>%
    dplyr::mutate(dataset = dataset_name)
  
  # Convert average expression to long format
  average_long <- as.data.frame(average_expression, check.names = FALSE) %>%
    tibble::rownames_to_column("gene") %>%
    tidyr::pivot_longer(
      cols = -gene, names_to = "cell_state", values_to = "average_expression")
  
  output <- zscore_long %>%
    dplyr::left_join(average_long, by = c("gene", "cell_state")) %>%
    dplyr::select(dataset, cell_state, gene, average_expression, zscore)
  
  return(output)
}

# Calculate z-scores independently across all datasets ----

zscore_results_by_dataset <- purrr::imap_dfr(
  myeloid_objects,
  ~ calculate_dataset_state_zscores(
    seurat_object = .x,
    dataset_name = .y,
    genes = genes_of_interest,
    state_column = state_column,
    assay = expression_assay,
    layer = expression_layer,
    minimum_cells_per_state = minimum_cells_per_state,
    excluded_states = excluded_states
  )
)

# Identify elevated genes within each dataset and state ----

high_genes_per_dataset <- zscore_results_by_dataset %>%
  dplyr::filter(is.finite(zscore), zscore > zscore_threshold) %>%
  dplyr::arrange(dataset, cell_state, desc(zscore))

high_genes_list_by_dataset <- high_genes_per_dataset %>%
  dplyr::group_by(dataset, cell_state) %>%
  dplyr::summarise(genes = list(gene), .groups = "drop")

# Count dataset support for each gene and state ----

dataset_support <- zscore_results_by_dataset %>%
  dplyr::mutate(is_high = is.finite(zscore) & zscore > zscore_threshold) %>%
  dplyr::group_by(cell_state, gene) %>%
  dplyr::summarise(
    datasets_tested = dplyr::n_distinct(dataset[is.finite(zscore)]),
    datasets_high = dplyr::n_distinct(dataset[is_high]),
    proportion_datasets_high = dplyr::if_else(
      datasets_tested > 0, datasets_high / datasets_tested, NA_real_),
    mean_zscore = mean(zscore, na.rm = TRUE),
    median_zscore = median(zscore, na.rm = TRUE),
    supporting_datasets = paste(sort(unique(dataset[is_high])), collapse = ", "),
    .groups = "drop"
  ) %>%
  dplyr::filter(datasets_tested > 0, is.finite(mean_zscore)) %>%
  dplyr::arrange(cell_state, desc(datasets_high), desc(mean_zscore))

# Identify consistently elevated genes ----

consistent_high_genes <- dataset_support %>%
  dplyr::filter(datasets_high >= minimum_supporting_datasets) %>%
  dplyr::arrange(cell_state, desc(datasets_high), desc(mean_zscore))

consistent_high_genes_by_state <- consistent_high_genes %>%
  dplyr::group_by(cell_state) %>%
  dplyr::summarise(genes = list(gene), .groups = "drop") %>%
  tibble::deframe()

print(consistent_high_genes_by_state)

# Prepare heatmap data ----

genes_for_heatmap <- unique(as.character(consistent_high_genes$gene))

zscore_results_clean <- zscore_results_by_dataset %>%
  dplyr::mutate(
    gene = as.character(gene),
    cell_state = standardise_state_name(cell_state),
    dataset = as.character(dataset),
    zscore = as.numeric(zscore)
  ) %>%
  dplyr::filter(cell_state != "None_Myeloid")

heatmap_plot_data <- zscore_results_clean %>%
  dplyr::filter(
    gene %in% genes_for_heatmap,
    cell_state %in% desired_state_order,
    dataset %in% desired_dataset_order,
    is.finite(zscore)
  ) %>%
  dplyr::group_by(gene, cell_state, dataset) %>%
  dplyr::summarise(zscore = mean(zscore, na.rm = TRUE), .groups = "drop")

if (nrow(heatmap_plot_data) == 0) {
  stop("No rows remained for heatmap matrix export.")
}

# Retain genes with usable z-scores ----

usable_genes <- heatmap_plot_data %>%
  dplyr::group_by(gene) %>%
  dplyr::summarise(number_of_values = sum(is.finite(zscore)), .groups = "drop") %>%
  dplyr::filter(number_of_values > 0) %>%
  dplyr::pull(gene)

heatmap_plot_data <- heatmap_plot_data %>%
  dplyr::filter(gene %in% usable_genes)

# Add missing combinations as NA ----

heatmap_plot_data <- heatmap_plot_data %>%
  tidyr::complete(
    gene = usable_genes,
    cell_state = desired_state_order,
    dataset = desired_dataset_order,
    fill = list(zscore = NA_real_)
  )

# Create ordered state-dataset factor ----

desired_state_dataset_order <- unlist(
  lapply(desired_state_order, function(state) {
    paste(state, desired_dataset_order, sep = "__")
  }),
  use.names = FALSE
)

heatmap_plot_data <- heatmap_plot_data %>%
  dplyr::mutate(
    cell_state = factor(cell_state, levels = desired_state_order),
    dataset = factor(dataset, levels = desired_dataset_order),
    state_dataset = paste(as.character(cell_state), as.character(dataset), sep = "__"),
    state_dataset = factor(state_dataset, levels = desired_state_dataset_order)
  )

# Order genes by the state where they are most elevated ----

gene_order_table <- heatmap_plot_data %>%
  dplyr::filter(is.finite(zscore)) %>%
  dplyr::group_by(gene) %>%
  dplyr::slice_max(order_by = zscore, n = 1, with_ties = FALSE) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(cell_state = factor(cell_state, levels = desired_state_order)) %>%
  dplyr::arrange(cell_state, desc(zscore), gene)

gene_order <- gene_order_table$gene
gene_order <- c(gene_order, setdiff(usable_genes, gene_order))

heatmap_plot_data <- heatmap_plot_data %>%
  dplyr::mutate(gene = factor(gene, levels = rev(unique(gene_order))))

# Export heatmap matrix ----

output_path <- file.path(
  output_dir, paste0(output_prefix, "_heatmap_matrix_Myeloid.csv"))

# Recover exact heatmap gene order
heatmap_gene_order <- rev(levels(heatmap_plot_data$gene))

heatmap_gene_order <- heatmap_gene_order[
  heatmap_gene_order %in% unique(as.character(heatmap_plot_data$gene))
]

# Prepare heatmap matrix data
heatmap_matrix_data <- heatmap_plot_data %>%
  dplyr::mutate(
    gene = as.character(gene),
    cell_state = as.character(cell_state),
    dataset = as.character(dataset),
    state_dataset = paste(cell_state, dataset, sep = "__")
  ) %>%
  dplyr::group_by(gene, state_dataset) %>%
  dplyr::summarise(
    zscore = if (all(is.na(zscore))) NA_real_ else mean(zscore, na.rm = TRUE),
    .groups = "drop"
  )

# Convert to genes × state-dataset matrix
metabolism_heatmap_matrix <- heatmap_matrix_data %>%
  tidyr::pivot_wider(names_from = state_dataset, values_from = zscore)

missing_columns <- setdiff(
  desired_state_dataset_order, colnames(metabolism_heatmap_matrix))

if (length(missing_columns) > 0) {
  metabolism_heatmap_matrix[missing_columns] <- NA_real_
}

metabolism_heatmap_matrix <- metabolism_heatmap_matrix %>%
  dplyr::select(gene, dplyr::all_of(desired_state_dataset_order)) %>%
  dplyr::mutate(gene = factor(gene, levels = heatmap_gene_order)) %>%
  dplyr::arrange(gene) %>%
  dplyr::mutate(gene = as.character(gene))

# Use single underscores in exported column names
colnames(metabolism_heatmap_matrix) <- gsub(
  "__", "_", colnames(metabolism_heatmap_matrix), fixed = TRUE)

readr::write_csv(metabolism_heatmap_matrix, file = output_path, na = "")

message("Heatmap matrix saved to: ",
        normalizePath(output_path, winslash = "/", mustWork = FALSE))

# Export consistently elevated gene lists ----

# Full list of qualifying genes per Myeloid cell state
full_genes_by_state <- consistent_high_genes %>%
  dplyr::select(
    cell_state, gene, datasets_tested, datasets_high,
    proportion_datasets_high, mean_zscore, median_zscore, supporting_datasets
  ) %>%
  dplyr::arrange(cell_state, desc(datasets_high), desc(mean_zscore), gene)

# Genes qualifying in only one Myeloid cell state
unique_genes_by_state <- consistent_high_genes %>%
  dplyr::group_by(gene) %>%
  dplyr::filter(dplyr::n_distinct(cell_state) == 1) %>%
  dplyr::ungroup() %>%
  dplyr::select(
    cell_state, gene, datasets_tested, datasets_high,
    proportion_datasets_high, mean_zscore, median_zscore, supporting_datasets
  ) %>%
  dplyr::arrange(cell_state, desc(datasets_high), desc(mean_zscore), gene)

# Export full and unique gene lists
readr::write_csv(
  full_genes_by_state,
  file.path(output_dir, paste0(output_prefix, "_genes_by_myeloid_state_full.csv"))
)

readr::write_csv(
  unique_genes_by_state,
  file.path(output_dir, paste0(output_prefix, "_genes_by_myeloid_state_unique.csv"))
)


###############################################################################
# Hypoxia and cell type scores heatmap
###############################################################################

# Load signature gene lists ----

Myeloid_metaprograms_Miller_et_al <- read_csv("Path_to_file/Myeloid_programs_Miller_et_al.csv")
Hypoxia_gene_list <- read_csv("Path_to_file/Hypoxia_gene_list.csv")

# Define gene signatures ----

signatures <- list(
  Hypoxia_score = Hypoxia_gene_list[["HYPOXIA"]]
)

# Miller et al. signatures to score and smooth
miller_programs <- c(
  "Microglia_Miller",
  "Macrophage_Miller",
  "Monocyte_Miller",
  "cDC_Miller",
  "Neutrophil_Miller",
  "Systemic_Inflam_Miller",
  "Microglial_Inflam_Miller",
  "Complement_Immunosup_Miller",
  "Scavenger_Immunosup_Miller"
)

# Reformat Miller signature table ----

myeloid.tab <- Myeloid_metaprograms_Miller_et_al %>%
  dplyr::select(dplyr::all_of(miller_programs))

myeloid.genes.lst <- myeloid.tab %>%
  tidyr::pivot_longer(cols = everything(), names_to = "program", values_to = "gene") %>%
  dplyr::mutate(gene = stringr::str_trim(gene)) %>%
  dplyr::filter(!is.na(gene), gene != "")

# QC
myeloid.genes.uniq <- unique(myeloid.genes.lst$gene)
table(myeloid.genes.lst$program)

# scRNA-seq datasets ----

seurat_list <- list(
  obj_Ebert_Myeloid       = obj_Ebert_Myeloid,
  obj_LeBlanc_Myeloid     = obj_LeBlanc_Myeloid,
  obj_Abdelfattah_Myeloid = obj_Abdelfattah_Myeloid,
  obj_Chen_Myeloid        = obj_Chen_Myeloid,
  obj_Couturier_Myeloid   = obj_Couturier_Myeloid,
  obj_Nomura_Myeloid      = obj_Nomura_Myeloid
)

# Calculate average signature expression per cell ----

add_signature_score <- function(seurat_obj, genes, score_name) {
  genes_present <- genes[genes %in% rownames(seurat_obj)]
  if (length(genes_present) == 0) {
    stop("None of the genes supplied for '", score_name, "' are present in this object.")
  }
  message("Calculating ", score_name, " using ",
          length(genes_present), " of ", length(genes), " genes.")
  gene_mat <- FetchData(seurat_obj, vars = genes_present, layer = "data")
  avg_per_cell <- rowMeans(gene_mat, na.rm = TRUE)
  seurat_obj[[score_name]] <- avg_per_cell
  return(seurat_obj)
}

# Calculate proliferation score ----

add_proliferation_score <- function(seurat_obj) {
  s_genes <- cc.genes.updated.2019$s.genes
  g2m_genes <- cc.genes.updated.2019$g2m.genes
  
  # Keep genes present in the object
  s_genes <- intersect(s_genes, rownames(seurat_obj))
  g2m_genes <- intersect(g2m_genes, rownames(seurat_obj))
  
  # Calculate cell-cycle scores
  seurat_obj <- CellCycleScoring(
    object = seurat_obj,
    s.features = s_genes,
    g2m.features = g2m_genes,
    set.ident = FALSE
  )
  
  seurat_obj$Proliferation_score <- pmax(seurat_obj$S.Score, seurat_obj$G2M.Score)
  return(seurat_obj)
}

# Calculate Miller metaprogram scores ----

add_miller_scores <- function(seurat_obj, myeloid.genes.lst) {
  
  # Extract expression matrix
  seurat_obj.df <- GetAssayData(seurat_obj[["RNA"]], layer = "data")
  
  # Keep expressed genes only
  genes.aggregate.expr <- Matrix::rowMeans(seurat_obj.df)
  seurat_obj.df <- seurat_obj.df[genes.aggregate.expr > 0, , drop = FALSE]
  
  # Score each program
  programs <- unique(myeloid.genes.lst$program)
  
  state_scores <- matrix(
    NA_real_,
    nrow = ncol(seurat_obj.df),
    ncol = length(programs),
    dimnames = list(colnames(seurat_obj.df), programs))
  
  for (p in programs) {
    message("Calculating ", p)
    genes <- myeloid.genes.lst %>%
      dplyr::filter(program == p) %>%
      dplyr::pull(gene) %>%
      unique()
    genes <- intersect(genes, rownames(seurat_obj.df))
    if (length(genes) == 0) next
    
    seurat_obj.state    <- seurat_obj.df[genes, , drop = FALSE]
    seurat_obj.nonstate <- seurat_obj.df[setdiff(rownames(seurat_obj.df), genes), , drop = FALSE]
    if (nrow(seurat_obj.nonstate) == 0) next
    
    # Relative expression for state genes
    mean_exp_state <- Matrix::rowMeans(seurat_obj.state)
    mean_exp_state[mean_exp_state == 0] <- NA_real_
    seurat_obj.state.rel <- sweep(seurat_obj.state, 1, mean_exp_state, "/")
    mean_rel_state <- Matrix::colMeans(seurat_obj.state.rel, na.rm = TRUE)
    
    # Relative expression for non-state genes
    mean_exp_nonstate <- Matrix::rowMeans(seurat_obj.nonstate)
    mean_exp_nonstate[mean_exp_nonstate == 0] <- NA_real_
    seurat_obj.nonstate.rel <- sweep(seurat_obj.nonstate, 1, mean_exp_nonstate, "/")
    mean_rel_nonstate <- Matrix::colMeans(seurat_obj.nonstate.rel, na.rm = TRUE)
    
    state_scores[, p] <- mean_rel_state / mean_rel_nonstate
  }
  
  # Align scores with Seurat object
  state_scores <- state_scores[colnames(seurat_obj), , drop = FALSE]
  
  # Add raw per-signature scores to metadata
  score_df <- as.data.frame(state_scores)
  seurat_obj <- AddMetaData(seurat_obj, metadata = score_df)
  
  # Smooth the per-signature scores
  seurat_obj <- SmoothKNN(
    seurat_obj, signature.names = colnames(state_scores), reduction = "pca")
  
  return(seurat_obj)
}

# Add signature scores to each dataset ----

for (object_name in names(seurat_list)) {
  message("\nProcessing ", object_name, "...")
  seurat_obj <- seurat_list[[object_name]]
  
  # Calculate average signature expression
  for (score_name in names(signatures)) {
    seurat_obj <- add_signature_score(
      seurat_obj = seurat_obj,
      genes = signatures[[score_name]],
      score_name = score_name)
  }
  
  # Calculate proliferation score
  message("Calculating Proliferation_score")
  seurat_obj <- add_proliferation_score(seurat_obj)
  
  # Calculate and smooth Miller metaprogram scores
  message("Calculating Miller metaprogram scores")
  seurat_obj <- add_miller_scores(
    seurat_obj = seurat_obj,
    myeloid.genes.lst = myeloid.genes.lst)
  
  seurat_list[[object_name]] <- seurat_obj
  assign(object_name, seurat_obj, envir = .GlobalEnv)
  message("Completed ", object_name)
}

# Signature score analysis ----

# Signatures displayed using z-scores
zscore_signatures <- c(
  "Hypoxia_score",
  "Proliferation_score"
)

# Signatures displayed using mean kNN-smoothed scores
raw_signatures <- paste0(miller_programs, "_kNN")

signature_columns <- c(zscore_signatures, raw_signatures)

# Check for duplicated signatures
if (anyDuplicated(signature_columns) > 0) {
  stop("One or more signatures are assigned to both raw and z-score groups.")
}

seurat_list <- list(
  Ebert       = obj_Ebert_Myeloid,
  LeBlanc     = obj_LeBlanc_Myeloid,
  Abdelfattah = obj_Abdelfattah_Myeloid,
  Chen        = obj_Chen_Myeloid,
  Couturier   = obj_Couturier_Myeloid,
  Nomura      = obj_Nomura_Myeloid
)

# Check required metadata

required_columns <- c("Nomura_myeloid_metaprograms", signature_columns)

missing_columns <- lapply(
  seurat_list,
  function(x) {
    setdiff(required_columns, colnames(x@meta.data))})

if (any(lengths(missing_columns) > 0)) {
  print(missing_columns[lengths(missing_columns) > 0])
  stop("Seurat object is missing required metadata")
}

# Calculate mean signature scores per metaprogram and dataset ----

signature_summary <- purrr::imap_dfr(
  seurat_list,
  function(seurat_object, dataset_name) {
    seurat_object@meta.data %>%
      dplyr::select(Nomura_myeloid_metaprograms, dplyr::all_of(signature_columns)) %>%
      dplyr::filter(!is.na(Nomura_myeloid_metaprograms)) %>%
      tidyr::pivot_longer(
        cols = dplyr::all_of(signature_columns),
        names_to = "signature",
        values_to = "score"
      ) %>%
      dplyr::group_by(Nomura_myeloid_metaprograms, signature) %>%
      dplyr::summarise(
        mean_score = if (all(is.na(score))) {
          NA_real_
        } else {
          mean(score, na.rm = TRUE)},
        number_of_cells = sum(!is.na(score)),
        .groups = "drop") %>%
      dplyr::mutate(dataset = dataset_name)}
)

# Z-score hypoxia and proliferation across metaprograms within each dataset ----

signature_summary_zscore <- signature_summary %>%
  dplyr::filter(signature %in% zscore_signatures) %>%
  dplyr::group_by(dataset, signature) %>%
  dplyr::mutate(
    z_score = {
      score_sd <- sd(mean_score, na.rm = TRUE)
      
      if (is.na(score_sd) || score_sd == 0) {
        rep(NA_real_, dplyr::n())
      } else {
        as.numeric(scale(mean_score))}}
  ) %>%
  dplyr::ungroup()

# Retain mean kNN-smoothed Miller scores without z-scoring ----

signature_summary_raw <- signature_summary %>%
  dplyr::filter(signature %in% raw_signatures)

# Combine z-score and mean kNN-smoothed data ----

signature_summary_combined <- dplyr::bind_rows(
  signature_summary_zscore,
  signature_summary_raw
)

print(signature_summary_combined)

# Metaprogram and dataset ordering ----

metaprogram_order <- c(
  "Macrophage_MP_9",
  "Macrophage_MP_11",
  "Macrophage_MP_5",
  "Macrophage_MP_13",
  "Macrophage_MP_2",
  "Macrophage_MP_7",
  "Macrophage_MP_15",
  "Macrophage_MP_14",
  "Macrophage_MP_6",
  "Macrophage_MP_4",
  "Macrophage_MP_8",
  "Macrophage_MP_12",
  "Macrophage_MP_3",
  "Macrophage_MP_1",
  "Macrophage_MP_16",
  "Macrophage_MP_10",
  "None_Myeloid"
)

dataset_order <- c("Ebert", "LeBlanc", "Abdelfattah", "Chen", "Couturier", "Nomura")

combined_order <- unlist(
  lapply(metaprogram_order, function(program) {
    paste(program, dataset_order, sep = "_")
  })
)

signature_order <- c(zscore_signatures, raw_signatures)

# Prepare heatmap data ----

heatmap_data <- signature_summary_combined %>%
  dplyr::filter(
    Nomura_myeloid_metaprograms %in% metaprogram_order,
    dataset %in% dataset_order,
    signature %in% signature_columns
  ) %>%
  dplyr::mutate(
    score_type = dplyr::case_when(
      signature %in% zscore_signatures ~ "Z-score",
      signature %in% raw_signatures ~ "Raw mean",
      TRUE ~ NA_character_
    ),
    Nomura_myeloid_metaprograms = factor(
      Nomura_myeloid_metaprograms,
      levels = metaprogram_order
    ),
    dataset = factor(dataset, levels = dataset_order),
    program_dataset = paste(Nomura_myeloid_metaprograms, dataset, sep = "_"),
    program_dataset = factor(program_dataset, levels = combined_order),
    signature = factor(signature, levels = rev(signature_order))
  )

# Separate z-score and raw mean data

heatmap_zscore <- heatmap_data %>%
  dplyr::filter(score_type == "Z-score")

heatmap_raw <- heatmap_data %>%
  dplyr::filter(score_type == "Raw mean")

# Signature score heatmap ----

heatmap_plot <- ggplot(heatmap_data, aes(x = program_dataset, y = signature)) +
  geom_tile(
    data = heatmap_zscore,
    aes(fill = z_score),
    colour = "white",
    linewidth = 0.4
  ) +
  scale_fill_gradient2(
    name = "Z-score",
    low = "blue",
    mid = "white",
    high = "red",
    midpoint = 0,
    na.value = "grey80"
  ) +
  ggnewscale::new_scale_fill() +
  geom_tile(
    data = heatmap_raw,
    aes(fill = mean_score),
    colour = "white",
    linewidth = 0.4
  ) +
  scale_fill_gradient2(
    name = "Mean raw score",
    low = "blue",
    mid = "white",
    high = "red",
    midpoint = 1,
    limits = c(0.5, 2.5),
    oob = scales::squish,
    na.value = "grey80"
  ) +
  labs(x = "Nomura myeloid metaprogram and dataset", y = "Signature") +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    axis.ticks.x = element_blank()
  )

heatmap_plot

# Save as SVG
ggsave(
  filename = "Path_to_file/Myeloid_programs_heatmap.svg",
  plot = heatmap_plot,
  device = svglite,
  width = 15, height = 8, units = "in"
)

# Export heatmap matrix ----

heatmap_export <- heatmap_data %>%
  dplyr::mutate(
    heatmap_value = dplyr::case_when(
      score_type == "Z-score" ~ z_score,
      score_type == "Raw mean" ~ mean_score,
      TRUE ~ NA_real_
    )
  ) %>%
  dplyr::select(signature, program_dataset, heatmap_value) %>%
  dplyr::arrange(signature, program_dataset) %>%
  tidyr::pivot_wider(
    names_from = program_dataset,
    values_from = heatmap_value
  )

print(heatmap_export)

write.csv(
  heatmap_export,
  file = "Path_to_file/Myeloid_programs_heatmap.csv",
  row.names = FALSE
)


###############################################################################
# Individual gene expression across MES1 and Myeloid cell states
###############################################################################

# Analysis settings ----

selected_gene <- "ABCC1"
num_permutations <- 10000

annotation_column <- "cellstate_all_2026"
assay_name <- "RNA"

celltypes_of_interest <- c("MES1", paste0("Macrophage_MP_", 1:16))

# scRNA-seq datasets ----

seurat_list <- list(
  Ebert       = obj_Ebert,
  LeBlanc     = obj_LeBlanc,
  Abdelfattah = obj_Abdelfattah,
  Chen        = obj_Chen,
  Couturier   = obj_Couturier,
  Nomura      = obj_Nomura
)

# Extract gene expression and cell state annotations ----

extract_gene_expression <- function(seurat_obj, dataset_name) {
  
  message("Extracting expression from ", dataset_name)
  
  if (!annotation_column %in% colnames(seurat_obj@meta.data)) {
    stop(annotation_column, " is missing from ", dataset_name)
  }
  
  if (!assay_name %in% Assays(seurat_obj)) {
    stop(assay_name, " assay is missing from ", dataset_name)
  }
  
  assay_data <- GetAssayData(seurat_obj, assay = assay_name, layer = "data")
  
  if (!selected_gene %in% rownames(assay_data)) {
    stop(selected_gene, " is missing from ", dataset_name)
  }
  
  expression_df <- data.frame(
    expression = as.numeric(assay_data[selected_gene, ]),
    Nomura_program = as.character(seurat_obj@meta.data[
      colnames(assay_data), annotation_column])
  ) %>%
    dplyr::filter(
      !is.na(Nomura_program),
      Nomura_program %in% celltypes_of_interest
    )
  
  return(expression_df)
}

expression_data <- purrr::imap(seurat_list, extract_gene_expression)

# Calculate average gene expression per cell state and dataset ----

selected_gene_data <- purrr::imap_dfr(
  expression_data,
  function(expression_df, dataset_name) {
    expression_df %>%
      dplyr::group_by(Nomura_program) %>%
      dplyr::summarise(
        avg_expression = mean(expression, na.rm = TRUE),
        .groups = "drop") %>%
      dplyr::mutate(dataset = dataset_name)}
)

# Z-score expression across MES1 and Myeloid states within each dataset ----

selected_gene_data <- selected_gene_data %>%
  dplyr::group_by(dataset) %>%
  dplyr::mutate(
    z_score = {
      expression_sd <- sd(avg_expression, na.rm = TRUE)
      
      if (is.na(expression_sd) || expression_sd == 0) {
        rep(NA_real_, dplyr::n())
      } else {
        as.numeric(scale(avg_expression))}}
  ) %>%
  dplyr::ungroup() %>%
  dplyr::filter(!is.na(z_score))

# Order cell states by ascending median z-score ----

ascending_program_order <- selected_gene_data %>%
  dplyr::group_by(Nomura_program) %>%
  dplyr::summarise(
    median_z_score = median(z_score, na.rm = TRUE),
    .groups = "drop") %>%
  dplyr::arrange(median_z_score) %>%
  dplyr::pull(Nomura_program)

selected_gene_data <- selected_gene_data %>%
  dplyr::mutate(
    Nomura_program = factor(Nomura_program, levels = ascending_program_order),
    dataset = factor(dataset, levels = names(seurat_list))
  )

print(selected_gene_data)

# Plot gene expression boxplot ----

dataset_colours <- c(
  "Ebert"       = "#fc9907",
  "LeBlanc"     = "#a2ab25",
  "Abdelfattah" = "#7c4f3d",
  "Chen"        = "#ae335a",
  "Couturier"   = "#f94a1b",
  "Nomura"      = "#3b4d9a"
)

# Plot gene expression boxplot ----

selected_gene_boxplot <- ggplot(
  selected_gene_data, aes(x = Nomura_program, y = z_score)
) +
  geom_boxplot(outlier.shape = NA, width = 0.6, fill = "white", colour = "black") +
  geom_jitter(aes(colour = dataset), width = 0.15, height = 0, size = 3, alpha = 0.9) +
  scale_colour_manual(values = dataset_colours) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  labs(
    title = selected_gene,
    x = "MES1 / Myeloid program",
    y = "Expression Z-score",
    colour = "Dataset"
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    plot.title = element_text(hjust = 0.5, face = "bold")
  )

selected_gene_boxplot

# Save as SVG ----

ggsave(
  filename = file.path(output_dir, paste0("TAM_subpop_", selected_gene,
                                          "_expression_boxplot_with_MES1.svg")),
  plot = selected_gene_boxplot,
  device = svglite,
  width = 8, height = 6, units = "in"
)
# Permutation function ----

process_permutations <- function(expression_df, dataset_name) {
  
  message("Processing permutations: ", dataset_name)
  
  # Extract expression values and cell state indices
  expression <- expression_df$expression
  idx_list <- split(seq_along(expression), expression_df$Nomura_program)
  
  # Calculate observed mean expression per cell state
  observed_expression <- vapply(
    idx_list,
    function(indices) mean(expression[indices]),
    numeric(1)
  )
  
  # Initialise permutation results
  permutation_results <- matrix(
    NA_real_,
    nrow = num_permutations,
    ncol = length(idx_list),
    dimnames = list(NULL, names(idx_list)))
  
  # Perform permutations
  set.seed(1)
  
  for (i in seq_len(num_permutations)) {
    
    # Shuffle cells without replacement
    shuffled_indices <- sample(seq_along(expression), replace = FALSE)
    
    # Calculate permuted mean expression using original cell state sizes
    permutation_results[i, ] <- vapply(
      idx_list,
      function(indices) {
        mean(expression[shuffled_indices[indices]])
      },
      numeric(1)
    )
  }
  
  # Calculate proportion of permutations exceeding observed mean expression
  proportion_higher <- vapply(
    names(idx_list),
    function(celltype) {
      mean(permutation_results[, celltype] > observed_expression[celltype])
    },
    numeric(1)
  )
  
  # Format results
  final_results <- data.frame(
    gene = selected_gene,
    Nomura_program = names(proportion_higher),
    proportion_higher = as.numeric(proportion_higher)
  ) %>%
    tidyr::pivot_wider(
      names_from = Nomura_program,
      values_from = proportion_higher
    )
  
  final_results$Seurat_obj_name <- paste0("obj_", dataset_name)
  
  message("Completed ", dataset_name)
  
  return(final_results)
}

# Run permutation analysis across all datasets ----

final_combined_df <- purrr::imap_dfr(
  expression_data,
  process_permutations
)

# Format final permutation results ----

final_combined_df <- final_combined_df %>%
  dplyr::select(
    gene,
    Seurat_obj_name,
    dplyr::any_of(celltypes_of_interest)
  ) %>%
  dplyr::arrange(gene, Seurat_obj_name)

print(final_combined_df)


###############################################################################
# Phagocytosis signature expression across Myeloid cell states
###############################################################################

# Analysis settings ----

pathway_of_interest <- "GOBP_PHAGOCYTOSIS_ENGULFMENT"
num_permutations <- 10000

metadata_column <- "Nomura_myeloid_metaprograms"

# Load signature gene list ----

Phagocytosis <- read_csv(file.path(gene_list_dir, "Phagocytosis.csv"))

if (!pathway_of_interest %in% colnames(Phagocytosis)) {
  stop("Signature not found: ", pathway_of_interest)
}

genes_of_interest <- Phagocytosis[[pathway_of_interest]]
genes_of_interest <- trimws(as.character(genes_of_interest))
genes_of_interest <- unique(
  genes_of_interest[!is.na(genes_of_interest) & genes_of_interest != ""])

# scRNA-seq datasets ----

seurat_list <- list(
  Ebert       = obj_Ebert_Myeloid,
  LeBlanc     = obj_LeBlanc_Myeloid,
  Abdelfattah = obj_Abdelfattah_Myeloid,
  Chen        = obj_Chen_Myeloid,
  Couturier   = obj_Couturier_Myeloid,
  Nomura      = obj_Nomura_Myeloid
)

# Calculate average signature expression per cell ----

extract_signature_expression <- function(seurat_obj, dataset_name) {
  
  message("Processing ", dataset_name)
  
  if (!metadata_column %in% colnames(seurat_obj@meta.data)) {
    stop(metadata_column, " is missing from ", dataset_name)
  }
  
  genes_present <- genes_of_interest[
    genes_of_interest %in% rownames(seurat_obj)]
  
  if (length(genes_present) == 0) {
    warning("No signature genes present in ", dataset_name)
    return(NULL)
  }
  
  message("Using ", length(genes_present), " of ",
          length(genes_of_interest), " signature genes")
  
  gene_mat <- FetchData(seurat_obj, vars = genes_present, layer = "data")
  
  expression_df <- data.frame(
    expression = rowMeans(gene_mat, na.rm = TRUE),
    myeloid_subtype = as.character(
      seurat_obj@meta.data[rownames(gene_mat), metadata_column])
  ) %>%
    dplyr::filter(
      !is.na(myeloid_subtype),
      !myeloid_subtype %in% c("None", "None_Myeloid")
    )
  
  if (nrow(expression_df) == 0) {
    warning("No annotated Myeloid cells in ", dataset_name)
    return(NULL)
  }
  
  return(expression_df)
}

expression_data <- purrr::imap(seurat_list, extract_signature_expression)
expression_data <- purrr::compact(expression_data)

# Calculate mean signature expression per metaprogram and dataset ----

signature_data <- purrr::imap_dfr(
  expression_data,
  function(expression_df, dataset_name) {
    expression_df %>%
      dplyr::group_by(myeloid_subtype) %>%
      dplyr::summarise(
        avg_expression = mean(expression, na.rm = TRUE),
        .groups = "drop") %>%
      dplyr::mutate(dataset = dataset_name)}
)

# Z-score signature expression across metaprograms within each dataset ----

signature_data <- signature_data %>%
  dplyr::group_by(dataset) %>%
  dplyr::mutate(
    z_score = {
      expression_sd <- sd(avg_expression, na.rm = TRUE)
      
      if (is.na(expression_sd) || expression_sd == 0) {
        rep(NA_real_, dplyr::n())
      } else {
        as.numeric(scale(avg_expression))}}
  ) %>%
  dplyr::ungroup() %>%
  dplyr::filter(!is.na(z_score))

# Order metaprograms by ascending mean z-score ----

ascending_program_order <- signature_data %>%
  dplyr::group_by(myeloid_subtype) %>%
  dplyr::summarise(
    mean_z_score = mean(z_score, na.rm = TRUE),
    .groups = "drop") %>%
  dplyr::arrange(mean_z_score) %>%
  dplyr::pull(myeloid_subtype)

signature_data <- signature_data %>%
  dplyr::mutate(
    myeloid_subtype = factor(myeloid_subtype, levels = ascending_program_order),
    dataset = factor(dataset, levels = names(seurat_list))
  )

print(signature_data)

# Define dataset colours ----

dataset_colours <- c(
  "Ebert"       = "#fc9907",
  "LeBlanc"     = "#a2ab25",
  "Abdelfattah" = "#7c4f3d",
  "Chen"        = "#ae335a",
  "Couturier"   = "#f94a1b",
  "Nomura"      = "#3b4d9a"
)

# Plot signature expression boxplot ----

signature_boxplot <- ggplot(
  signature_data, aes(x = myeloid_subtype, y = z_score)
) +
  geom_boxplot(outlier.shape = NA, width = 0.6, fill = "white", colour = "black") +
  geom_jitter(aes(colour = dataset), width = 0.15, height = 0, size = 3, alpha = 0.9) +
  scale_colour_manual(values = dataset_colours) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  labs(
    title = pathway_of_interest,
    x = "Nomura myeloid program",
    y = "Signature expression Z-score",
    colour = "Dataset"
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    plot.title = element_text(hjust = 0.5, face = "bold")
  )

signature_boxplot

# Save as SVG ----

ggsave(
  filename = file.path(output_dir, paste0("TAM_subpop_", pathway_of_interest,
                                          "_expression_boxplot.svg")),
  plot = signature_boxplot,
  device = svglite,
  width = 8, height = 6, units = "in"
)

# Permutation function ----

process_permutations <- function(expression_df, dataset_name) {
  
  message("Processing permutations: ", dataset_name)
  
  # Extract signature scores and cell state indices
  expression <- expression_df$expression
  idx_list <- split(seq_along(expression), expression_df$myeloid_subtype)
  
  # Calculate observed mean signature expression per cell state
  observed_expression <- vapply(
    idx_list,
    function(indices) mean(expression[indices], na.rm = TRUE),
    numeric(1)
  )
  
  # Initialise permutation results
  permutation_results <- matrix(
    NA_real_,
    nrow = num_permutations,
    ncol = length(idx_list),
    dimnames = list(NULL, names(idx_list)))
  
  # Perform permutations
  set.seed(1)
  
  for (i in seq_len(num_permutations)) {
    
    # Shuffle cells without replacement
    shuffled_indices <- sample(seq_along(expression), replace = FALSE)
    
    # Calculate permuted means using original cell state sizes
    permutation_results[i, ] <- vapply(
      idx_list,
      function(indices) {
        mean(expression[shuffled_indices[indices]], na.rm = TRUE)
      },
      numeric(1)
    )
  }
  
  # Calculate proportion of permutations exceeding observed mean
  proportion_higher <- vapply(
    names(idx_list),
    function(celltype) {
      mean(
        permutation_results[, celltype] > observed_expression[celltype],
        na.rm = TRUE)
    },
    numeric(1)
  )
  
  # Format permutation results
  final_results <- data.frame(
    signature = pathway_of_interest,
    myeloid_subtype = names(proportion_higher),
    proportion_higher = as.numeric(proportion_higher)
  ) %>%
    tidyr::pivot_wider(
      names_from = myeloid_subtype,
      values_from = proportion_higher
    )
  
  final_results$Seurat_obj_name <- paste0("obj_", dataset_name, "_Myeloid")
  
  message("Completed ", dataset_name)
  
  return(final_results)
}

# Run permutation analysis across all datasets ----

final_combined_df <- purrr::imap_dfr(
  expression_data,
  process_permutations
)

# Format final permutation results ----

myeloid_subtype_order <- c(
  "Macrophage_MP_9",
  "Macrophage_MP_11",
  "Macrophage_MP_5",
  "Macrophage_MP_13",
  "Macrophage_MP_2",
  "Macrophage_MP_7",
  "Macrophage_MP_15",
  "Macrophage_MP_14",
  "Macrophage_MP_6",
  "Macrophage_MP_4",
  "Macrophage_MP_8",
  "Macrophage_MP_12",
  "Macrophage_MP_3",
  "Macrophage_MP_1",
  "Macrophage_MP_16",
  "Macrophage_MP_10"
)

final_combined_df <- final_combined_df %>%
  dplyr::select(
    signature,
    Seurat_obj_name,
    dplyr::any_of(myeloid_subtype_order)
  ) %>%
  dplyr::arrange(signature, Seurat_obj_name)

print(final_combined_df)

# Export permutation results ----

write.csv(
  final_combined_df,
  file.path(output_dir, paste0(pathway_of_interest,
                               "_Myeloid_permutation_results.csv")),
  row.names = FALSE
)