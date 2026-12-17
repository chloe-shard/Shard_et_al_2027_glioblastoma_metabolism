###############################################################
# Endothelial subpopulation analysis
###############################################################

# Libraries ----
library(Seurat)
library(SeuratObject)
library(dplyr)
library(ggplot2)
library(tidyr)
library(tibble)
library(svglite)
library(reshape2)
library(UCell)
library(readr)
library(purrr)
library(ggplot2)
library(scales)
library(Matrix)
library(scalop)

# specify rds object folder
input_dir <- "Path_to_file"

# specify output folder
output_dir <- "Path_to_file"

###############################################################################
# Load and subset Endothelial cells from scRNAseq objects
###############################################################################

# scRNAseq DATASET FILTERING CRITERIA:
# Retains only primary tumour glioblastoma samples
# Harmonises cell type annotations across the six datasets
# Creates Seurat objects containing only Endothelial cells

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
  
  # Subset Endothelial cells
  obj_Endothelial <- subset(obj, subset = Pooled_celltype == "Endothelial")
  
  # Assign Endothelial Seurat object
  object_name <- paste0("obj_", dataset, "_Endothelial")
  assign(object_name, obj_Endothelial, envir = .GlobalEnv)
  
  message(
    "Completed: ", object_name,
    " | Retained ", ncol(obj_Endothelial), " of ", n_filtered, " cells",
    " (", round(100 * ncol(obj_Endothelial) / n_filtered, 2), "%)"
  )
  
  rm(obj, obj_Endothelial, metadata)
  gc()
}

###############################################################################
# Annotate Endothelial sub populations using Nomura et al metaprograms               
###############################################################################

# Nomura et al. endothelial metaprograms
Endothelial.tab <- read_csv("Path_to_file/Nomura_endothelial_metaprograms.csv")

# Reformat table ----

Endothelial.genes.lst <- Endothelial.tab %>%
  tidyr::pivot_longer(cols = everything(), names_to = "program", values_to = "gene") %>%
  dplyr::mutate(gene = stringr::str_trim(gene)) %>%
  dplyr::filter(!is.na(gene), gene != "")

# QC
Endothelial.genes.uniq <- unique(Endothelial.genes.lst$gene)
table(Endothelial.genes.lst$program)

# Select object ----

seurat_obj <- obj_Ebert_Endothelial

# Extract expression matrix ----

seurat_obj.df <- GetAssayData(seurat_obj[["RNA"]], layer = "data")

# Keep expressed genes only
genes.aggregate.expr <- Matrix::rowMeans(seurat_obj.df)
seurat_obj.df <- seurat_obj.df[genes.aggregate.expr > 0, , drop = FALSE]

# Score each program ----

programs <- unique(Endothelial.genes.lst$program)

state_scores <- matrix(
  NA_real_,
  nrow = ncol(seurat_obj.df),
  ncol = length(programs),
  dimnames = list(colnames(seurat_obj.df), programs))
for (p in programs) {
  cat(p, "\n")
  genes <- Endothelial.genes.lst %>%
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
  if (all(is.na(x))) return("None_Endothelial")
  if (max(x, na.rm = TRUE) > 1) names(which.max(x)) else "None_Endothelial"
})

seurat_obj <- AddMetaData(seurat_obj, metadata = cellstate, col.name = "Nomura_Endothelial_metaprograms")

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
  "None_Endothelial",
  signature_names[max_idx_knn]
)

seurat_obj$Nomura_Endothelial_metaprograms <- state_assignment_knn

# QC
table(seurat_obj$Nomura_Endothelial_metaprograms)

# Update endothelial object
obj_Ebert_Endothelial <- seurat_obj

#### Add annotations to original seurat objects ----

# Names of orginal objects in the environment
full_object_names <- c(
  Ebert       = "obj_Ebert",
  Abdelfattah = "obj_Abdelfattah",
  LeBlanc     = "obj_LeBlanc",
  Chen        = "obj_Chen",
  Nomura      = "obj_Nomura",
  Couturier   = "obj_Couturier"
)

# Matched Endothelial subset objects
Endothelial_objects <- list(
  Ebert       = obj_Ebert_Endothelial,
  Abdelfattah = obj_Abdelfattah_Endothelial,
  LeBlanc     = obj_LeBlanc_Endothelial,
  Chen        = obj_Chen_Endothelial,
  Nomura      = obj_Nomura_Endothelial,
  Couturier   = obj_Couturier_Endothelial
)

transfer_Endothelial_metadata <- function(full_obj, Endothelial_obj, dataset_name = NULL) {
  column_mapping <- c("Nomura_Endothelial_metaprograms" = "Nomura_Endothelial_metaprograms",)
  missing_columns <- setdiff(names(column_mapping), colnames(Endothelial_obj@meta.data))
  if (length(missing_columns) > 0) {
    stop(
      "Missing metadata column(s) in ",
      dataset_name,
      ": ",
      paste(missing_columns, collapse = ", "))}
  full_cells <- colnames(full_obj)
  Endothelial_cells <- colnames(Endothelial_obj)
  unmatched_cells <- setdiff(Endothelial_cells, full_cells)
  if (length(unmatched_cells) > 0) {
    stop(
      length(unmatched_cells),
      " Endothelial cells were not found in the full object for ",
      dataset_name)}
  for (source_column in names(column_mapping)) {
    target_column <- column_mapping[[source_column]]
    transferred_values <- rep("Non_Endothelial", length(full_cells))
    names(transferred_values) <- full_cells
    transferred_values[Endothelial_cells] <- as.character(
      Endothelial_obj@meta.data[Endothelial_cells, source_column])
    full_obj[[target_column]] <- transferred_values[colnames(full_obj)]}
  full_obj
}

purrr::iwalk(
  full_object_names,
  function(full_object_name, dataset_name) {
    message("Updating: ", full_object_name)
    full_obj <- get(full_object_name, envir = .GlobalEnv)
    updated_obj <- transfer_Endothelial_metadata(
      full_obj = full_obj,
      Endothelial_obj = Endothelial_objects[[dataset_name]],
      dataset_name = dataset_name)
    assign(full_object_name, updated_obj, envir = .GlobalEnv)})

table(obj_Nomura$Nomura_Endothelial_metaprograms, useNA = "ifany")

###############################################################################
# Co-abundance analysis                   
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
  "Nomura_Endothelial_metaprograms"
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
        Nomura_Endothelial_metaprograms = as.character(Nomura_Endothelial_metaprograms)
      )
  }
) %>%
  dplyr::filter(!is.na(Patient_ID), Patient_ID != "")

# Extract endothelial cells ----

combined_Endothelial_metadata <- combined_metadata %>%
  dplyr::filter(
    Pooled_celltype == "Endothelial",
    !is.na(Nomura_Endothelial_metaprograms),
    Nomura_Endothelial_metaprograms != "",
    Nomura_Endothelial_metaprograms != "None"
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

Endothelial_patient_totals <- combined_Endothelial_metadata %>%
  dplyr::count(Dataset, Patient_ID, name = "Total_annotated_Endothelial_cells")

malignant_patient_totals <- combined_malignant_metadata %>%
  dplyr::count(Dataset, Patient_ID, name = "Total_annotated_malignant_cells")

# Retain patients with at least 10 cells per cell type compartment ----

patient_cell_totals <- dplyr::full_join(
  Endothelial_patient_totals,
  malignant_patient_totals,
  by = c("Dataset", "Patient_ID")
) %>%
  dplyr::mutate(
    Total_annotated_Endothelial_cells =
      tidyr::replace_na(Total_annotated_Endothelial_cells, 0L),
    
    Total_annotated_malignant_cells =
      tidyr::replace_na(Total_annotated_malignant_cells, 0L),
    
    Retain_patient =
      Total_annotated_Endothelial_cells >= 10 &
      Total_annotated_malignant_cells >= 10
  ) %>%
  dplyr::arrange(Dataset, Patient_ID)

print(patient_cell_totals)

# Patients retained in both analyses
patients_retained <- patient_cell_totals %>%
  dplyr::filter(Retain_patient) %>%
  dplyr::select(
    Dataset,
    Patient_ID,
    Total_annotated_Endothelial_cells,
    Total_annotated_malignant_cells
  )

print(patients_retained)

# Patients excluded by the cell-count threshold
patients_removed <- patient_cell_totals %>%
  dplyr::filter(!Retain_patient) %>%
  dplyr::mutate(
    Removal_reason = dplyr::case_when(
      Total_annotated_Endothelial_cells < 10 &
        Total_annotated_malignant_cells < 10 ~
        "Both Endothelial and malignant counts <10",
      
      Total_annotated_Endothelial_cells < 10 ~
        "Endothelial count <10",
      
      Total_annotated_malignant_cells < 10 ~
        "Malignant count <10"
    )
  )

print(patients_removed)

# Filter both cell types using the retained patients ----

combined_Endothelial_metadata_filtered <- combined_Endothelial_metadata %>%
  dplyr::semi_join(patients_retained, by = c("Dataset", "Patient_ID"))

combined_malignant_metadata_filtered <- combined_malignant_metadata %>%
  dplyr::semi_join(patients_retained, by = c("Dataset", "Patient_ID"))

# Quantify Endothelial cell-state populations ----

Endothelial_counts_long <- combined_Endothelial_metadata_filtered %>%
  dplyr::count(Dataset, Patient_ID, Nomura_Endothelial_metaprograms, name = "Cell_number") %>%
  dplyr::group_by(Dataset, Patient_ID) %>%
  dplyr::mutate(
    Total_cells_per_patient = sum(Cell_number),
    Proportion = Cell_number / Total_cells_per_patient,
    Percentage = 100 * Proportion
  ) %>%
  dplyr::ungroup() %>%
  dplyr::arrange(Dataset, Patient_ID, dplyr::desc(Cell_number))

print(Endothelial_counts_long)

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

# format matrices ----

# Endothelial raw counts
Endothelial_counts_wide <- Endothelial_counts_long %>%
  dplyr::select(Dataset, Patient_ID, Nomura_Endothelial_metaprograms, Cell_number) %>%
  tidyr::pivot_wider(
    names_from = Nomura_Endothelial_metaprograms,
    values_from = Cell_number,
    values_fill = 0
  )

# Endothelial percentages
Endothelial_percentages_wide <- Endothelial_counts_long %>%
  dplyr::select(Dataset, Patient_ID, Nomura_Endothelial_metaprograms, Percentage) %>%
  tidyr::pivot_wider(
    names_from = Nomura_Endothelial_metaprograms,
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

# Convert Endothelial percentages to wide format ----

Endothelial_wide <- Endothelial_counts_long %>%
  dplyr::select(Dataset, Patient_ID, Nomura_Endothelial_metaprograms, Percentage) %>%
  tidyr::pivot_wider(
    names_from = Nomura_Endothelial_metaprograms,
    values_from = Percentage,
    values_fill = 0,
    names_prefix = "Endothelial_"
  )

# Merge malignant and Endothelial data by patient ----

combined_cellstate_percentages <- dplyr::inner_join(
  malignant_wide,
  Endothelial_wide,
  by = c("Dataset", "Patient_ID")
)

# Check the number of patients included
n_patients <- nrow(combined_cellstate_percentages)

message("Number of patients included in the correlation analysis: ", n_patients)

# Identify malignant and Endothelial state columns ----

malignant_states <- grep("^Malignant_", colnames(combined_cellstate_percentages), value = TRUE)

Endothelial_states <- grep("^Endothelial_", colnames(combined_cellstate_percentages), value = TRUE)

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
  Endothelial = Endothelial_states,
  Method = "spearman"
) %>%
  dplyr::mutate(
    Results = purrr::pmap(
      list(Malignant, Endothelial, Method),
      function(Malignant, Endothelial, Method) {
        safe_cor_test(
          x = combined_cellstate_percentages[[Malignant]],
          y = combined_cellstate_percentages[[Endothelial]],
          method = Method
        )
      }
    )
  ) %>%
  tidyr::unnest(Results) %>%
  dplyr::mutate(
    Malignant = sub("^Malignant_", "", Malignant),
    Endothelial = sub("^Endothelial_", "", Endothelial),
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

Endothelial_order <- c(
  "Endothel_MP_1",
  "Endothel_MP_2",
  "Endothel_MP_3",
  "Endothel_MP_4",
  "Endothel_MP_5",
  "Endothel_MP_6",
  "None_Endothelial"
)

correlations_both <- correlations_both %>%
  dplyr::mutate(
    Malignant = factor(Malignant, levels = malignant_order),
    Endothelial = factor(Endothelial, levels = Endothelial_order)
  )

# Correlation plot with raw p-value significance labels
correlation_plot <- ggplot(
  correlations_both %>%
    dplyr::filter(!is.na(Correlation)),
  aes(x = Endothelial, y = Malignant, size = abs(Correlation), fill = Correlation)
) +
  geom_point(shape = 21, colour = "black", stroke = 0.3) +
  geom_text(
    aes(label = Significance),
    size = 4,
    colour = "black",
    fontface = "bold",
    show.legend = FALSE
  ) +
  scale_x_discrete(limits = Endothelial_order) +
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
  filename = "Path_to_file/cellstate_correlation_Malignant_Endothelial_MP_pvalue_spearman.svg",
  plot = correlation_plot,
  device = svglite,
  width = 12, height = 6, units = "in"
)

###############################################################################
# Quantify gene of interest across Endothelial cell states             
###############################################################################

# Genes of interest ----
genes_of_interest <- c(
  "SLC2A1", "SLC6A6", "SLCO1A2", "SLC7A5",
  "SLC39A10", "ABCB1", "SLCO1C1", "TFRC",
  "SLC6A1", "SLC22A8", "SLC30A1", "ABCC4",
  "SLC16A2", "ABCG2", "MFSD2A", "SLC1A1",
  "SLCO2B1", "SLC38A3", "SLC19A3", "SLC16A4",
  "FLVCR2", "SLC36A1", "SLC5A6", "ABCC6",
  "SLC7A11", "SLC52A2", "SLC9A2", "SLC27A1",
  "SLC16A6", "SLC44A5", "SLC6A13", "SLC4A1",
  "SLC7A3"
)

# Specify Seurat objects to analyse
objs <- list(
  obj_Ebert_Endothelial = obj_Ebert_Endothelial,
  obj_LeBlanc_Endothelial = obj_LeBlanc_Endothelial,
  obj_Abdelfattah_Endothelial = obj_Abdelfattah_Endothelial,
  obj_Chen_Endothelial = obj_Chen_Endothelial,
  obj_Couturier_Endothelial = obj_Couturier_Endothelial,
  obj_Nomura_Endothelial = obj_Nomura_Endothelial
)

# Metadata annotation
annotation_column <- "Nomura_Endothelial_metaprograms"

# Assay used for expression analysis
assay_name <- "RNA"

# Number of permutations
num_permutations <- 10000

# Specify gene, program and dataset order ----

custom_gene_order <- genes_of_interest

# None_Endothelial is excluded from this order
custom_program_order <- c(
  "Endothel_MP_1",
  "Endothel_MP_2",
  "Endothel_MP_3",
  "Endothel_MP_4",
  "Endothel_MP_5",
  "Endothel_MP_6"
)

dataset_order <- c("Ebert", "LeBlanc", "Abdelfattah", "Chen", "Couturier", "Nomura")

# Each Nomura program is grouped across all datasets
combined_order <- unlist(
  lapply(
    custom_program_order,
    function(program) {
      paste(program, dataset_order, sep = "_")
    }
  )
)

# Function to calculate average expression, Z-score per dataset ----

process_dataset <- function(
    seurat_obj,
    dataset_name,
    annotation_column = "Nomura_Endothelial_metaprograms",
    assay_name = "RNA"
) {
  
  # Check that the annotation column exists
  
  if (!annotation_column %in% colnames(seurat_obj@meta.data)) {
    stop(paste0(annotation_column, " is missing from dataset: ", dataset_name))
  }
  
  # Check that the assay exists
  
  if (!assay_name %in% Assays(seurat_obj)) {
    stop(paste0("The ", assay_name, " assay is missing from dataset: ", dataset_name))
  }
  
  # Extract normalised gene-expression matrix
  
  assay_data <- GetAssayData(object = seurat_obj, assay = assay_name, layer = "data")
  
  # Retain genes present in this dataset
  
  genes_present <- intersect(genes_of_interest, rownames(assay_data))
  
  if (length(genes_present) == 0) {
    stop(paste0("None of the genes of interest were found in dataset: ", dataset_name))
  }
  
  missing_genes <- setdiff(genes_of_interest, genes_present)
  
  if (length(missing_genes) > 0) {
    message("Genes missing from ", dataset_name, ": ", paste(missing_genes, collapse = ", "))
  }
  
  # Extract Nomura program annotations and align cells
  
  cell_annotations <- seurat_obj@meta.data[colnames(assay_data), annotation_column, drop = TRUE]
  
  # Remove leading and trailing spaces
  cell_annotations <- trimws(as.character(cell_annotations))
  
  # Create cell-by-gene expression dataframe
  
  expression_df <- as.data.frame(t(as.matrix(assay_data[genes_present, , drop = FALSE])))
  
  expression_df$Nomura_program <- cell_annotations
  
  # Remove missing annotations and None_Endothelial
  # before calculating mean expression and Z-scores
  expression_df <- expression_df %>%
    dplyr::filter(!is.na(Nomura_program), Nomura_program != "None_Endothelial")
  
  # Calculate average expression per Nomura program
  
  avg_expression <- expression_df %>%
    dplyr::group_by(Nomura_program) %>%
    dplyr::summarise(
      dplyr::across(dplyr::all_of(genes_present), ~ mean(.x, na.rm = TRUE)),
      .groups = "drop"
    ) %>%
    tidyr::pivot_longer(
      cols = dplyr::all_of(genes_present),
      names_to = "gene",
      values_to = "avg_expression"
    )
  
  # Z-score each gene across Nomura programs within this dataset
  
  avg_expression_long <- avg_expression %>%
    dplyr::group_by(gene) %>%
    dplyr::mutate(
      z_score = {
        
        valid_values <- !is.na(avg_expression)
        
        expression_sd <- sd(avg_expression[valid_values], na.rm = TRUE)
        
        if (sum(valid_values) < 2 || is.na(expression_sd) || expression_sd == 0) {
          
          rep(NA_real_, dplyr::n())
          
        } else {
          
          output <- rep(NA_real_, dplyr::n())
          
          output[valid_values] <- as.numeric(scale(avg_expression[valid_values]))
          
          output
        }
      }
    ) %>%
    dplyr::ungroup()
  
  plot_data <- avg_expression_long %>%
    dplyr::mutate(
      dataset = dataset_name,
      program_dataset = paste(Nomura_program, dataset, sep = "_")
    )
  
  return(plot_data)
}

# Process each endothelial dataset ----

combined_plot_data <- purrr::imap_dfr(
  objs,
  function(obj, obj_name) {
    
    message(sprintf("Processing %s ...", obj_name))
    
    # Extract dataset name
    dataset_name <- sub("^obj_", "", obj_name)
    
    dataset_name <- sub("_Endothelial$", "", dataset_name)
    
    # Calculate average expression,
    # Z-scores
    results <- process_dataset(
      seurat_obj = obj,
      dataset_name = dataset_name,
      annotation_column = annotation_column,
      assay_name = assay_name
    )
    
    message(sprintf("Completed %s", obj_name))
    
    return(results)
  }
)

# Apply plotting order ----

combined_plot_data <- combined_plot_data %>%
  dplyr::filter(Nomura_program %in% custom_program_order, dataset %in% dataset_order) %>%
  dplyr::mutate(
    gene = factor(gene, levels = custom_gene_order),
    Nomura_program = factor(Nomura_program, levels = custom_program_order),
    dataset = factor(dataset, levels = dataset_order),
    program_dataset = factor(program_dataset, levels = rev(combined_order))
  )

# Inspect the final plotting dataframe
print(combined_plot_data)

# Export Z-score heatmap data ----

# Desired column order matches the heatmap
desired_column_order <- combined_order

# Reorganise Z-score data
zscore_export <- combined_plot_data %>%
  
  dplyr::mutate(gene = as.character(gene), program_dataset = as.character(program_dataset)) %>%
  
  dplyr::select(gene, program_dataset, z_score) %>%
  
  # Convert to wide format
  tidyr::pivot_wider(names_from = program_dataset, values_from = z_score) %>%
  
  # Reorder genes
  dplyr::arrange(match(gene, custom_gene_order))

# Retain columns present in the data
heatmap_column_order <- intersect(desired_column_order, colnames(zscore_export))

# Reorder columns
zscore_export <- zscore_export %>%
  dplyr::select(gene, dplyr::all_of(heatmap_column_order))

# Inspect results
print(zscore_export)

# Export Z-score heatmap
write.csv(
  zscore_export,
  file.path(output_dir, "Primary_Combined_datasets_Endothelial_metaprograms_Z_norm_heatmap.csv"),
  row.names = FALSE
)

message("Z-score heatmap exported successfully.")

#### PERMUTATION TESTS ENDOTHELIAL ----

# Function to perform permutation analysis ----

process_endothelial_permutations <- function(
    seurat_obj,
    genes_of_interest,
    dataset_name,
    annotation_column = "Nomura_Endothelial_metaprograms",
    assay_name = "RNA",
    num_permutations = 10000
) {
  
  # Check that the annotation column exists
  
  if (!annotation_column %in% colnames(seurat_obj@meta.data)) {
    stop(paste0(annotation_column, " is missing from dataset: ", dataset_name))
  }
  
  # Check that the assay exists
  
  if (!assay_name %in% Assays(seurat_obj)) {
    stop(paste0("The ", assay_name, " assay is missing from dataset: ", dataset_name))
  }
  
  # Step 1: Extract expression matrix and metadata
  
  expr_matrix <- GetAssayData(seurat_obj, assay = assay_name, layer = "data")
  
  # Align metadata with expression matrix
  metadata <- seurat_obj@meta.data[colnames(expr_matrix), , drop = FALSE]
  
  # Extract endothelial metaprogram annotations
  programs <- trimws(as.character(metadata[[annotation_column]]))
  
  # Step 2: Remove missing and None_Endothelial annotations, matching the heatmap analysis
  
  valid_cells <- which(!is.na(programs) & programs != "None_Endothelial")
  
  if (length(valid_cells) == 0) {
    stop("No eligible endothelial cells found in ", dataset_name)
  }
  
  expr_matrix <- expr_matrix[, valid_cells, drop = FALSE]
  
  programs <- programs[valid_cells]
  
  # Step 3: Retain genes present in the dataset
  
  valid_genes <- intersect(genes_of_interest, rownames(expr_matrix))
  
  missing_genes <- setdiff(genes_of_interest, valid_genes)
  
  if (length(missing_genes) > 0) {
    message("Genes missing from ", dataset_name, ": ", paste(missing_genes, collapse = ", "))
  }
  
  if (length(valid_genes) == 0) {
    stop("No genes of interest found in ", dataset_name)
  }
  
  expr_matrix <- expr_matrix[valid_genes, , drop = FALSE]
  
  # Step 4: Define cell indices for each endothelial metaprogram
  
  idx_list <- split(seq_len(ncol(expr_matrix)), programs, drop = TRUE)
  
  program_names <- names(idx_list)
  
  # Print number of cells per metaprogram
  message("Number of cells per metaprogram in ", dataset_name, ":")
  
  print(lengths(idx_list))
  
  # Step 5: Calculate observed average expression
  
  observed_mean <- matrix(
    NA_real_,
    nrow = length(valid_genes),
    ncol = length(program_names),
    dimnames = list(valid_genes, program_names)
  )
  
  for (program in program_names) {
    
    # Subset cells belonging to this metaprogram
    cell_indices <- idx_list[[program]]
    
    # Calculate observed mean expression
    observed_mean[, program] <- Matrix::rowMeans(expr_matrix[, cell_indices, drop = FALSE])
  }
  
  # Step 6: Initialise permutation counter
  
  higher_counts <- matrix(
    0,
    nrow = length(valid_genes),
    ncol = length(program_names),
    dimnames = list(valid_genes, program_names)
  )
  
  # Step 7: Perform permutations
  
  set.seed(1)
  
  message("Running ", num_permutations, " permutations for ", dataset_name, " ...")
  
  # Initialise progress bar
  pb <- txtProgressBar(min = 0, max = num_permutations, style = 3)
  
  for (i in seq_len(num_permutations)) {
    
    # Shuffle all eligible endothelial cells
    # without replacement
    shuffled_indices <- sample(seq_len(ncol(expr_matrix)), replace = FALSE)
    
    # Iterate through endothelial metaprograms
    for (program in program_names) {
      
      # Preserve the original number of cells
      # in each endothelial metaprogram
      cell_indices <- shuffled_indices[idx_list[[program]]]
      
      # Calculate permuted average expression
      permuted_mean <- Matrix::rowMeans(expr_matrix[, cell_indices, drop = FALSE])
      
      # Count permutations where random expression
      # is strictly higher than observed expression
      higher_counts[, program] <-
        higher_counts[, program] +
        (permuted_mean > observed_mean[, program])
    }
    
    # Update progress bar every 100 permutations
    if (i %% 100 == 0 || i == num_permutations) {
      setTxtProgressBar(pb, i)
    }
  }
  
  close(pb)
  
  # Step 8: Calculate proportion of permutations with higher expression than observed
  
  proportion_higher <- higher_counts /
    num_permutations
  
  # Step 9: Convert results to dataframe
  
  final_results_wide <- as.data.frame(proportion_higher) %>%
    tibble::rownames_to_column(var = "gene")
  
  return(final_results_wide)
}

# Run permutation analysis across all specified endothelial Seurat objects ----

final_combined_df <- purrr::imap_dfr(
  objs,
  function(obj, obj_name) {
    
    message(sprintf("Processing %s ...", obj_name))
    
    # Extract dataset name from Seurat object name
    dataset_name <- sub("^obj_", "", obj_name)
    
    dataset_name <- sub("_Endothelial$", "", dataset_name)
    
    # Run permutation analysis
    results <- process_endothelial_permutations(
      seurat_obj = obj,
      genes_of_interest = genes_of_interest,
      dataset_name = dataset_name,
      annotation_column = annotation_column,
      assay_name = assay_name,
      num_permutations = num_permutations
    )
    
    # Add Seurat object name
    results$Seurat_obj_name <- obj_name
    
    message(sprintf("Completed %s", obj_name))
    
    return(results)
  }
)

# Prepare combined permutation results ----

# Reorder columns
final_combined_df <- final_combined_df %>%
  dplyr::select(gene, Seurat_obj_name, everything()) %>%
  dplyr::arrange(gene, Seurat_obj_name)

# Inspect results
print(final_combined_df)

# Reorganise permutation results to match Z-score heatmap export ----

permutation_export <- final_combined_df %>%
  
  # Standardise dataset names
  dplyr::mutate(dataset = sub("_Endothelial$", "", sub("^obj_", "", Seurat_obj_name))) %>%
  
  # Convert endothelial metaprograms into rows
  tidyr::pivot_longer(
    cols = -c(gene, Seurat_obj_name, dataset),
    names_to = "Nomura_program",
    values_to = "proportion_higher"
  ) %>%
  
  # Retain endothelial metaprograms of interest
  dplyr::filter(Nomura_program %in% custom_program_order) %>%
  
  # Combine metaprogram and dataset names
  dplyr::mutate(program_dataset = paste(Nomura_program, dataset, sep = "_")) %>%
  
  # Convert to wide format
  dplyr::select(gene, program_dataset, proportion_higher) %>%
  
  tidyr::pivot_wider(names_from = program_dataset, values_from = proportion_higher)

# Exactly match Z-score heatmap dimensions and order ----

# Identify missing columns
missing_columns <- setdiff(heatmap_column_order, colnames(permutation_export))

# Add any missing columns as NA
for (column in missing_columns) {
  
  permutation_export[[column]] <- NA_real_
  
}

# Match gene and column order of Z-score heatmap
permutation_export <- data.frame(gene = zscore_export$gene) %>%
  dplyr::left_join(permutation_export, by = "gene") %>%
  dplyr::select(gene, dplyr::all_of(heatmap_column_order))

# Verify that both heatmap exports match ----

stopifnot(
  
  # Verify identical gene order
  identical(zscore_export$gene, permutation_export$gene),
  
  # Verify identical column order
  identical(colnames(zscore_export), colnames(permutation_export)),
  
  # Verify identical dimensions
  identical(dim(zscore_export), dim(permutation_export))
)

message("Z-score and permutation heatmap dimensions and order match.")

# Print dimensions
message(
  "Z-score heatmap dimensions: ",
  nrow(zscore_export),
  " rows x ",
  ncol(zscore_export),
  " columns"
)

message(
  "Permutation heatmap dimensions: ",
  nrow(permutation_export),
  " rows x ",
  ncol(permutation_export),
  " columns"
)

# Export permutation heatmap ----

# Inspect final permutation heatmap dataframe
print(permutation_export)

# Export permutation heatmap
write.csv(
  permutation_export,
  file.path(
    output_dir,
    "Primary_Combined_datasets_Endothelial_metaprograms_Z_norm_pvalues_random_higher_heatmap.csv"
  ),
  row.names = FALSE
)

# Plot individual gene expression across endothelial metaprograms ----

selected_gene <- "MFSD2A"

# Prepare gene-specific data
selected_gene_data <- combined_plot_data %>%
  filter(gene == selected_gene) %>%
  mutate(
    Nomura_program = factor(Nomura_program, levels = custom_program_order),
    dataset = factor(dataset, levels = dataset_order)
  ) %>%
  filter(!is.na(Nomura_program), !is.na(z_score), !is.na(dataset))

# Boxplot with individual dataset points
gene_boxplot <- ggplot(selected_gene_data, aes(x = Nomura_program, y = z_score)) +
  geom_boxplot(width = 0.6, outlier.shape = NA) +
  geom_point(
    aes(colour = dataset),
    position = position_jitter(width = 0.12, height = 0),
    size = 3,
    alpha = 0.9
  ) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.5) +
  scale_colour_manual(values = c(
    "Ebert"       = "#fc9907",
    "LeBlanc"     = "#a2ab25",
    "Abdelfattah" = "#7c4f3d",
    "Chen"        = "#ae335a",
    "Couturier"   = "#f94a1b",
    "Nomura"      = "#3b4d9a"
  )) +
  labs(
    title = paste0(selected_gene, " expression across endothelial states"),
    x = "Endothelial cell state",
    y = "Z-scored average expression",
    colour = "Dataset"
  ) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), plot.title = element_text(hjust = 0.5))

gene_boxplot

# Save boxplot
ggsave(
  filename = file.path(output_dir, paste0("Endothelial_Nomura_states_", selected_gene, ".svg")),
  plot = gene_boxplot,
  device = svglite,
  width = 6,
  height = 6,
  units = "in"
)

########################################################################################
# Endothelial metaprogram annotation of spatial transcriptomics tisues using Scalop
########################################################################################

library(scalop)
library(Seurat)
library(SeuratObject)
library(readr)
library(ggplot2)
library(svglite)

# Spatial transcriptomics datasets ----

seurat_names <- c(
  "T243", "T241", "T242", "T248",
  "T251", "T255", "T256", "T259",
  "T260", "T262", "T265", "T266",
  "T269", "T270", "T275",
  "T296", "T304", "T313", "T334",
  "GBM_MGH258", "GBM_ZH881inf", "GBM_ZH881T1",
  "GBM_ZH916bulk", "GBM_ZH916inf", "GBM_ZH916T1",
  "GBM_ZH1007inf", "GBM_ZH1007nec", "GBM_ZH1019inf",
  "GBM_ZH1019T1", "GBM_ZH8811Abulk", "GBM_ZH8811Bbulk",
  "GBM_ZH8812bulk", "SANTB00204", "SANTB00216", "SANTB00367", "SANTB00510",
  "SANTB00345", "SANTB00468", "SANTB00544", "SANTB00623"
)

# Load filtered Nomura endothelial metaprogram signatures ----

Nomura_endothelial_metaprograms_clean <- read_csv(
  "Path_to_file/Nomura_endothelial_metaprograms_filtered.csv"
)

Endothel_MP_2_CLEAN <- Nomura_endothelial_metaprograms_clean[["Endothel_MP_2"]]
Endothel_MP_3_CLEAN <- Nomura_endothelial_metaprograms_clean[["Endothel_MP_3"]]
Endothel_MP_5_CLEAN <- Nomura_endothelial_metaprograms_clean[["Endothel_MP_5"]]
Endothel_MP_6_CLEAN <- Nomura_endothelial_metaprograms_clean[["Endothel_MP_6"]]

sigs <- list(Endothel_MP_2_CLEAN, Endothel_MP_3_CLEAN, Endothel_MP_5_CLEAN, Endothel_MP_6_CLEAN)

names(sigs) <- c("Endothel_MP_2", "Endothel_MP_3", "Endothel_MP_5", "Endothel_MP_6")

# Annotate endothelial metaprograms in vessel High-High spots ----

for (i in seq_along(seurat_names)) {
  
  seurat_name <- seurat_names[i]
  
  message("\nProcessing ", seurat_name, " (", i, "/", length(seurat_names), ")")
  
  if (!exists(seurat_name, envir = .GlobalEnv)) {
    warning("Object ", seurat_name, " was not found. Skipping.")
    next
  }
  
  seurat_obj <- get(seurat_name, envir = .GlobalEnv)
  
  if (!"vessel_broad_LISA_cat" %in% colnames(seurat_obj@meta.data)) {
    warning(seurat_name, " does not contain vessel_broad_LISA_cat. Skipping.")
    next
  }
  
  # Identify vessel High-High spots
  high_high_spots <- rownames(seurat_obj@meta.data)[
    seurat_obj$vessel_broad_LISA_cat == "High-High" &
      !is.na(seurat_obj$vessel_broad_LISA_cat)
  ]
  
  if (length(high_high_spots) == 0) {
    warning('No spots labelled "High-High" were found in ', seurat_name, ". Skipping.")
    next
  }
  
  message("Number of High-High spots: ", length(high_high_spots))
  
  # Extract normalised spatial expression
  m_all <- as.matrix(GetAssayData(seurat_obj[["Spatial"]], layer = "data"))
  
  high_high_spots <- intersect(high_high_spots, colnames(m_all))
  
  if (length(high_high_spots) == 0) {
    warning("None of the High-High spots in ", seurat_name,
            " were found in the Spatial expression matrix. Skipping.")
    next
  }
  
  m <- m_all[, high_high_spots, drop = FALSE]
  
  # Calculate signature scores
  m_scores <- baseScores(m, sigs, conserved.genes = 0.1)
  
  m_sigscores <- sigScores(
    m,
    sigs,
    groups = NULL,
    center.rows = TRUE,
    center = TRUE,
    expr.center = TRUE,
    expr.bin.m = NULL,
    expr.bins = NULL,
    expr.sigs = NULL,
    expr.nbin = 30,
    expr.binsize = 100,
    conserved.genes = 0.1,
    replace = FALSE
  )
  
  # Assign spots to the highest-scoring metaprogram
  highest_Sig_Column <- data.frame(
    Endo_status = colnames(m_sigscores)[max.col(m_sigscores, ties.method = "first")],
    Spot = rownames(m_sigscores),
    stringsAsFactors = FALSE
  )
  
  rownames(highest_Sig_Column) <- highest_Sig_Column$Spot
  
  # Retain NA annotations outside vessel High-High regions
  seurat_obj$Endo_SpotIDs <- NA_character_
  
  matched_spots <- intersect(rownames(seurat_obj@meta.data), rownames(highest_Sig_Column))
  
  seurat_obj$Endo_SpotIDs[
    match(matched_spots, rownames(seurat_obj@meta.data))
  ] <- highest_Sig_Column[matched_spots, "Endo_status"]
  
  # QC
  print(table(
    vessel_category = seurat_obj$vessel_broad_LISA_cat,
    Endo_annotated = !is.na(seurat_obj$Endo_SpotIDs),
    useNA = "ifany"
  ))
  
  # Update Seurat object in the global environment
  assign(seurat_name, seurat_obj, envir = .GlobalEnv)
  
  message("Completed ", seurat_name, ": ",
          sum(!is.na(seurat_obj$Endo_SpotIDs)), " spots annotated.")
}

message("\nAll available Seurat objects have been processed.")

# Spatial visualisation ----

selected_tissue <- "SANTB00367"

seurat_obj <- get(selected_tissue, envir = .GlobalEnv)

p <- SpatialDimPlot(seurat_obj, group.by = "Endo_SpotIDs", pt.size.factor = 70)

p

# Export selected spatial plot ----

ggsave(
  filename = file.path(output_dir, paste0(selected_tissue, "_Endo_spatial_plot.svg")),
  plot = p,
  device = svglite,
  width = 10,
  height = 10,
  units = "in"
)

############################################################
# Hypoxia and cell type scores heatmap
############################################################

# Load signature gene lists ----

Bejarano_Endothelial_subtype_markers <- read_csv("Path_to_file/Bejarano_Endothelial_subtype_markers_top10.csv")
Hypoxia_gene_list <- read_csv("Path_to_file/Hypoxia_gene_list.csv")

# Define gene signatures ----

signatures <- list(
  Hypoxia_score          = Hypoxia_gene_list[["HYPOXIA"]],
  Angiogenic_score       = Bejarano_Endothelial_subtype_markers[["Angiogenic"]],
  Arteries_1_score       = Bejarano_Endothelial_subtype_markers[["Arteries 1"]],
  Arteries_2_score       = Bejarano_Endothelial_subtype_markers[["Arteries 2"]],
  Veins_score            = Bejarano_Endothelial_subtype_markers[["Veins"]],
  Capillaries_score      = Bejarano_Endothelial_subtype_markers[["Capillaries"]],
  Interferon_score       = Bejarano_Endothelial_subtype_markers[["Interferon"]],
  Proliferative_EC_score = Bejarano_Endothelial_subtype_markers[["Proliferative"]]
)

# scRNA-seq datasets ----

seurat_list <- list(
  obj_Ebert_Endothelial       = obj_Ebert_Endothelial,
  obj_LeBlanc_Endothelial     = obj_LeBlanc_Endothelial,
  obj_Abdelfattah_Endothelial = obj_Abdelfattah_Endothelial,
  obj_Chen_Endothelial        = obj_Chen_Endothelial,
  obj_Couturier_Endothelial   = obj_Couturier_Endothelial,
  obj_Nomura_Endothelial      = obj_Nomura_Endothelial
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

# Add signature scores to each dataset ----

for (object_name in names(seurat_list)) {
  message("\nProcessing ", object_name, "...")
  seurat_obj <- seurat_list[[object_name]]
  for (score_name in names(signatures)) {
    seurat_obj <- add_signature_score(
      seurat_obj = seurat_obj,
      genes = signatures[[score_name]],
      score_name = score_name)
  }
  seurat_list[[object_name]] <- seurat_obj
  assign(object_name, seurat_obj, envir = .GlobalEnv)
  message("Completed ", object_name)
}

# Signature z-score analysis ----

zscore_signatures <- names(signatures)

seurat_list <- list(
  Ebert       = obj_Ebert_Endothelial,
  LeBlanc     = obj_LeBlanc_Endothelial,
  Abdelfattah = obj_Abdelfattah_Endothelial,
  Chen        = obj_Chen_Endothelial,
  Couturier   = obj_Couturier_Endothelial,
  Nomura      = obj_Nomura_Endothelial
)

# Check required metadata

required_columns <- c("Nomura_Endothelial_metaprograms", zscore_signatures)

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
      dplyr::select(Nomura_Endothelial_metaprograms, dplyr::all_of(zscore_signatures)) %>%
      dplyr::filter(!is.na(Nomura_Endothelial_metaprograms)) %>%
      tidyr::pivot_longer(
        cols = dplyr::all_of(zscore_signatures),
        names_to = "signature",
        values_to = "score"
      ) %>%
      dplyr::group_by(Nomura_Endothelial_metaprograms, signature) %>%
      dplyr::summarise(
        mean_score = if (all(is.na(score))) {
          NA_real_
        } else {
          mean(score, na.rm = TRUE)},
        number_of_cells = sum(!is.na(score)),
        .groups = "drop") %>%
      dplyr::mutate(dataset = dataset_name)}
)

# Z-score signatures across metaprograms within each dataset ----

signature_summary_zscore <- signature_summary %>%
  dplyr::filter(Nomura_Endothelial_metaprograms != "None_Endothelial") %>%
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

print(signature_summary_zscore)

# Metaprogram and dataset ordering ----

metaprogram_order <- c(
  "Endothel_MP_1",
  "Endothel_MP_2",
  "Endothel_MP_3",
  "Endothel_MP_4",
  "Endothel_MP_5",
  "Endothel_MP_6"
)

dataset_order <- c("Ebert", "LeBlanc", "Abdelfattah", "Chen", "Couturier", "Nomura")

combined_order <- unlist(
  lapply(metaprogram_order, function(program) {
    paste(program, dataset_order, sep = "_")
  })
)

# Prepare heatmap data ----

heatmap_data <- signature_summary_zscore %>%
  dplyr::filter(
    Nomura_Endothelial_metaprograms %in% metaprogram_order,
    dataset %in% dataset_order,
    signature %in% zscore_signatures
  ) %>%
  dplyr::mutate(
    Nomura_Endothelial_metaprograms = factor(
      Nomura_Endothelial_metaprograms,
      levels = metaprogram_order
    ),
    dataset = factor(dataset, levels = dataset_order),
    program_dataset = paste(Nomura_Endothelial_metaprograms, dataset, sep = "_"),
    program_dataset = factor(program_dataset, levels = combined_order),
    signature = factor(signature, levels = rev(zscore_signatures))
  )

# Signature z-score heatmap ----

heatmap_plot <- ggplot(heatmap_data, aes(x = program_dataset, y = signature, fill = z_score)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  scale_fill_gradient2(
    name = "Z-score",
    low = "blue",
    mid = "white",
    high = "red",
    midpoint = 0,
    na.value = "grey80"
  ) +
  labs(x = "Nomura endothelial metaprogram and dataset", y = "Signature") +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    axis.ticks.x = element_blank()
  )

heatmap_plot

# Save as SVG
ggsave(
  filename = "Path_to_file/Endothelial_programs_heatmap.svg",
  plot = heatmap_plot,
  device = svglite,
  width = 15, height = 8, units = "in"
)
