###############################################################################
# Single cell expression analysis of malignant cell states
###############################################################################

# Libraries ----
library(Seurat)
library(SeuratObject)
library(dplyr)
library(ggplot2)
library(tidyr)
library(tibble)
library(svglite)
library(purrr)
library(readr)

# specify rds object folder
input_dir <- "Path_to_file"

# specify output folder
output_dir <- "Path_to_file"

# specify gene list folder
gene_list_dir <- "Path_to_file"

###############################################################################
# Load and subset malignant cells from scRNAseq objects
###############################################################################

# scRNAseq DATASET FILTERING CRITERIA:
# Retains only primary tumour samples from each of the 7 datasets
# Creates seurat objects containing only malignant cells from each dataset

dataset_filters <- list(
  Neftel = list(GBMType = "Adult", CellAssignment = "Malignant"),
  Ebert = list(cell_type = "Malignant"),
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
    ),
    cell_type = "malignant"
  ),
  Abdelfattah = list(Type = "GBM", Assignment = "Glioma"),
  Chen = list(
    orig.ident = c(
      "PDC001", "PJ052", "PJ053",
      "PW016-703", "PW017-703", "PW032-710",
      "PW035-710", "PW039-705"
    ),
    cellkb = "Tumor"
  ),
  Couturier = list(
    orig.ident = c(
      "BT333", "BT338_1of2", "BT338_2of2",
      "BT346", "BT363_1of2", "BT363_2of2",
      "BT364_1of2", "BT364_2of2", "BT368",
      "BT389", "BT390", "BT397_1of2",
      "BT397_2of2", "BT400", "BT402",
      "BT407", "BT409"
    ),
    cellkb = "Tumor"
  ),
  Nomura = list(PvsR = "Primary", CellType = "Malignant")
)

# LOAD AND FILTER DATASETS

for (dataset in names(dataset_filters)) {
  message("Processing: ", dataset)
  obj <- readRDS(file.path(input_dir, paste0(dataset, ".rds")))
  n_original <- ncol(obj)
  metadata <- obj@meta.data
  filters <- dataset_filters[[dataset]]
  missing_cols <- setdiff(names(filters), colnames(metadata))
  if (length(missing_cols)) {
    stop("Missing metadata in ", dataset, ": ", paste(missing_cols, collapse = ", "))
  }
  keep <- rep(TRUE, nrow(metadata))
  for (column in names(filters)) {
    keep <- keep & metadata[[column]] %in% filters[[column]]
  }
  obj <- subset(obj, cells = rownames(metadata)[keep])
  Idents(obj) <- tail(names(filters), 1)
  object_name <- paste0("obj_", dataset, "_Mal")
  assign(object_name, obj, envir = .GlobalEnv)
  message(
    "Completed: ", object_name,
    " | Retained ", ncol(obj), " of ", n_original, " cells",
    " (", round(100 * ncol(obj) / n_original, 2), "%)"
  )
  rm(obj, metadata)
  gc()
}

###############################################################################
# Z SCORE GENE EXPRESSION ACROSS MALIGNANT CELL STATES
###############################################################################

# Specify genes of interest
Genesofinterest <- c("GPI", "GFPT1", "GFPT2", "PGM3", "GNPNAT1", "UAP1", "NAGK", "EOGT", "OGT")

# Specify gene order for plotting
custom_gene_order <- Genesofinterest

# Specify cell-state order
custom_cellstate_order <- c("MES2", "MES1", "AC", "OPC", "NPC1", "NPC2")

# Function to calculate average expression and z-scores per dataset
process_dataset <- function(seurat_obj, dataset_name) {
  message("Processing: ", dataset_name)
  genes_present <- intersect(Genesofinterest, rownames(seurat_obj))
  if (length(genes_present) == 0) {
    stop(paste("No genes of interest found in the dataset:", dataset_name))
  }
  metadata <- seurat_obj@meta.data
  cells_keep <- rownames(metadata)[
    !is.na(metadata$cellstate) &
      tolower(metadata$cellstate) != "none"
  ]
  assay_data <- GetAssayData(seurat_obj, layer = "data")
  expression_df <- as.data.frame(
    t(as.matrix(assay_data[genes_present, cells_keep, drop = FALSE]))
  )
  expression_df$cell_type <- metadata[cells_keep, "cellstate"]
  avg_expression <- expression_df %>%
    group_by(cell_type) %>%
    summarise(
      across(all_of(genes_present), ~ mean(.x, na.rm = TRUE)),
      .groups = "drop"
    ) %>%
    pivot_longer(-cell_type, names_to = "gene", values_to = "avg_expression")
  plot_data <- avg_expression %>%
    group_by(gene) %>%
    mutate(z_score = as.numeric(scale(avg_expression))) %>%
    ungroup() %>%
    mutate(cell_type_dataset = paste(cell_type, dataset_name, sep = "_"))
  message(
    "Completed: ", dataset_name,
    " | Retained ", length(cells_keep), " of ", ncol(seurat_obj), " cells"
  )
  return(plot_data)
}

# PROCESS EACH DATASET

plot_data_Neftel <- process_dataset(obj_Neftel_Mal, "Neftel")
plot_data_Ebert <- process_dataset(obj_Ebert_Mal, "Ebert")
plot_data_LeBlanc <- process_dataset(obj_LeBlanc_Mal, "LeBlanc")
plot_data_Abdelfattah <- process_dataset(obj_Abdelfattah_Mal, "Abdelfattah")
plot_data_Chen <- process_dataset(obj_Chen_Mal, "Chen")
plot_data_Couturier <- process_dataset(obj_Couturier_Mal, "Couturier")
plot_data_Nomura <- process_dataset(obj_Nomura_Mal, "Nomura")

# COMBINE DATASETS

combined_plot_data <- bind_rows(
  plot_data_Neftel,
  plot_data_Ebert,
  plot_data_LeBlanc,
  plot_data_Abdelfattah,
  plot_data_Chen,
  plot_data_Couturier,
  plot_data_Nomura
)

# SET PLOTTING ORDER

# Apply gene order
combined_plot_data$gene <- factor(combined_plot_data$gene, levels = custom_gene_order)

# Apply cell-state order
combined_plot_data$cell_type_dataset <- factor(
  combined_plot_data$cell_type_dataset,
  levels = unlist(
    lapply(custom_cellstate_order, function(cellstate) {
      grep(
        paste0("^", cellstate, "_"),
        unique(combined_plot_data$cell_type_dataset),
        value = TRUE
      )
    })
  )
)

# Z-SCORE HEATMAP

ggplot(combined_plot_data, aes(x = gene, y = cell_type_dataset, fill = z_score)) +
  geom_tile(color = "grey90") +
  scale_fill_gradient2(
    low = "blue",
    mid = "white",
    high = "red",
    midpoint = 0,
    limits = c(-2, 2),
    oob = scales::squish
  ) +
  labs(x = "Gene", y = "Cell Type (Dataset)", fill = "Z-score") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank())

# EXPORT Z-SCORE MATRIX

# Define desired dataset order
dataset_order <- c(
  "Neftel",
  "Ebert",
  "LeBlanc",
  "Abdelfattah",
  "Chen",
  "Couturier",
  "Nomura"
)

# Create desired column order
desired_column_order <- unlist(
  lapply(custom_cellstate_order, function(cellstate) {
    paste(cellstate, dataset_order, sep = "_")
  })
)

# Create export dataframe
zscore_export <- combined_plot_data %>%
  select(gene, cell_type_dataset, z_score) %>%
  pivot_wider(names_from = cell_type_dataset, values_from = z_score) %>%
  arrange(match(gene, custom_gene_order))

# Retain only columns present in the data
desired_column_order <- intersect(desired_column_order, colnames(zscore_export))

# Reorder columns
zscore_export <- zscore_export %>%
  select(gene, all_of(desired_column_order))

# Export CSV
write.csv(
  zscore_export,
  file.path(output_dir, "Genes_of_interest_heatmap.csv"),
  row.names = FALSE
)

# PLOT A SINGLE GENE AS A BOXPLOT (gene must be in combined_plot_data)

# Choose gene of interest
gene_of_interest <- "PGM3"

# Filter for gene + set order
plot_df <- combined_plot_data %>%
  filter(gene == gene_of_interest) %>%
  mutate(
    cell_type = factor(cell_type, levels = custom_cellstate_order),
    dataset = sub("^[^_]+_", "", cell_type_dataset)
  )

# Boxplot with individual dataset points
p <- ggplot(plot_df, aes(x = cell_type, y = z_score)) +
  geom_boxplot(
    fill = "grey90",
    color = "black",
    width = 0.55,
    outlier.shape = NA,
    alpha = 0.7
  ) +
  geom_point(
    aes(color = dataset),
    size = 3,
    alpha = 0.9,
    position = position_jitter(width = 0.12)
  ) +
  labs(
    title = paste("Z-scores for", gene_of_interest),
    x = "Cell State",
    y = "Z-score (avg gene expression)",
    color = "Dataset"
  ) +
  theme_minimal(base_size = 14) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "top") +
  scale_color_manual(values = c(
    "Neftel"     = "#2c767a",
    "Ebert"      = "#fc9907",
    "LeBlanc"    = "#a2ab25",
    "Abdelfattah" = "#7c4f3d",
    "Chen"       = "#ae335a",
    "Couturier"  = "#f94a1b",
    "Nomura"     = "#3b4d9a"
  ))

p

# Export plot as SVG
ggsave(
  filename = file.path(output_dir, paste0(gene_of_interest, "_boxplot.svg")),
  plot = p,
  device = svglite::svglite,
  width = 5,
  height = 5,
  units = "in"
)

# PERMUTATION TEST

# Specify Seurat objects to analyse
objs <- list(
  obj_Neftel_Mal = obj_Neftel_Mal,
  obj_Ebert_Mal = obj_Ebert_Mal,
  obj_LeBlanc_Mal = obj_LeBlanc_Mal,
  obj_Abdelfattah_Mal = obj_Abdelfattah_Mal,
  obj_Chen_Mal = obj_Chen_Mal,
  obj_Couturier_Mal = obj_Couturier_Mal,
  obj_Nomura_Mal = obj_Nomura_Mal
)

# Number of permutations
num_permutations <- 10000

# PERMUTATION FUNCTION

process_seurat_obj <- function(seurat_obj, Genesofinterest,
                               dataset_name,
                               num_permutations = 10000) {
  expr_matrix <- GetAssayData(seurat_obj, layer = "data")
  metadata <- seurat_obj@meta.data
  cells_keep <- rownames(metadata)[
    !is.na(metadata$cellstate) &
      tolower(metadata$cellstate) != "none"
  ]
  genes_present <- intersect(Genesofinterest, rownames(expr_matrix))
  if (length(genes_present) == 0) {
    stop("No genes of interest found in: ", dataset_name)
  }
  expr_matrix <- expr_matrix[genes_present, cells_keep, drop = FALSE]
  metadata <- metadata[cells_keep, , drop = FALSE]
  message("Retained ", length(cells_keep), " of ", ncol(seurat_obj), " cells")
  cellstates <- unique(as.character(metadata$cellstate))
  avg_expr_list <- list()
  for (cellstate in cellstates) {
    cell_indices <- which(metadata$cellstate == cellstate)
    cellstate_expr <- expr_matrix[, cell_indices, drop = FALSE]
    avg_expr_cellstate <- rowMeans(cellstate_expr)
    avg_expr_list[[cellstate]] <- avg_expr_cellstate
  }
  average_expression <- do.call(rbind, avg_expr_list) %>%
    as.data.frame() %>%
    rownames_to_column(var = "cellstate") %>%
    pivot_longer(cols = -cellstate, names_to = "gene", values_to = "avg_expression")
  permutation_results <- list()
  idx_list <- split(seq_len(nrow(metadata)), as.character(metadata$cellstate))
  set.seed(123)
  for (i in seq_len(num_permutations)) {
    shuffled_indices <- sample(seq_len(ncol(expr_matrix)), replace = FALSE)
    permuted_expression <- lapply(
      names(idx_list),
      function(cellstate) {
        cell_indices <- shuffled_indices[idx_list[[cellstate]]]
        avg_expr <- rowMeans(expr_matrix[, cell_indices, drop = FALSE])
        data.frame(
          gene = names(avg_expr),
          cellstate = cellstate,
          perm_avg_expression = as.numeric(avg_expr)
        )
      }
    )
    permutation_results[[i]] <- bind_rows(permuted_expression)
  }
  permutation_df <- bind_rows(permutation_results, .id = "permutation") %>%
    group_by(gene, cellstate) %>%
    summarise(perm_avg_expression = list(perm_avg_expression), .groups = "drop")
  final_results <- average_expression %>%
    left_join(permutation_df, by = c("gene", "cellstate")) %>%
    rowwise() %>%
    mutate(proportion_higher = mean(unlist(perm_avg_expression) > avg_expression)) %>%
    ungroup()
  # Convert to wide format
  final_results_wide <- final_results %>%
    select(gene, cellstate, proportion_higher) %>%
    pivot_wider(names_from = cellstate, values_from = proportion_higher)
  return(final_results_wide)
}

# RUN PERMUTATION ANALYSIS ACROSS ALL DATASETS

final_combined_df <- purrr::imap_dfr(
  objs,
  function(obj, obj_name) {
    message("Processing: ", obj_name)
    dataset_name <- sub("^obj_", "", obj_name)
    dataset_name <- sub("_Mal$", "", dataset_name)
    results <- process_seurat_obj(
      seurat_obj = obj,
      Genesofinterest = Genesofinterest,
      dataset_name = dataset_name,
      num_permutations = num_permutations
    )
    results$Seurat_obj_name <- obj_name
    message("Completed: ", obj_name)
    return(results)
  }
)

# FINAL RESULTS

# Reorder columns
final_combined_df <- final_combined_df %>%
  select(gene, Seurat_obj_name, everything()) %>%
  arrange(gene, Seurat_obj_name)

print(final_combined_df)

# Export results
write.csv(
  final_combined_df,
  file.path(output_dir, "Genes_of_interest_permutation_results.csv"),
  row.names = FALSE
)


###############################################################################
# SIGNATURE EXPRESSION, Z-SCORE NORMALISATION AND PERMUTATION ANALYSIS
###############################################################################

# Import gene signatures
SLC_groups <- read_csv(file.path(gene_list_dir, "SLC_groups_gene_list.csv"))

# Select signature list to analyse
Pathway_list <- SLC_groups

# Specify Seurat objects to analyse
objs <- list(
  obj_Neftel_Mal      = obj_Neftel_Mal,
  obj_Ebert_Mal       = obj_Ebert_Mal,
  obj_LeBlanc_Mal     = obj_LeBlanc_Mal,
  obj_Abdelfattah_Mal = obj_Abdelfattah_Mal,
  obj_Chen_Mal        = obj_Chen_Mal,
  obj_Couturier_Mal   = obj_Couturier_Mal,
  obj_Nomura_Mal      = obj_Nomura_Mal
)

# permutation testing
run_permutations <- TRUE

# Number of permutations
n_permutations <- 10000

# Significance thresholds
pvalue_threshold <- 0.001
min_significant_datasets <- 4

# Desired dataset order
dataset_order <- c(
  "Neftel",
  "Ebert",
  "LeBlanc",
  "Abdelfattah",
  "Chen",
  "Couturier",
  "Nomura"
)

# Desired cell-state order
cellstate_order <- c("MES2", "MES1", "AC", "OPC", "NPC1", "NPC2")

# Convert dataframe columns to a named list, if needed
if (is.data.frame(Pathway_list)) {
  Pathway_list <- lapply(Pathway_list, function(genes) {
    genes <- trimws(as.character(genes))
    unique(genes[!is.na(genes) & genes != ""])
  })
}

# Signatures to analyse
signatures <- names(Pathway_list)

# SIGNATURE ANALYSIS

# Z-score function
z_score_normalize <- function(x) {
  (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)
}

# ANALYSIS FUNCTION
process_one_signature <- function(seurat_obj, obj_name,
                                  signature_name,
                                  gene_sets = Pathway_list,
                                  metadata_column = "cellstate",
                                  run_permutations = TRUE,
                                  n_perm = 10000,
                                  seed = 123) {
  message(sprintf("Processing %s | %s ...", obj_name, signature_name))
  genes <- gene_sets[[signature_name]]
  if (is.null(genes)) {
    warning(sprintf("Signature '%s' not found; skipping.", signature_name))
    return(NULL)
  }
  genes_present <- intersect(genes, rownames(seurat_obj))
  if (length(genes_present) == 0) {
    warning(sprintf(
      "No genes from '%s' present in %s; skipping.",
      signature_name, obj_name
    ))
    return(NULL)
  }
  metadata <- seurat_obj@meta.data
  cells_keep <- rownames(metadata)[
    !is.na(metadata[[metadata_column]]) &
      tolower(metadata[[metadata_column]]) != "none"
  ]
  if (length(cells_keep) == 0) {
    warning(sprintf("No cells after filtering 'None' in %s; skipping.", obj_name))
    return(NULL)
  }
  gene_mat <- FetchData(
    seurat_obj,
    vars = genes_present,
    cells = cells_keep,
    layer = "data"
  )
  avg_per_cell <- rowMeans(gene_mat, na.rm = TRUE)
  meta <- metadata[rownames(gene_mat), metadata_column, drop = FALSE]
  meta$Genesofinterest_avg_Score <- avg_per_cell
  meta[[metadata_column]] <- as.character(meta[[metadata_column]])
  actual_means <- meta %>%
    group_by(.data[[metadata_column]]) %>%
    summarise(
      Genesofinterest_avg_Score = mean(Genesofinterest_avg_Score, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    rename(cellstate = all_of(metadata_column))
  actual_means <- actual_means %>%
    mutate(Genesofinterest_avg_Score_z = z_score_normalize(Genesofinterest_avg_Score))
  if (run_permutations) {
    set.seed(seed)
    idx_list <- split(seq_len(nrow(meta)), meta[[metadata_column]])
    one_perm <- function() {
      perm_scores <- sample(meta$Genesofinterest_avg_Score, replace = FALSE)
      sapply(idx_list, function(idx) mean(perm_scores[idx], na.rm = TRUE))
    }
    perm_means_mat <- replicate(n_perm, one_perm())
    perm_means_mat <- perm_means_mat[actual_means$cellstate,, drop = FALSE]
    proportion_higher <- vapply(
      seq_len(nrow(actual_means)),
      function(i) mean(
        perm_means_mat[i, ] >
          actual_means$Genesofinterest_avg_Score[i],
        na.rm = TRUE
      ),
      numeric(1)
    )
  } else {
    proportion_higher <- rep(NA_real_, nrow(actual_means))
  }
  tibble(
    signature = signature_name,
    cellstate = actual_means$cellstate,
    Seurat_obj_name = obj_name,
    Genesofinterest_avg_Score =
      actual_means$Genesofinterest_avg_Score,
    Genesofinterest_avg_Score_z =
      actual_means$Genesofinterest_avg_Score_z,
    proportion_higher = proportion_higher
  )
}

# RUN ACROSS ALL OBJECTS AND SIGNATURES

final_combined_df <- purrr::imap_dfr(
  objs,
  function(obj, obj_name) {
    purrr::map_dfr(
      signatures,
      ~ process_one_signature(
        seurat_obj = obj,
        obj_name = obj_name,
        signature_name = .x,
        gene_sets = Pathway_list,
        metadata_column = "cellstate",
        run_permutations = run_permutations,
        n_perm = n_permutations,
        seed = 123
      )
    )
  }
)

# Extract dataset names and order results
final_combined_df <- final_combined_df %>%
  mutate(
    dataset = sub("^obj_", "", Seurat_obj_name),
    dataset = sub("_Mal$", "", dataset)
  ) %>%
  arrange(signature, cellstate, Seurat_obj_name)

print(final_combined_df)

# CREATE Z-SCORE EXPORT DATAFRAME

# Create desired column order
desired_column_order <- unlist(
  lapply(
    cellstate_order,
    function(cellstate) {
      paste(cellstate, dataset_order, sep = "_")
    }
  )
)

# Create export dataframe
zscore_export <- final_combined_df %>%
  mutate(cell_type_dataset = paste(cellstate, dataset, sep = "_")) %>%
  dplyr::select(signature, cell_type_dataset, Genesofinterest_avg_Score_z) %>%
  pivot_wider(
    names_from = cell_type_dataset,
    values_from = Genesofinterest_avg_Score_z
  ) %>%
  arrange(match(signature, signatures))
desired_column_order <- intersect(desired_column_order, colnames(zscore_export))

# Reorder columns
zscore_export <- zscore_export %>%
  dplyr::select(signature, all_of(desired_column_order))

print(zscore_export)

# Export z-score matrix
write.csv(
  zscore_export,
  file.path(output_dir, "Signature_heatmap_df_cellstates.csv"),
  row.names = FALSE
)

# CREATE PERMUTATION P-VALUE EXPORT DATAFRAME

if (run_permutations) {
  pvalue_export <- final_combined_df %>%
    mutate(cell_type_dataset = paste(cellstate, dataset, sep = "_")) %>%
    dplyr::select(signature, cell_type_dataset, proportion_higher) %>%
    pivot_wider(names_from = cell_type_dataset, values_from = proportion_higher) %>%
    arrange(match(signature, signatures))
  pvalue_export <- pvalue_export %>%
    dplyr::select(signature, all_of(desired_column_order))
  print(pvalue_export)
  write.csv(
    pvalue_export,
    file.path(output_dir, "signature_df_cellstates_pvalues.csv"),
    row.names = FALSE
  )
}

# IDENTIFY CONSISTENTLY SIGNIFICANT SIGNATURES

if (run_permutations) {
  # Count significant datasets for each signature and cell state
  significant_signatures <- final_combined_df %>%
    mutate(
      significant = !is.na(proportion_higher) &
        proportion_higher < pvalue_threshold
    ) %>%
    group_by(signature, cellstate) %>%
    summarise(
      n_significant = n_distinct(dataset[significant]),
      n_tested = n_distinct(dataset[!is.na(proportion_higher)]),
      significant_datasets = paste(unique(dataset[significant]), collapse = ", "),
      .groups = "drop"
    ) %>%
    filter(n_significant >= min_significant_datasets) %>%
    arrange(factor(cellstate, levels = cellstate_order), desc(n_significant), signature)
  print(significant_signatures, n = Inf)
}


# PLOT A SIGNATURE OF INTEREST

# Choose signature of interest
pathway_of_interest <- "Fatty_acids"

# Filter for signature and apply cell-state order
plot_df <- final_combined_df %>%
  filter(signature == pathway_of_interest) %>%
  mutate(cellstate = factor(cellstate, levels = cellstate_order))

# Boxplot with individual dataset points
p <- ggplot(plot_df, aes(x = cellstate, y = Genesofinterest_avg_Score_z)) +
  geom_boxplot(
    fill = "grey90",
    color = "black",
    width = 0.55,
    outlier.shape = NA,
    alpha = 0.7
  ) +
  geom_point(
    aes(color = Seurat_obj_name),
    size = 3,
    alpha = 0.9,
    position = position_jitter(width = 0.12)
  ) +
  labs(
    title = paste("Z-scores for", pathway_of_interest),
    x = "Cell State",
    y = "Z-score (avg signature)",
    color = "Dataset"
  ) +
  theme_minimal(base_size = 14) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "top") +
  scale_color_manual(values = c(
    "obj_Neftel_Mal"      = "#2c767a",
    "obj_Ebert_Mal"       = "#fc9907",
    "obj_LeBlanc_Mal"     = "#a2ab25",
    "obj_Abdelfattah_Mal" = "#7c4f3d",
    "obj_Chen_Mal"        = "#ae335a",
    "obj_Couturier_Mal"   = "#f94a1b",
    "obj_Nomura_Mal"      = "#3b4d9a"
  ))

print(p)

# EXPORT PLOT

ggsave(
  filename = file.path(output_dir, paste0(pathway_of_interest, "_boxplot.svg")),
  plot = p,
  device = svglite::svglite,
  width = 5,
  height = 5,
  units = "in"
)
