###############################################################################
# Neuronal migration signature and metabolic gene correlation - NPC2 cells
###############################################################################

# Libraries ----
library(Seurat)
library(SeuratObject)
library(dplyr)
library(ggplot2)
library(tidyr)
library(tibble)
library(ggrepel)
library(readr)
library(stringr)
library(KEGGREST)
library(org.Hs.eg.db)
library(AnnotationDbi)
library(purrr)

# Specify directories
input_dir <- "Path_to_file"
output_dir <- "Path_to_file"
gene_list_dir <- "Path_to_file"

###############################################################################
# Load and subset malignant cells from scRNA-seq objects
###############################################################################

# Retain only primary tumour samples and malignant cells from each dataset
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
      "JK136_reg1_tis_1", "JK136_reg2_tis_1_br",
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
      "PDC001", "PJ052", "PJ053", "PW016-703", "PW017-703",
      "PW032-710", "PW035-710", "PW039-705"
    ),
    cellkb = "Tumor"
  ),
  Couturier = list(
    orig.ident = c(
      "BT333", "BT338_1of2", "BT338_2of2", "BT346",
      "BT363_1of2", "BT363_2of2", "BT364_1of2", "BT364_2of2",
      "BT368", "BT389", "BT390", "BT397_1of2", "BT397_2of2",
      "BT400", "BT402", "BT407", "BT409"
    ),
    cellkb = "Tumor"
  ),
  Nomura = list(PvsR = "Primary", CellType = "Malignant")
)

# Load and filter datasets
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
  message("Completed: ", object_name,
          " | Retained ", ncol(obj), " of ", n_original, " cells",
          " (", round(100 * ncol(obj) / n_original, 2), "%)")
  rm(obj, metadata)
  gc()
}

###############################################################################
# Specify analysis inputs
###############################################################################

pathway <- "GOBP_NEURON_MIGRATION_v2025"
corr_method <- "pearson"

datasets <- c(
  "obj_Neftel_Mal", "obj_Ebert_Mal", "obj_LeBlanc_Mal",
  "obj_Abdelfattah_Mal", "obj_Chen_Mal", "obj_Couturier_Mal",
  "obj_Nomura_Mal"
)

###############################################################################
# Add neuronal pathway scores to Seurat objects
###############################################################################

NPC2_Pathways <- read_csv(file.path(gene_list_dir, "NPC2_Pathways.csv"))

# Convert to a named list of gene vectors
Neuronal_gene_sets <- lapply(NPC2_Pathways, function(col) na.omit(unique(col)))

# Calculate neuronal pathway scores for each dataset
for (nm in datasets) {
  message("Calculating neuronal pathway scores: ", nm)
  seurat_obj <- get(nm)
  meta_mat <- matrix(NA, nrow = ncol(seurat_obj), ncol = length(Neuronal_gene_sets))
  rownames(meta_mat) <- colnames(seurat_obj)
  colnames(meta_mat) <- names(Neuronal_gene_sets)
  
  for (i in seq_along(Neuronal_gene_sets)) {
    genes <- Neuronal_gene_sets[[i]]
    genes_present <- intersect(genes, rownames(seurat_obj))
    if (length(genes_present) > 0) {
      expr <- GetAssayData(seurat_obj, layer = "data")[genes_present, , drop = FALSE]
      meta_mat[, i] <- Matrix::colMeans(expr)
    } else {
      message("No genes found in dataset for pathway: ", names(Neuronal_gene_sets)[i])
    }
  }
  
  seurat_obj <- AddMetaData(seurat_obj, metadata = meta_mat)
  assign(nm, seurat_obj, envir = .GlobalEnv)
  message("Completed: ", nm)
  rm(seurat_obj, meta_mat)
  gc()
}

###############################################################################
# Obtain KEGG metabolic gene list
###############################################################################

# Get related metabolic pathways from hsa01100
kg_main <- KEGGREST::keggGet("path:hsa01100")[[1]]
rel_paths <- names(kg_main$REL_PATHWAY)

# Function to fetch gene symbols for each metabolic pathway
get_genes_from_pathway <- function(path_id) {
  tryCatch({
    kg <- KEGGREST::keggGet(paste0("path:", path_id))[[1]]
    if (is.null(kg$GENE)) return(character(0))
    entrez_ids <- kg$GENE[seq(1, length(kg$GENE), by = 2)]
    mapped <- AnnotationDbi::select(org.Hs.eg.db, keys = entrez_ids,
                                    keytype = "ENTREZID", columns = "SYMBOL")
    unique(mapped$SYMBOL[!is.na(mapped$SYMBOL)])
  }, error = function(e) {
    warning(paste("Skipping", path_id, "due to error:", e$message))
    return(character(0))
  })
}

# Collect metabolic genes and remove duplicates
all_genes_list <- map(rel_paths, get_genes_from_pathway)
met_genes <- unique(unlist(all_genes_list))
message("Number of KEGG metabolic genes: ", length(met_genes))

###############################################################################
# Calculate correlations within NPC2 cells for each dataset
###############################################################################

corr_one_dataset <- function(seurat_obj, pathway_col, gene_vec, corr_method = "pearson") {
  md <- seurat_obj@meta.data
  cells_npc2 <- rownames(md)[md$cellstate == "NPC2"]
  
  # Numeric pathway scores aligned to cells
  y <- md[cells_npc2, pathway_col, drop = TRUE]
  if (is.factor(y)) y <- as.character(y)
  y <- suppressWarnings(as.numeric(y))
  
  # Subset expression matrix to NPC2 cells and metabolic genes
  expr <- Seurat::GetAssayData(seurat_obj, layer = "data")
  cells_npc2 <- intersect(cells_npc2, colnames(expr))
  genes <- intersect(gene_vec, rownames(expr))
  X <- expr[genes, cells_npc2, drop = FALSE]
  
  # Calculate per-gene correlations and p-values
  r <- numeric(length(genes)); r[] <- NA_real_
  pv <- numeric(length(genes)); pv[] <- NA_real_
  
  for (i in seq_along(genes)) {
    x <- as.numeric(X[i, ])
    ok <- is.finite(x) & is.finite(y)
    if (sum(ok) >= 3 && sd(x[ok]) > 0 && sd(y[ok]) > 0) {
      tr <- suppressWarnings(stats::cor.test(x[ok], y[ok], method = corr_method))
      r[i] <- unname(tr$estimate)
      pv[i] <- tr$p.value
    }
  }
  tibble(Gene = genes, r = r, p = pv)
}

# Run correlations independently for each dataset
per_ds <- lapply(datasets, function(nm) {
  message("Calculating correlations: ", nm)
  seurat_obj <- get(nm)
  corr_one_dataset(seurat_obj, pathway_col = pathway,
                   gene_vec = met_genes, corr_method = corr_method)
})
names(per_ds) <- datasets

# Retain metabolic genes detected across all datasets
common_genes <- Reduce(intersect, lapply(per_ds, function(df) df$Gene))
per_ds <- lapply(per_ds, function(df) df %>% filter(Gene %in% common_genes))
message("Number of metabolic genes shared across all datasets: ", length(common_genes))

###############################################################################
# Specify ceramide and glycosphingolipid genes
###############################################################################

ceramide_GSL_genes <- c(
  "CERK", "SMPD3", "CERS6", "B4GALNT1", "B3GALNT1", "SGMS1",
  "ASAH1", "ASAH2", "ACER2", "ACER3", "SPHK1", "SPHK2",
  "SGPP1", "SGPL", "GBA", "PLPP1", "PLPP2", "PLPP3", "SPTLC1",
  "KDSR", "DEGS1", "CERS1", "CERS2", "CERS5", "SMPD1", "SMPD2",
  "SMPD4", "ST3GAL4", "ST3GAL2", "B3GALT2", "ST3GAL3", "GCNT2",
  "B4GALT3", "B4GALT2", "GLA", "B3GALNT1", "B4GALNT1", "ST8SIA5",
  "ST3GAL6", "ST3GAL5", "B3GALT1", "B4GAT1", "ST8SIA1", "B4GALT4",
  "NAGA", "B3GNT5", "B4GALT1", "B3GNT2", "UGCG", "HEXB", "HEXA",
  "ST3GAL1", "GLB1", "ST6GALNAC6", "SLC33A1", "A4GALT", "NEU3",
  "NEU4", "PSAP", "GM2A", "A3GAL2", "GBGT1", "B3GALT5", "ST3GALT1",
  "B4GALT6", "B4GALT5", "B3GNT1", "B3GNT3", "B3GNT4", "B3GALT4", "ST8SIA3"
)

genes_of_interest <- c("CERK", "SMPD3", "CERS6", "B4GALNT1", "B3GALNT1")

###############################################################################
# Equal-weight meta-analysis across datasets
###############################################################################

# Combine per-dataset correlations and apply Fisher z-transformation
combined_corr <- bind_rows(per_ds, .id = "Dataset") %>%
  filter(is.finite(r), abs(r) < 1) %>%
  mutate(fisher_z = atanh(r))

# Function to test correlation across datasets
dataset_ttest <- function(z) {
  if (length(z) < 3 || sd(z) == 0) return(NA_real_)
  t.test(z, mu = 0)$p.value
}

# Calculate mean correlation and dataset-level significance
volc_equal <- combined_corr %>%
  group_by(Gene) %>%
  summarise(
    n_datasets = n(),
    mean_r = mean(r),
    mean_z = mean(fisher_z),
    p = dataset_ttest(fisher_z),
    .groups = "drop"
  ) %>%
  filter(n_datasets == length(per_ds)) %>%
  mutate(FDR = p.adjust(p, method = "BH"), neg_log10_p = -log10(p)) %>%
  filter(is.finite(mean_r), is.finite(neg_log10_p))

message("Number of genes retained for equal-weight meta-analysis: ", nrow(volc_equal))

###############################################################################
# Final equal-weight meta-analysis volcano plot
###############################################################################

label_df <- subset(volc_equal, Gene %in% genes_of_interest)

gg_equal <- ggplot(volc_equal, aes(x = mean_r, y = -log10(FDR))) +
  # Grey background points
  geom_point(
    data = subset(volc_equal, !(Gene %in% c(genes_of_interest, ceramide_GSL_genes))),
    color = "grey", alpha = 0.6
  ) +
  # Black points: ceramide/GSL genes
  geom_point(
    data = subset(volc_equal, Gene %in% ceramide_GSL_genes & !(Gene %in% genes_of_interest)),
    color = "black", alpha = 0.8
  ) +
  # Red points: genes of interest
  geom_point(
    data = subset(volc_equal, Gene %in% genes_of_interest),
    color = "red", alpha = 0.9, size = 1.8
  ) +
  # Labels for genes of interest
  ggrepel::geom_text_repel(
    data = label_df, aes(label = Gene), max.overlaps = Inf,
    min.segment.length = 0, seed = 1, box.padding = 0.4, point.padding = 0.3
  ) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "blue") +
  labs(
    title = paste0("Equal-weight dataset correlation | ", pathway, " | NPC2"),
    x = "Mean correlation across datasets (r)",
    y = expression(-log[10](FDR))
  ) +
  theme_minimal()

print(gg_equal)

###############################################################################
# Export final plot as SVG
###############################################################################

ggsave(
  filename = file.path(output_dir, paste0("Equal_weight_meta_analysis_", pathway, "_NPC2.svg")),
  plot = gg_equal, device = "svg", width = 8, height = 6, units = "in"
)