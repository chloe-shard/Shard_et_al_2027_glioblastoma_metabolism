###############################################################
# Line profile analysis
###############################################################

# Libraries ----
library(Seurat)
library(ggplot2)
library(dplyr)
library(patchwork)
library(scales)
library(tidyr)

output_dir <- "Path_to_file"

# Select Seurat object
seurat_obj <- T260

# Specify spatial bin of interest
axis_pick <- "x" # "x" = vertical slice; "y" = horizontal slice
n_bins <- 55
bin_pick <- 31

# Genes of interest (NULL if not required)
genes_of_interest <- c("LDHA", "LDHB", "SLC2A1")

# Metadata signatures of interest (NULL if not required)
# Note signature annotations can be added using:"Shard_et_al_2027_Spatial_Niche_Characterisation_Rscript"
metadata_scores <- c(
  "Glycolysis_Gluconeogenesis_avg_Score",
  "Oxidative_phosphorylation_avg_Score"
)

# Distance between adjacent spot centres in microns
spot_spacing_um <- 100

# Check spatial pattern of features of interest
SpatialFeaturePlot(seurat_obj, features = c(genes_of_interest, metadata_scores), pt.size.factor = 30) 

############################################################
# Select bisecting axis
############################################################

# Extract spatial coordinates and align to spot barcodes
coords <- seurat_obj@images[[1]]@coordinates
coords <- coords[Cells(seurat_obj), , drop = FALSE]

# Select coordinate axis and metadata column
if (axis_pick == "x") {
  axis_coords <- coords$imagecol
  slice_col <- "vertical_slice"
} else if (axis_pick == "y") {
  axis_coords <- coords$imagerow
  slice_col <- "horizontal_slice"
} else {
  stop("axis_pick must be 'x' or 'y'")
}

# Divide spatial coordinates into equal-width bins
bins <- cut(axis_coords, breaks = n_bins, labels = FALSE)
names(bins) <- rownames(coords)

# Add slice annotations to metadata
seurat_obj[[slice_col]] <- factor(bins[Cells(seurat_obj)])

# Plot all spatial bins
SpatialDimPlot(seurat_obj, group.by = slice_col, pt.size.factor = 80) +
  ggplot2::scale_fill_viridis_d()

# Check that the selected bin contains spots
if (!bin_pick %in% bins) {
  stop("Selected bin does not contain any spots.")
}

# Highlight selected spatial bin
seurat_obj$bin_highlight <- ifelse(
  bins[Cells(seurat_obj)] == bin_pick, "TARGET", "OTHER"
)

SpatialDimPlot(seurat_obj, group.by = "bin_highlight", pt.size.factor = 40) +
  ggplot2::scale_fill_manual(values = c("OTHER" = "grey80", "TARGET" = "#E41A1C")) +
  ggplot2::theme(legend.position = "none")


############################################################
# Quantify genes or signatures along the chosen slice
############################################################

# Calculate scaling factor based on nearest-neighbour distance
dmat <- as.matrix(dist(coords[, c("imagecol", "imagerow")]))
diag(dmat) <- Inf

nn <- apply(dmat, 1, min)
scaling_factor <- median(nn)

# Build coordinate dataframe
df <- data.frame(
  spot_id = rownames(coords),
  x = coords$imagecol,
  y = coords$imagerow,
  slice = bins[rownames(coords)]
)

df$in_line <- ifelse(df$slice == bin_pick, "selected", "other")
selected_spots <- df$spot_id[df$in_line == "selected"]


# PANEL A — SPATIAL SLICE ----

p1 <- SpatialDimPlot(
  object = seurat_obj,
  group.by = "bin_highlight",
  pt.size.factor = 50
) +
  scale_fill_manual(values = c("OTHER" = "grey80", "TARGET" = "#E41A1C")) +
  ggtitle(paste("Slice", bin_pick, "on", axis_pick, "-axis")) +
  theme(legend.position = "none")


# EXTRACT GENES OR METADATA ----

expr_long_list <- list()

# Genes
if (!is.null(genes_of_interest)) {
  present_genes <- intersect(genes_of_interest, rownames(seurat_obj))
  if (length(present_genes) == 0) {
    stop("None of the specified genes are present in the Seurat object.")}
  expr_mat <- GetAssayData(seurat_obj, layer = "data")[
    present_genes, Cells(seurat_obj), drop = FALSE]
  df_expr_gene <- cbind(
    spot_id = colnames(expr_mat),
    as.data.frame(t(as.matrix(expr_mat)))) %>%
    pivot_longer(
      cols = all_of(present_genes),
      names_to = "feature",
      values_to = "expression")
  expr_long_list[["genes"]] <- df_expr_gene
}

# Metadata
if (!is.null(metadata_scores)) {
  present_meta <- intersect(metadata_scores, colnames(seurat_obj@meta.data))
  if (length(present_meta) == 0) {
    stop("None of the specified metadata columns are present in the Seurat object.")}
  df_expr_meta <- data.frame(
    spot_id = Cells(seurat_obj),
    seurat_obj@meta.data[Cells(seurat_obj), present_meta, drop = FALSE]) %>%
    pivot_longer(
      cols = all_of(present_meta),
      names_to = "feature",
      values_to = "expression")
  expr_long_list[["metadata"]] <- df_expr_meta
}

df_expr_all <- bind_rows(expr_long_list)

# Merge expression with selected slice
df_line <- df %>%
  filter(in_line == "selected") %>%
  left_join(df_expr_all, by = "spot_id")

# Convert profile coordinates to microns
df_line$profile_coord <- if (axis_pick == "x") {
  df_line$y / scaling_factor * spot_spacing_um
} else {
  df_line$x / scaling_factor * spot_spacing_um
}

# Z-score each feature across spots within the selected slice
df_line <- df_line %>%
  group_by(feature) %>%
  mutate(expression_z = as.numeric(scale(expression))) %>%
  ungroup()


# PANEL B — PROFILE PLOT ----

p2 <- ggplot(df_line, aes(x = profile_coord, y = expression_z, colour = feature)) +
  geom_smooth(method = "loess", se = FALSE, linewidth = 1) +
  theme_minimal() +
  labs(
    title = paste("Z-scored feature profiles across slice", bin_pick),
    x = paste(ifelse(axis_pick == "x", "Y", "X"), "position (µm)"),
    y = "Z-score expression"
  )

# Combine panels
combined_plot <- p1 + p2

# Export combined plot as SVG
ggsave(
  filename = file.path(output_dir, paste0("Spatial_slice_", axis_pick, "_", bin_pick, ".svg")),
  plot = combined_plot,
  device = svglite::svglite,
  width = 12, height = 6, units = "in"
)
