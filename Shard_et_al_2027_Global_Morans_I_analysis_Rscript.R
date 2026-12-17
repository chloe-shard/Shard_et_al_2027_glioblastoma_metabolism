###############################################################
# Spatial auto-correlation (Global Moran's I)
###############################################################

# This script requires the following sections of "Shard_et_al_2027_Spatial_Niche_Characterisation_Rscript" to be run first:

# 1) Library imports, directory settings and spatial tissue loading
# 2) Shared functions for coordinate extraction and CSV export
# 3) Signature annotation of KEGG metabolic pathways (Met_gene_list.csv)

# LISA annotation and adjacency precomputation are not required.

# Spatial neighbourhood distance threshold
lisa_filter_dist <- 10

# Cell-state scores of interest
cellstate_scores <- c("MES2_broad", "MES1_broad", "AC_broad",
                      "OPC_broad", "NPC1_broad", "NPC2_broad")

###############################################################
# Global Moran's I - single tissue analysis
###############################################################

# Select tissue of interest
tissue_name <- "SANTB00367"
seurat_obj <- objects[[tissue_name]]

# Specify metabolic pathways of interest
metabolic_pathways <- c(
  "Pyrimidine_metabolism",
  "Starch_and_sucrose_metabolism",
  "Glycine_serine_and_threonine_metabolism",
  "Biosynthesis_of_unsaturated_fatty_acids",
  "Nicotinate_and_nicotinamide_metabolism",
  "Glycosphingolipid_biosynthesis_lacto_and_neolacto_series"
)

# Identify corresponding metadata columns
metabolic_scores <- paste0(metabolic_pathways, "_avg_Score")
pathway_scores <- intersect(metabolic_scores, colnames(seurat_obj@meta.data))

# Check for missing pathway scores
missing_scores <- setdiff(metabolic_scores, pathway_scores)

if (length(missing_scores)) {
  warning("Missing pathway scores: ", paste(missing_scores, collapse = ", "))
}

if (!length(pathway_scores)) {
  stop("None of the specified metabolic pathway scores are present.")
}

# Calculate Global Moran's I ----

# Extract spatial coordinates and calculate spatial weight matrix
coords <- get_xy(seurat_obj)
w <- getSpatialNeighbors(pos = coords, filterDist = lisa_filter_dist)

summary(rowSums(w))

if (all(rowSums(w) == 0)) {
  stop("No spatial neighbours found.")
}

# Align spatial weight matrix with metadata
metadata <- seurat_obj@meta.data
ids <- intersect(rownames(w), rownames(metadata))
w <- Matrix::Matrix(w[ids, ids, drop = FALSE], sparse = TRUE)

# Calculate Moran's I for each metabolic pathway
morans_results <- lapply(pathway_scores, function(pw) {
  
  x <- setNames(as.numeric(metadata[ids, pw]), ids)
  
  if (any(!is.finite(x)) || is.na(sd(x)) || sd(x) == 0) {
    warning("Invalid expression values: ", pw)
    return(NULL)
  }
  
  moran <- moranTest(x = x, w = w)
  
  data.frame(
    pathway = pw,
    observed = unname(moran["observed"]),
    expected = unname(moran["expected"]),
    sd = unname(moran["sd"]),
    p.value = unname(moran["p.value"])
  )
})

# Combine results and annotate significance
morans_df <- bind_rows(morans_results)

if (!nrow(morans_df)) {
  stop("No valid Global Moran's I results generated.")
}

morans_df <- morans_df %>%
  mutate(
    significant = p.value < 0.05,
    sample = tissue_name,
    pathway = sub("_avg_Score$", "", pathway)
  ) %>%
  arrange(desc(observed))

print(morans_df)

# Export results
write_result(morans_df, paste0(tissue_name, "_Global_Morans_I.csv"))


###############################################################
# Plot Global Moran's I
###############################################################

# Shortened pathway labels
pathway_labels <- c(
  "Pyrimidine_metabolism" = "Pyrimidine",
  "Starch_and_sucrose_metabolism" = "Starch and sucrose",
  "Glycine_serine_and_threonine_metabolism" = "Glycine, serine and threonine",
  "Biosynthesis_of_unsaturated_fatty_acids" = "Biosynthesis of unsaturated fatty acids",
  "Nicotinate_and_nicotinamide_metabolism" = "Nicotinate and nicotinamide",
  "Glycosphingolipid_biosynthesis_lacto_and_neolacto_series" = "GSL biosynthesis lacto and neolacto"
)

# Pathway colours
pathway_colours <- c(
  "Pyrimidine_metabolism" = "#EF786D",
  "Starch_and_sucrose_metabolism" = "#13AFD2",
  "Glycine_serine_and_threonine_metabolism" = "#998ABD",
  "Biosynthesis_of_unsaturated_fatty_acids" = "#50A83F",
  "Nicotinate_and_nicotinamide_metabolism" = "#CF6DA8",
  "Glycosphingolipid_biosynthesis_lacto_and_neolacto_series" = "#C29A32"
)

# Prepare plot data
morans_plot_data <- morans_df %>%
  mutate(
    pathway_label = unname(pathway_labels[pathway]),
    pathway = factor(pathway, levels = rev(pathway))
  )

# Horizontal bar plot
p_morans <- ggplot(morans_plot_data, aes(x = observed, y = pathway, fill = pathway)) +
  geom_col(width = 0.9) +
  geom_text(aes(label = pathway_label), hjust = -0.02, size = 4.5, colour = "black") +
  scale_fill_manual(values = pathway_colours) +
  scale_x_continuous(
    breaks = seq(-1, 1, by = 0.25),
    expand = expansion(mult = c(0.05, 0.05))
  ) +
  coord_cartesian(clip = "off") +
  labs(
    title = tissue_name,
    x = "Global Moran's I",
    y = NULL
  ) +
  theme_classic(base_size = 14) +
  theme(
    legend.position = "none",
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    plot.title = element_text(hjust = 0.5, size = 18),
    axis.title.x = element_text(size = 16),
    plot.margin = margin(10, 280, 10, 10)
  )

print(p_morans)

# Export plot
ggsave(
  file.path(output_dir, paste0(tissue_name, "_Global_Morans_I.svg")),
  plot = p_morans,
  device = svglite::svglite,
  width = 10, height = 4, units = "in"
)

###############################################################
# Global Moran's I - all tissue analysis
###############################################################

# Specify metabolic pathways using the imported metabolic gene list
metabolic_pathways <- colnames(met)
metabolic_scores <- paste0(metabolic_pathways, "_avg_Score")

# Significance threshold
moran_alpha <- 0.05

# Calculate Moran's I across tissues ----

morans_all_results <- list()
for (obj_name in names(objects)) {
  message("Processing: ", obj_name)
  seurat_obj <- objects[[obj_name]]
  metadata <- seurat_obj@meta.data
  pathway_scores <- intersect(metabolic_scores, colnames(metadata))
  cell_signatures <- intersect(cellstate_scores, colnames(metadata))
  features <- unique(c(pathway_scores, cell_signatures))
  if (!length(features)) next
  coords <- get_xy(seurat_obj)
  w <- getSpatialNeighbors(pos = coords, filterDist = lisa_filter_dist)
  if (all(rowSums(w) == 0)) {
    warning("No neighbours found for ", obj_name)
    next
  }
  ids <- intersect(rownames(w), rownames(metadata))
  w <- Matrix::Matrix(w[ids, ids, drop = FALSE], sparse = TRUE)
  
  # Calculate Global Moran's I for each feature
  morans_results <- lapply(features, function(feature) {
    x <- setNames(as.numeric(metadata[ids, feature]), ids)
    if (any(!is.finite(x)) || is.na(sd(x)) || sd(x) == 0) {
      warning("Invalid expression values: ", obj_name, " | ", feature)
      return(NULL)
    }
    moran <- moranTest(x = x, w = w)
    data.frame(
      feature = feature,
      feature_type = ifelse(feature %in% cell_signatures, "Cellstate", "Pathway"),
      observed = unname(moran["observed"]),
      expected = unname(moran["expected"]),
      sd = unname(moran["sd"]),
      p.value = unname(moran["p.value"]),
      sample = obj_name
    )
  })
  morans_all_results[[obj_name]] <- bind_rows(morans_results)
  message("Completed: ", obj_name)
}

# Combine results
combined_morans_results <- bind_rows(morans_all_results)
if (!nrow(combined_morans_results)) {
  stop("No valid Global Moran's I results generated.")
}

combined_morans_results <- combined_morans_results %>%
  mutate(significant = p.value < moran_alpha)


###############################################################
# Separate pathway and cell-state results
###############################################################

# Metabolic pathway results
combined_morans_df <- combined_morans_results %>%
  filter(feature_type == "Pathway") %>%
  select(-feature_type) %>%
  rename(pathway = feature)

# Cell-state results
combined_morans_cellstate_df <- combined_morans_results %>%
  filter(feature_type == "Cellstate") %>%
  select(-feature_type) %>%
  rename(cell_signature = feature)

###############################################################
# Summarise Global Moran's I results
###############################################################

# Function to summarise results across tissues
summarise_morans <- function(results, feature_column) {
  results %>%
    group_by(.data[[feature_column]]) %>%
    summarise(
      mean_observed = mean(observed, na.rm = TRUE),
      N_Tissues = sum(!is.na(observed)),
      SEM = sd(observed, na.rm = TRUE) / sqrt(N_Tissues),
      proportion_over_0.5 = mean(observed > 0.5, na.rm = TRUE) * 100,
      mean_p_value = mean(p.value, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    arrange(desc(mean_observed)) %>%
    mutate(
      p_value_bin = cut(
        mean_p_value,
        breaks = c(-Inf, 1e-10, 1e-6, 1e-4, 0.01, 0.05, Inf),
        labels = c("≤ 1e-10", "1e-10–1e-6", "1e-6–1e-4",
                   "1e-4–1e-2", "0.01–0.05", "> 0.05"),
        right = TRUE
      )
    )
}

# Summarise metabolic pathways
average_morans_pathway_df <- summarise_morans(combined_morans_df, "pathway")

# Summarise cell states
average_morans_cellstate_df <- summarise_morans(combined_morans_cellstate_df, "cell_signature")

# Export summary results
write_result(average_morans_pathway_df, "Average_morans_metabolic_pathway_df.csv")
write_result(average_morans_cellstate_df, "Average_morans_cellstate_df.csv")


###############################################################
# Plot average Global Moran's I across malignant cell states
###############################################################

# Specify cell-state colours
cellstate_colours <- c(
  "MES2" = "#998ABD",
  "MES1" = "#13AFD2",
  "AC"   = "#CF6DA8",
  "OPC"  = "#50A83F",
  "NPC2" = "#C29A32",
  "NPC1" = "#EF786D"
)

# Prepare plotting data
morans_cellstate_plot_data <- average_morans_cellstate_df %>%
  mutate(cellstate = sub("_broad$", "", cell_signature)) %>%
  arrange(desc(mean_observed)) %>%
  mutate(cellstate = factor(cellstate, levels = rev(cellstate)))

# Horizontal bar plot with SEM
p_morans_cellstates <- ggplot(
  morans_cellstate_plot_data,
  aes(x = mean_observed, y = cellstate, fill = cellstate)
) +
  geom_col(width = 0.85) +
  geom_errorbar(
    aes(xmin = mean_observed - SEM, xmax = mean_observed + SEM),
    orientation = "y", width = 0.25, linewidth = 0.6, colour = "black"
  ) +
  scale_fill_manual(values = cellstate_colours) +
  scale_x_continuous(
    breaks = seq(0, 1, by = 0.25),
    expand = expansion(mult = c(0, 0.05))
  ) +
  labs(x = expression("Global Moran's " * italic(I)), y = NULL) +
  theme_classic(base_size = 16) +
  theme(
    legend.position = "none",
    axis.text = element_text(colour = "black"),
    axis.text.y = element_text(size = 16),
    axis.title.x = element_text(size = 16)
  )

print(p_morans_cellstates)

# Export plot
ggsave(
  file.path(output_dir, "Average_Global_Morans_I_cellstates.svg"),
  plot = p_morans_cellstates,
  device = svglite::svglite,
  width = 4.5, height = 3.5, units = "in"
)
