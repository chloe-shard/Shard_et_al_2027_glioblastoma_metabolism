###############################################################
# Radial expression profiling from hypoxic regions
###############################################################

# This script requires the following sections of
# "Shard_et_al_2027_Spatial_Niche_Characterisation_Rscript"
# to be run first:
#
# 1) Library imports, directory settings and spatial tissue loading
# 2) Shared functions for coordinate extraction and CSV export
# 3) Manually curated cell-state niche mapping (niche_sample_mapping)
# 4) Signature annotation of all KEGG metabolic pathways and hypoxia
# 5) LISA annotation of Hypoxia_avg_Score
#
# Adjacency precomputation and aggregation analysis are not required.

###############################################################
# METABOLIC PATHWAY EXPRESSION VS DISTANCE TO HYPOXIA
###############################################################

#Tissues with Hypoxia aggregation score > 0.67 (or write NULL to run on all tissues)
selected_tissues <- c("T242","T243","T248","T255","T259","T260","T265","T266","T269","T275",
                      "T334","GBM_ZH881inf","GBM_ZH916bulk","GBM_ZH916T1",
                      "GBM_ZH1007inf","GBM_ZH1019inf","GBM_ZH1019T1",
                      "GBM_ZH8811Abulk","GBM_ZH8811Bbulk","GBM_ZH8812bulk",
                      "SANTB00204","SANTB00216","SANTB00367","SANTB00510",
                      "SANTB00345","SANTB00468","SANTB00544","SANTB00623")

tissues_to_process <- if (is.null(selected_tissues)) {
  names(objects)
} else {
  intersect(selected_tissues, names(objects))
}

# Hypoxia LISA annotation
hypoxia_column <- "Hypoxia_avg_Score_LISA_cat"
hypoxia_label <- "High-High"

# Distance between adjacent spot centres in microns
spot_spacing_um <- 100

# Specify pathway to resume analysis from
# NULL = calculate all pathways
start_from_pathway <- NULL

# Extract metabolic pathway names from imported gene list
metabolic_pathways <- gsub(" ", "_", colnames(met))
pathway_names <- metabolic_pathways

if (!is.null(start_from_pathway)) {
  start_index <- match(start_from_pathway, pathway_names)
  if (is.na(start_index)) stop("start_from_pathway not found in metabolic pathway names.")
  pathway_names <- pathway_names[start_index:length(pathway_names)]
}

###############################################################
# PRECOMPUTE RADIAL DISTANCES FROM HYPOXIA HIGH-HIGH SPOTS
###############################################################

# Calculate distance-bin membership once per tissue
# Each hypoxia High-High spot is used as a reference centre

calculate_hypoxia_distances <- function(spatial_obj, hypoxia_column, hypoxia_label) {
  metadata <- spatial_obj@meta.data
  if (!hypoxia_column %in% colnames(metadata)) {
    stop("Missing annotation: ", hypoxia_column)}
  coords <- get_xy(spatial_obj)
  positive_spots <- rownames(metadata)[
    !is.na(metadata[[hypoxia_column]]) &
      metadata[[hypoxia_column]] == hypoxia_label]
  positive_spots <- intersect(positive_spots, rownames(coords))
  if (!length(positive_spots)) {
    stop("No hypoxia High-High spots found.") }
  coords <- as.matrix(coords)
  distance_results <- lapply(positive_spots, function(spot) {
    spot_coords <- coords[spot, , drop = FALSE]
    distances <- sqrt(rowSums(sweep(coords, 2, as.numeric(spot_coords), "-")^2))
    min_distance <- min(distances[distances > 0], na.rm = TRUE)
    if (!is.finite(min_distance)) return(NULL)
    normalized_distances <- distances / min_distance
    data.frame(
      SpotID = rownames(coords),
      Distance = normalized_distances)})
  distance_df <- bind_rows(distance_results)
  if (!nrow(distance_df)) return(NULL)
  max_distance <- max(distance_df$Distance, na.rm = TRUE)
  distance_breaks <- seq(1, max_distance, by = 1)
  if (length(distance_breaks) < 2) return(NULL)
  distance_df$DistanceBin <- cut(distance_df$Distance,
                                 breaks = distance_breaks,
                                 include.lowest = TRUE)
  distance_df <- distance_df %>%
    filter(!is.na(DistanceBin))
  distance_df %>%
    count(SpotID, DistanceBin, name = "Frequency")
}

# Calculate and cache hypoxia distances
hypoxia_distance_cache <- list()
for (id in tissues_to_process) {
  message("Calculating hypoxia distances: ", id)
  hypoxia_distance_cache[[id]] <- tryCatch(
    calculate_hypoxia_distances(objects[[id]], hypoxia_column, hypoxia_label),
    error = function(e) {
      warning(id, ": ", e$message)
      NULL
    }
  )
}

# Retain tissues with valid radial distance information
tissues_to_process <- names(hypoxia_distance_cache)[
  vapply(hypoxia_distance_cache, function(x) !is.null(x) && nrow(x) > 0,
         logical(1))]
if (!length(tissues_to_process)) {
  stop("No tissues with valid hypoxia High-High distance information.")
}

print(tissues_to_process)

###############################################################
# CALCULATE METABOLIC PATHWAY DISTANCE PROFILES
###############################################################

# Min-max normalisation
minmax_normalize <- function(x) {
  valid <- is.finite(x)
  output <- rep(NA_real_, length(x))
  if (!any(valid)) return(output)
  min_val <- min(x[valid])
  max_val <- max(x[valid])
  if (max_val == min_val) return(output)
  output[valid] <- (x[valid] - min_val) / (max_val - min_val)
  output
}

# Calculate mean signature expression per radial distance bin
calculate_distance_vs_score <- function(spatial_obj, distance_df, score_column) {
  if (!score_column %in% colnames(spatial_obj@meta.data)) {
    stop("Missing score: ", score_column)
  }
  distance_df$Score <- spatial_obj@meta.data[distance_df$SpotID, score_column]
  avg_scores <- distance_df %>%
    filter(!is.na(Score)) %>%
    group_by(DistanceBin) %>%
    summarise(Score = weighted.mean(Score, Frequency), .groups = "drop")
  avg_scores$Score <- minmax_normalize(avg_scores$Score)
  avg_scores
}

# Process each metabolic pathway
all_distance_results <- list()
for (pathway in pathway_names) {
  message("Processing pathway: ", pathway)
  score_column <- paste0(pathway, "_avg_Score")
  pathway_results <- list()
  for (id in tissues_to_process) {
    message("  Processing tissue: ", id)
    obj <- objects[[id]]
    distance_df <- hypoxia_distance_cache[[id]]
    if (is.null(distance_df)) next
    if (!score_column %in% colnames(obj@meta.data)) {
      warning("Missing score: ", id, " | ", score_column)
      next
    }
    result_df <- calculate_distance_vs_score(obj, distance_df, score_column)
    if (!nrow(result_df)) next
    result_df$Tissue <- id
    pathway_results[[id]] <- result_df
  }
  if (length(pathway_results)) {
    combined_df <- bind_rows(pathway_results)
    # Export individual pathway results
    write_result(combined_df, paste0(pathway, "_distance_score_normalized.csv"))
    combined_df$Pathway <- pathway
    all_distance_results[[pathway]] <- combined_df
  }
}

# Combine results across pathways and tissues
all_distance_data <- bind_rows(all_distance_results)
if (!nrow(all_distance_data)) {
  stop("No valid metabolic pathway distance profiles generated.")
}

###############################################################
# AVERAGE METABOLIC PATHWAY DISTANCE PROFILES
###############################################################

# Maximum distance to include
max_distance_um <- 3500

# Prepare distance profiles
all_data <- all_distance_data %>%
  filter(Tissue %in% tissues_to_process) %>%
  mutate(Distance_um = as.numeric(sub("^[\\[(](\\d+),.*", "\\1", DistanceBin)) *
           spot_spacing_um) %>%
  filter(Distance_um <= max_distance_um) %>%
  group_by(Pathway) %>%
  mutate(Score = minmax_normalize(Score)) %>%
  ungroup()

# Calculate average score per distance bin across tissues
average_scores <- all_data %>%
  group_by(Pathway, DistanceBin, Distance_um) %>%
  summarise(Average_Score = mean(Score, na.rm = TRUE), .groups = "drop")

print(average_scores)

###############################################################
# HEATMAP OF AVERAGE METABOLIC PATHWAY DISTANCE PROFILES
###############################################################

# Convert to wide format
heatmap_data <- average_scores %>%
  select(Pathway, Distance_um, Average_Score) %>%
  pivot_wider(names_from = Distance_um, values_from = Average_Score)

# Convert to matrix
heatmap_matrix <- as.matrix(heatmap_data[, -1])
rownames(heatmap_matrix) <- heatmap_data$Pathway

# Order distance bins numerically
heatmap_matrix <- heatmap_matrix[, order(as.numeric(colnames(heatmap_matrix))), drop = FALSE]

# Identify distance of maximum average score per pathway
max_score_distance <- average_scores %>%
  group_by(Pathway) %>%
  slice_max(order_by = Average_Score, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  select(Pathway, Distance_um)

# Order pathways by distance of maximum expression
pathway_order <- max_score_distance %>%
  arrange(Distance_um) %>%
  pull(Pathway)

heatmap_matrix_ordered <- heatmap_matrix[pathway_order, , drop = FALSE]

# Export heatmap data
heatmap_df <- as.data.frame(heatmap_matrix_ordered)
heatmap_df$Pathway <- rownames(heatmap_matrix_ordered)
heatmap_df <- heatmap_df %>% select(Pathway, everything())

write_result(heatmap_df, "heatmap_data_average_scores.csv")


###############################################################
# MALIGNANT CELL STATES VS DISTANCE TO HYPOXIA
###############################################################

# Specify malignant cell-state scores
cellstate_scores <- c("MES2_broad", "MES1_broad", "AC_broad",
                      "OPC_broad", "NPC1_broad", "NPC2_broad")

# Process each malignant cell state
all_cellstate_distance_results <- list()
for (cellstate in cellstate_scores) {
  message("Processing cell state: ", cellstate)
  cellstate_results <- list()
  # Select tissues from the manually curated cell-state niche cohort
  niche <- paste0(cellstate, "_LISA_cat")
  eligible_tissues <- intersect(tissues_to_process, niche_sample_mapping[[niche]])
  message("  Number of eligible tissues: ", length(eligible_tissues))
  for (id in eligible_tissues) {
    message("  Processing tissue: ", id)
    obj <- objects[[id]]
    distance_df <- hypoxia_distance_cache[[id]]
    if (is.null(distance_df)) next
    if (!cellstate %in% colnames(obj@meta.data)) {
      warning("Missing score: ", id, " | ", cellstate)
      next
    }
    result_df <- calculate_distance_vs_score(obj, distance_df, cellstate)
    if (!nrow(result_df)) next
    result_df$Tissue <- id
    cellstate_results[[id]] <- result_df
  }
  if (length(cellstate_results)) {
    combined_df <- bind_rows(cellstate_results)
    write_result(combined_df, paste0(cellstate, "_distance_score_normalized.csv"))
    combined_df$Cellstate <- sub("_broad$", "", cellstate)
    all_cellstate_distance_results[[cellstate]] <- combined_df
  }
}

# Combine results across cell states and tissues
all_cellstate_distance_data <- bind_rows(all_cellstate_distance_results)

if (!nrow(all_cellstate_distance_data)) {
  stop("No valid malignant cell-state distance profiles generated.")
}

write_result(all_cellstate_distance_data, "All_cellstates_distance_score_normalized.csv")

###############################################################
# AVERAGE MALIGNANT CELL-STATE DISTANCE PROFILES
###############################################################

# Maximum distance to include
max_distance_um <- 3500

# Prepare distance profiles
cellstate_distance_data <- all_cellstate_distance_data %>%
  filter(Tissue %in% tissues_to_process) %>%
  mutate(Distance_um = as.numeric(sub("^[\\[(](\\d+),.*", "\\1", DistanceBin)) *
           spot_spacing_um) %>%
  filter(Distance_um <= max_distance_um) %>%
  group_by(Cellstate) %>%
  mutate(Score = minmax_normalize(Score)) %>%
  ungroup()

# Calculate average cell-state scores per distance bin across tissues
average_cellstate_scores <- cellstate_distance_data %>%
  group_by(Cellstate, DistanceBin, Distance_um) %>%
  summarise(
    N_Tissues = sum(!is.na(Score)),
    Average_Score = mean(Score, na.rm = TRUE),
    SD = sd(Score, na.rm = TRUE),
    SEM = SD / sqrt(N_Tissues),
    .groups = "drop"
  )

print(average_cellstate_scores)

###############################################################
# EXPORT HEATMAP-FORMATTED CELL-STATE DATA
###############################################################

# Specify cell-state order
cellstate_order <- c("MES2", "MES1", "AC", "OPC", "NPC1", "NPC2")

# Convert to wide format
cellstate_heatmap_data <- average_cellstate_scores %>%
  select(Cellstate, Distance_um, Average_Score) %>%
  pivot_wider(names_from = Distance_um, values_from = Average_Score)

# Convert to matrix
cellstate_heatmap_matrix <- as.matrix(cellstate_heatmap_data[, -1])
rownames(cellstate_heatmap_matrix) <- cellstate_heatmap_data$Cellstate

# Order distance bins numerically
cellstate_heatmap_matrix <- cellstate_heatmap_matrix[,
                                                     order(as.numeric(colnames(cellstate_heatmap_matrix))), drop = FALSE]

# Apply cell-state order
cellstate_order <- intersect(cellstate_order, rownames(cellstate_heatmap_matrix))
cellstate_heatmap_matrix <- cellstate_heatmap_matrix[cellstate_order, , drop = FALSE]

# Export heatmap-formatted data
cellstate_heatmap_df <- as.data.frame(cellstate_heatmap_matrix)
cellstate_heatmap_df$Cellstate <- rownames(cellstate_heatmap_matrix)
cellstate_heatmap_df <- cellstate_heatmap_df %>% select(Cellstate, everything())

write_result(cellstate_heatmap_df, "heatmap_data_average_cellstate_scores.csv")