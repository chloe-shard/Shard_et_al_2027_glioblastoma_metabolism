###############################################################################
#Spatial decay of metabolic pathways
###############################################################################

# This script requires the following sections of "Shard_et_al_2027_Spatial_Niche_Characterisation_Rscript" to be run first:

# 1) Library imports, directory settings and spatial tissue loading
# 2) Shared functions for coordinate extraction, dataset mapping and CSV export
# 3) Signature annotation of all KEGG metabolic pathways (Met_gene_list.csv)

#  LISA annotation and adjacency precomputation are not required.

# Libraries ----
library(svglite)

###############################################################################
# Individual tissue analysis selection
###############################################################################
selected_tissue <- "SANTB00367"

selected_pathways <- c(
  "Starch_and_sucrose_metabolism",
  "Biosynthesis_of_unsaturated_fatty_acids",
  "Nicotinate_and_nicotinamide_metabolism",
  "Glycosphingolipid_biosynthesis__lacto_and_neolacto_series",
  "Pyrimidine_metabolism",
  "Glycine_serine_and_threonine_metabolism"
)

###############################################################################
# Analysis parameters
###############################################################################
rvals <- seq(300, 11000, by = 100)

origin_quantile <- 0.9
drop_value <- 0.1
min_centres <- 5L

# Standard Visium centre-to-centre spot spacing (microns)
spot_spacing_um <- 100

# Number of centres processed per block
centre_block_size <- 100L

# Identify metabolic pathways
if (!exists("objects") || !length(objects)) {
  stop("Run the master script to load Seurat objects first.")
}

if (!exists("metabolic_sig_list") || !exists("sig_list")) {
  stop("Run master SIGNATURE ANNOTATION with calculate_all_metabolic_pathways = TRUE.")
}

master_pathways <- intersect(names(metabolic_sig_list)[lengths(metabolic_sig_list) > 0], names(sig_list))

# Preserve original decay pathway names in selections, results and plots.
# The master retains punctuation in its pathway metadata names.
all_pathways <- gsub("[,\\-/()]", "", master_pathways, perl = TRUE)

if (!length(all_pathways) || anyDuplicated(all_pathways)) {
  stop("No metabolic pathways or duplicate pathway names after cleaning.")
}

pathway_score_columns <- setNames(paste0(master_pathways, "_avg_Score"), all_pathways)

for (id in names(objects)) {
  missing_scores <- setdiff(unname(pathway_score_columns), colnames(objects[[id]]@meta.data))
  if (length(missing_scores)) {
    stop("Missing master pathway metadata in ", id, ": ",
         paste(missing_scores, collapse = ", "),
         ". Run master SIGNATURE ANNOTATION for all loaded tissues.")
  }
}

message("Total metabolic pathways: ", length(all_pathways))
message("Total tissues loaded: ", length(objects))

###############################################################################
# Spatial decay analysis functions
###############################################################################
# Precompute spatial distances for a tissue
prepare_spatial_cache <- function(obj,
                                  spot_spacing_um = 100) {
  coords <- get_xy(obj)
  spot_ids <- intersect(rownames(coords), rownames(obj@meta.data))
  coords <- as.matrix(coords[spot_ids, , drop = FALSE])
  if (length(spot_ids) < 2L) {
    stop("Fewer than two spatial spots.")
  }
  if (any(!is.finite(coords))) {
    stop("Non-finite spatial coordinates detected.")
  }
  dmat <- as.matrix(dist(coords))
  
  # Infer typical nearest-neighbour spacing
  diag(dmat) <- Inf
  nn <- apply(dmat, 1, min)
  scaling_factor <- median(nn)
  if (!is.finite(scaling_factor) || scaling_factor <= 0) {
    stop("Cannot infer spatial spot spacing.")
  }
  
  # Restore diagonal so origin spots are included
  diag(dmat) <- 0
  dmat <- dmat / scaling_factor * spot_spacing_um
  coords_um <- coords / scaling_factor * spot_spacing_um
  message("Spatial cache: ", length(spot_ids), " spots; scaling factor = ", signif(scaling_factor, 5))
  return(list(spot_ids = spot_ids, coords_um = coords_um, distance_matrix = dmat, scaling_factor = scaling_factor))
}

# Drop-radius function
find_drop_radius <- function(r, values, drop = 0.1) {
  if (all(is.na(values))) {
    return(NA_real_)
  }
  threshold <- max(values, na.rm = TRUE) - drop
  idx <- which(values <= threshold)[1]
  if (is.na(idx)) {
    return(NA_real_)
  }
  return(r[idx])
}

# multi-pathway spatial enrichment calculation
compute_metabolic_enrichment <- function(
    obj,
    spatial_cache,
    pathways,
    rvals,
    origin_quantile = 0.9,
    min_centres = 5L,
    drop_value = 0.1,
    centre_block_size = 100L) {
  spot_ids <- spatial_cache$spot_ids
  dmat <- spatial_cache$distance_matrix
  n_spots <- length(spot_ids)
  n_pathways <- length(pathways)
  n_radii <- length(rvals)
  expr_mat <- matrix(NA_real_, nrow = n_spots, ncol = n_pathways, dimnames = list(spot_ids, pathways))
  expr_cols <- unname(pathway_score_columns[pathways])
  available <- expr_cols %in% colnames(obj@meta.data)
  if (any(available)) {
    expr_mat[, available] <- as.matrix(obj@meta.data[spot_ids, expr_cols[available], drop = FALSE])
  }
  
  # Global pathway intensity (lambda)
  lambda <- colMeans(expr_mat, na.rm = TRUE)
  
  # Identify origin spots for each pathway
  centre_mask <- matrix(FALSE, nrow = n_spots, ncol = n_pathways, dimnames = list(spot_ids, pathways))
  thresholds <- rep(NA_real_, n_pathways)
  status <- rep("eligible", n_pathways)
  for (j in seq_len(n_pathways)) {
    x <- expr_mat[, j]
    if (!any(!is.na(x))) {
      status[j] <- "missing_pathway_scores"
      next
    }
    if (!is.finite(lambda[j]) || lambda[j] == 0) {
      status[j] <- "invalid_global_mean"
      next
    }
    thresholds[j] <- quantile(x, probs = origin_quantile, na.rm = TRUE)
    centre_idx <- which(x >= thresholds[j])
    centre_mask[centre_idx, j] <- TRUE
    if (length(centre_idx) < min_centres) {
      status[j] <- "insufficient_centres"
    }
  }
  n_centres <- colSums(centre_mask)
  eligible <- which(status == "eligible")
  unique_centres <- which(rowSums(centre_mask[, eligible, drop = FALSE]) > 0)
  
  # Initialise matrices for accumulating enrichment statistics
  sum_enrichment <- matrix(0, nrow = n_radii, ncol = n_pathways, dimnames = list(rvals, pathways))
  sum_squared_enrichment <- sum_enrichment
  valid_centre_counts <- sum_enrichment
  
  # Calculate cumulative expression sums per origin spot
  message("Eligible pathways: ", length(eligible), "/", n_pathways, "; unique origin spots: ", length(unique_centres))
  if (length(unique_centres) > 0) {
    block_starts <- seq(1L, length(unique_centres), by = centre_block_size)
    for (b in seq_along(block_starts)) {
      start_idx <- block_starts[b]
      end_idx <- min(start_idx + centre_block_size - 1L, length(unique_centres))
      block_centres <- unique_centres[start_idx:end_idx]
      message("  Spatial block ", b, "/", length(block_starts), " (centres ", start_idx, "-", end_idx, ")")
      for (centre in block_centres) {
        relevant_pathways <- eligible[centre_mask[centre, eligible]]
        if (!length(relevant_pathways)) {
          next
        }
        local_spots <- which(dmat[centre,] <= max(rvals))
        spot_order <- local_spots[order(dmat[centre, local_spots])]
        sorted_distances <- dmat[centre, spot_order]
        radius_endpoints <- findInterval(rvals, sorted_distances)
        local_expr <- expr_mat[spot_order, relevant_pathways, drop = FALSE]
        valid_expr <- !is.na(local_expr)
        
        # Replace missing expression with zero for summation
        # Missing values are excluded from the denominator
        local_expr[!valid_expr] <- 0
        cumulative_expr <- apply(local_expr, 2, cumsum)
        cumulative_expr <- matrix(cumulative_expr, nrow = length(spot_order), ncol = length(relevant_pathways))
        cumulative_n <- apply(valid_expr, 2, cumsum)
        cumulative_n <- matrix(cumulative_n, nrow = length(spot_order), ncol = length(relevant_pathways))
        cumulative_expr <- rbind(0, cumulative_expr)
        cumulative_n <- rbind(0, cumulative_n)
        local_sum <- cumulative_expr[radius_endpoints + 1L, , drop = FALSE]
        local_n <- cumulative_n[radius_endpoints + 1L, , drop = FALSE]
        delta <- local_sum / local_n
        delta[local_n == 0] <- NA_real_
        
        # Local/global enrichment (delta / lambda)
        delta_lambda <- sweep(delta, 2, lambda[relevant_pathways], FUN = "/")
        valid_enrichment <- is.finite(delta_lambda)
        delta_lambda[!valid_enrichment] <- 0
        sum_enrichment[, relevant_pathways] <-
          sum_enrichment[, relevant_pathways, drop = FALSE] +
          delta_lambda
        sum_squared_enrichment[, relevant_pathways] <-
          sum_squared_enrichment[, relevant_pathways, drop = FALSE] +
          delta_lambda^2
        valid_centre_counts[, relevant_pathways] <-
          valid_centre_counts[, relevant_pathways, drop = FALSE] +
          valid_enrichment
      }
    }
  }
  
  # Calculate mean and SD of enrichment across origin spots
  mean_enrichment <- sum_enrichment / valid_centre_counts
  mean_enrichment[valid_centre_counts == 0] <- NA_real_
  variance_enrichment <- (sum_squared_enrichment - sum_enrichment^2 / valid_centre_counts) / (valid_centre_counts - 1)
  
  # Protect against small negative floating-point errors
  variance_enrichment[is.finite(variance_enrichment) & variance_enrichment < 0] <- 0
  variance_enrichment[valid_centre_counts < 2] <- NA_real_
  sd_enrichment <- sqrt(variance_enrichment)
  results <- setNames(vector("list", n_pathways), pathways)
  for (j in seq_len(n_pathways)) {
    results[[j]] <- data.frame(
      r = rvals,
      lambda = lambda[j],
      mean_delta = mean_enrichment[, j] * lambda[j],
      mean_delta_over_lambda = mean_enrichment[, j],
      sd_delta_over_lambda = sd_enrichment[, j],
      n_centres = n_centres[j],
      n_valid_centres = valid_centre_counts[, j]
    )
  }
  wide_df <- data.frame(r = rvals)
  for (p in pathways) {
    wide_df[[p]] <- results[[p]]$mean_delta_over_lambda
  }
  
  # Calculate drop radii
  drop_tbl <- bind_rows(
    lapply(seq_along(pathways), function(j) {
      p <- pathways[j]
      values <- results[[p]]$mean_delta_over_lambda
      max_delta <- if (all(is.na(values))) {
        NA_real_
      } else {
        max(values, na.rm = TRUE)
      }
      drop_radius <- find_drop_radius(r = rvals, values = values, drop = drop_value)
      pathway_status <- status[j]
      if (pathway_status == "eligible") {
        if (all(is.na(values))) {
          pathway_status <- "no_valid_enrichment"
        } else if (is.na(drop_radius)) {
          pathway_status <- "drop_not_reached"
        } else {
          pathway_status <- "drop_detected"
        }
      }
      data.frame(
        pathway = p,
        lambda = lambda[j],
        origin_threshold = thresholds[j],
        n_centres = n_centres[j],
        max_delta_lambda = max_delta,
        drop_radius_r = drop_radius,
        status = pathway_status
      )
    })
  )
  return(list(results = results, wide_df = wide_df, drop_tbl = drop_tbl))
}

###############################################################################
# SECTION 4: INDIVIDUAL TISSUE ANALYSIS
###############################################################################
if (!selected_tissue %in% names(objects)) {
  stop("Selected tissue not found: ", selected_tissue)
}

missing_pathways <- setdiff(selected_pathways, all_pathways)

if (length(missing_pathways) > 0) {
  stop("Selected pathways not found: ", paste(missing_pathways, collapse = ", "))
}

seurat_obj <- objects[[selected_tissue]]

message("Individual tissue analysis: ", selected_tissue)

selected_spatial_cache <- prepare_spatial_cache(obj = seurat_obj, spot_spacing_um = spot_spacing_um)

individual_results <- compute_metabolic_enrichment(
  obj = seurat_obj,
  spatial_cache = selected_spatial_cache,
  pathways = selected_pathways,
  rvals = rvals,
  origin_quantile = origin_quantile,
  min_centres = min_centres,
  drop_value = drop_value,
  centre_block_size = centre_block_size
)

individual_drop_radii <- individual_results$drop_tbl %>%
  mutate(object = selected_tissue, dataset = dataset_for(selected_tissue))

# Plot measured drop radii; unreached drops are shown at the tested limit only.
pathway_labels <- c(
  Starch_and_sucrose_metabolism = "Starch and sucrose",
  Biosynthesis_of_unsaturated_fatty_acids = "Biosynthesis of unsaturated fatty acids",
  Nicotinate_and_nicotinamide_metabolism = "Nicotinate and nicotinamide",
  Glycosphingolipid_biosynthesis__lacto_and_neolacto_series = "GSL biosynthesis lacto and neolacto",
  Pyrimidine_metabolism = "Pyrimidine",
  Glycine_serine_and_threonine_metabolism = "Glycine, serine and threonine"
)
pathway_colours <- c(
  Starch_and_sucrose_metabolism = "#10B5D8",
  Biosynthesis_of_unsaturated_fatty_acids = "#50AE46",
  Nicotinate_and_nicotinamide_metabolism = "#EF55CA",
  Glycosphingolipid_biosynthesis__lacto_and_neolacto_series = "#BF9B30",
  Pyrimidine_metabolism = "#F27670",
  Glycine_serine_and_threonine_metabolism = "#A58AF5"
)

individual_drop_plot_df <- individual_drop_radii %>%
  filter(status %in% c("drop_detected", "drop_not_reached")) %>%
  mutate(plot_radius = if_else(status == "drop_not_reached", max(rvals), drop_radius_r))

if (nrow(individual_drop_plot_df) > 0) {
  p_individual_drop <- ggplot(individual_drop_plot_df,
                              aes(x = plot_radius / 1000, y = reorder(pathway, -plot_radius), fill = pathway)) +
    geom_col(width = 0.85) +
    geom_vline(xintercept = max(rvals) / 1000, linetype = "dashed", linewidth = 0.4) +
    geom_text(data = filter(individual_drop_plot_df, status == "drop_not_reached"),
              aes(label = ">"), hjust = -0.3, size = 5) +
    scale_fill_manual(values = pathway_colours) +
    scale_y_discrete(position = "right", labels = function(x) {
      ifelse(x %in% names(pathway_labels), unname(pathway_labels[x]), gsub("_", " ", x))
    }) +
    scale_x_continuous(breaks = sort(unique(c(seq(0, max(rvals) / 1000, by = 2), max(rvals) / 1000))),
                       expand = expansion(mult = c(0, 0.08))) +
    labs(title = sub("^SANTB0*", "SANTB-", selected_tissue),
         x = expression("Decay length (" * 10^3 * " µm)"), y = NULL) +
    theme_classic(base_size = 14) +
    theme(legend.position = "none", axis.ticks.y = element_blank(), axis.line.y.right = element_blank())
  print(p_individual_drop)
  ggsave(file.path(output_dir, paste0(selected_tissue, "_selected_pathways_drop_radii_plot_new.svg")),
         p_individual_drop, width = 10, height = 4, units = "in", device = svglite::svglite)
} else {
  message("No valid drop radii or unreached drops for the selected pathways.")
}

###############################################################################
# SECTION 5: COHORT-WIDE METABOLIC AND CELL-STATE SPATIAL ENRICHMENT
###############################################################################
# Cell-state composition scores
cellstate_scores <- c("MES2_broad", "MES1_broad", "AC_broad",
                      "OPC_broad", "NPC1_broad", "NPC2_broad")

# Cell-state colours
cellstate_colours <- c(
  MES2_broad = "#0CB5E9",
  MES1_broad = "#FA61D7",
  AC_broad   = "#A68AFE",
  OPC_broad  = "#52B347",
  NPC2_broad = "#F1766D",
  NPC1_broad = "#C29B2D"
)

# Reuse spatial enrichment function with cell-state metadata
compute_cellstate_enrichment <- local({
  pathway_score_columns <- setNames(cellstate_scores, cellstate_scores)
  f <- compute_metabolic_enrichment
  environment(f) <- environment()
  f
})

all_results <- setNames(vector("list", length(objects)), names(objects))
cellstate_results <- list()

analysis_start <- Sys.time()

for (id in names(objects)) {
  message("\n==================================================")
  message("[", match(id, names(objects)), "/", length(objects), "] Processing tissue: ", id)
  message("==================================================")
  tissue_start <- Sys.time()
  obj <- objects[[id]]
  if (
    id == selected_tissue &&
    exists("selected_spatial_cache") &&
    !is.null(selected_spatial_cache)
  ) {
    message("Reusing spatial cache from individual tissue analysis.")
    spatial_cache <- selected_spatial_cache
  } else {
    spatial_cache <- prepare_spatial_cache(obj = obj, spot_spacing_um = spot_spacing_um)
  }
  message("Calculating metabolic spatial decay: ", id)
  tissue_results <- compute_metabolic_enrichment(
    obj = obj,
    spatial_cache = spatial_cache,
    pathways = all_pathways,
    rvals = rvals,
    origin_quantile = origin_quantile,
    min_centres = min_centres,
    drop_value = drop_value,
    centre_block_size = centre_block_size
  )
  tissue_results$drop_tbl <- tissue_results$drop_tbl %>%
    mutate(object = id, dataset = dataset_for(id))
  all_results[[id]] <- tissue_results
  
  # Calculate cell-state decay using the same spatial distance matrix
  message("Calculating cell-state spatial decay: ", id)
  cellstate_tissue_results <- compute_cellstate_enrichment(
    obj = obj, spatial_cache = spatial_cache,
    pathways = cellstate_scores, rvals = rvals,
    origin_quantile = origin_quantile, min_centres = min_centres,
    drop_value = drop_value, centre_block_size = centre_block_size
  )
  cellstate_results[[id]] <- cellstate_tissue_results$drop_tbl %>%
    mutate(object = id, dataset = dataset_for(id))
  
  # Release spatial distance matrix
  rm(spatial_cache)
  if (
    id == selected_tissue &&
    exists("selected_spatial_cache")
  ) {
    rm(selected_spatial_cache)
  }
  gc(verbose = FALSE)
  message(
    "Completed: ", id,
    " | Time: ",
    round(as.numeric(difftime(Sys.time(), tissue_start, units = "mins")), 2),
    " minutes"
  )
}

message(
  "\nTotal analysis time: ",
  round(as.numeric(difftime(Sys.time(), analysis_start, units = "mins")), 2),
  " minutes"
)

# Combine drop-radius results across all tissues
drop_summary <- bind_rows(lapply(all_results, function(x) x$drop_tbl)) %>%
  select(object, pathway, drop_radius_r, dataset, max_delta_lambda, lambda, origin_threshold, n_centres, status) %>%
  arrange(object, pathway)



# Calculate average drop radius per metabolic pathway
average_drop_radius <- drop_summary %>%
  group_by(pathway) %>%
  summarise(
    mean_drop_radius_r = if (all(is.na(drop_radius_r))) {
      NA_real_
    } else {
      mean(drop_radius_r, na.rm = TRUE)
    },
    sd_drop_radius_r = sd(drop_radius_r, na.rm = TRUE),
    n_tissues = sum(!is.na(drop_radius_r)),
    n_total_tissues = n(),
    n_drop_not_reached = sum(status == "drop_not_reached"),
    n_invalid = sum(!status %in% c("drop_detected", "drop_not_reached")),
    percent_valid = 100 * n_tissues / n_total_tissues,
    sem_drop_radius_r = if (n_tissues >= 2) {
      sd_drop_radius_r / sqrt(n_tissues)
    } else {
      NA_real_
    },
    .groups = "drop"
  ) %>%
  arrange(desc(mean_drop_radius_r))


write_result(average_drop_radius, "average_metabolic_drop_radius_summary_new.csv")


###############################################################################
# CELL-STATE SPATIAL DECAY SUMMARY AND PLOT
###############################################################################

# Combine tissue-level results
cellstate_drop_summary <- bind_rows(cellstate_results) %>%
  rename(Cellstate = pathway)

# CALCULATE MEAN DECAY LENGTH AND SEM ----

cellstate_average_drop <- cellstate_drop_summary %>%
  group_by(Cellstate) %>%
  summarise(
    mean_drop_radius_r = if (all(is.na(drop_radius_r))) NA_real_
    else mean(drop_radius_r, na.rm = TRUE),
    sd_drop_radius_r = sd(drop_radius_r, na.rm = TRUE),
    n_tissues = sum(!is.na(drop_radius_r)),
    n_total_tissues = n(),
    n_drop_not_reached = sum(status == "drop_not_reached"),
    n_invalid = sum(!status %in% c("drop_detected", "drop_not_reached")),
    percent_valid = 100 * n_tissues / n_total_tissues,
    sem_drop_radius_r = if (n_tissues >= 2) sd_drop_radius_r / sqrt(n_tissues)
    else NA_real_,
    .groups = "drop"
  ) %>%
  arrange(mean_drop_radius_r)

print(cellstate_average_drop)

# PLOT MEAN CELL-STATE DECAY LENGTH WITH SEM ----

cellstate_plot_df <- cellstate_average_drop %>%
  filter(is.finite(mean_drop_radius_r))

if (nrow(cellstate_plot_df) > 0) {
  
  p_cellstate_decay <- ggplot(cellstate_plot_df,
                              aes(x = mean_drop_radius_r / 1000,
                                  y = reorder(Cellstate, -mean_drop_radius_r),
                                  fill = Cellstate)) +
    geom_col(width = 0.85) +
    geom_errorbar(
      aes(xmin = (mean_drop_radius_r - sem_drop_radius_r) / 1000,
          xmax = (mean_drop_radius_r + sem_drop_radius_r) / 1000),
      orientation = "y", width = 0.25, linewidth = 0.5, na.rm = TRUE) +
    scale_fill_manual(values = cellstate_colours) +
    scale_y_discrete(position = "right",
                     labels = function(x) sub("_broad$", "", x)) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.08))) +
    labs(title = "Cell-state spatial decay",
         x = expression("Decay length (" * 10^3 * " µm)"),
         y = NULL) +
    theme_classic(base_size = 14) +
    theme(legend.position = "none",
          axis.ticks.y = element_blank(),
          axis.line.y.right = element_blank())
  
  print(p_cellstate_decay)
  
  ggsave(file.path(output_dir, "Cellstate_average_decay_length.svg"),
         p_cellstate_decay, width = 7, height = 4,
         units = "in", device = svglite::svglite)
  
} else {
  message("No valid cell-state decay lengths available for plotting.")
}