###############################################################################
# Mass Spec quantification
###############################################################################

# Libraries ----
library(ggplot2)
library(patchwork)

# set directories
base_dir <- "Path_to_file/Niche_clusters"
metabolite_file <- "Path_to_file/metabolite_annotations.csv"
output_dir <- file.path(base_dir, "Results", selected_metabolite)

# Select metabolite of interest:
selected_metabolite <- "CoQ10"

# NULL = process every ion run annotated for this metabolite.
# Alternatively, specify e.g. "Neg_LM" to process only one ion run.
selected_run <- NULL

#Set niche order for plotting
niche_order <- c("MES2", "MES1", "AC", "OPC", "NPC1", "NPC2")

# Niches present in each tissue
tissue_niches <- list(
  SANTB00691 = c("MES2", "MES1", "OPC"),
  SANTB00706 = c("MES2", "MES1", "AC"),
  SANTB00713 = c("MES2", "MES1", "AC"),
  SANTB00729.1 = c("MES2", "MES1", "AC", "OPC", "NPC1"),
  SANTB00486.2 = c("NPC1"),
  SANTB00747.1 = c("AC", "NPC2")
)

###############################################################################
# 2. Load metabolite annotations
###############################################################################

metabolites <- read.csv(
  metabolite_file,
  stringsAsFactors = FALSE,
  check.names = FALSE,
  colClasses = c(Measured_mz = "character")
)

required_cols <- c("Metabolite", "Run", "Measured_mz")
if (!all(required_cols %in% names(metabolites))) {
  stop("Metabolite CSV must contain: ", paste(required_cols, collapse = ", "))
}

metabolites$Metabolite <- trimws(metabolites$Metabolite)
metabolites$Run <- trimws(metabolites$Run)
metabolites$Measured_mz <- trimws(metabolites$Measured_mz)

selected_annotations <- metabolites[
  !is.na(metabolites$Metabolite) &
    metabolites$Metabolite == selected_metabolite,
  , drop = FALSE
]
if (!is.null(selected_run)) {
  selected_annotations <- selected_annotations[
    !is.na(selected_annotations$Run) & selected_annotations$Run == selected_run,
    , drop = FALSE
  ]
}
if (nrow(selected_annotations) == 0) {
  stop("No annotations found")
}
if (anyDuplicated(selected_annotations$Run)) {
  stop("Multiple annotation rows found")
}
if (any(is.na(selected_annotations$Measured_mz) |
        !nzchar(selected_annotations$Measured_mz) |
        !is.finite(suppressWarnings(as.numeric(selected_annotations$Measured_mz))))) {
  stop("missing Measured_mz values")
}

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

###############################################################################
# 3. Load SCILS lab spectra
###############################################################################

load_spectra <- function(file_path) {
  if (!file.exists(file_path)) stop("File not found: ", file_path)
    spectra <- read.table(
    file_path, sep = ";", header = TRUE,
    stringsAsFactors = FALSE, row.names = NULL,
    check.names = FALSE
  )
  mz_values <- as.character(spectra[[1]])
  spectra <- spectra[, -1, drop = FALSE]
  keep <- !duplicated(mz_values)
  spectra <- spectra[keep, , drop = FALSE]
  rownames(spectra) <- mz_values[keep]
  spectra
}

###############################################################################
# 4. Extract mean metabolite intensity
###############################################################################

extract_metabolite_intensity <- function(spectra, target_mz) {
  mz_values <- suppressWarnings(as.numeric(rownames(spectra)))
  target_numeric <- as.numeric(target_mz)
  mz_tolerance <- 0.0000005
  
  matching_rows <- which(
    is.finite(mz_values) &
      abs(mz_values - target_numeric) <= mz_tolerance
  )
  if (length(matching_rows) == 0) {
    return(data.frame(Mean_Intensity = NA_real_,
                      Matched_mz = NA_character_, N_Spectra = 0L))
  }
  matching_row <- matching_rows[
    which.min(abs(mz_values[matching_rows] - target_numeric))
  ]
  matched_mz <- rownames(spectra)[matching_row]
  intensity_values <- suppressWarnings(as.numeric(unlist(
    spectra[matching_row, , drop = FALSE], use.names = FALSE
  )))
  intensity_values <- intensity_values[is.finite(intensity_values)]
  mean_intensity <- if (length(intensity_values) > 0) mean(intensity_values) else NA_real_
  
  data.frame(Mean_Intensity = mean_intensity,
             Matched_mz = matched_mz, N_Spectra = length(intensity_values))
}

###############################################################################
# 5. Identify cluster CSV files
###############################################################################

find_cluster_files <- function(base_dir, ion_run, tissue, niche) {
  folder <- file.path(base_dir, ion_run, tissue)
  if (!dir.exists(folder)) {
    warning("Directory not found: ", folder)
    return(character(0))
  }
  files <- list.files(folder, pattern = "\\.csv$", full.names = TRUE)
  prefix <- paste0(niche, "_niche_cluster_")
  suffix <- "-Total Ion Count.csv"
  filenames <- basename(files)
  valid <- startsWith(filenames, prefix) & endsWith(filenames, suffix)
  files <- files[valid]
  cluster_names <- substring(
    basename(files), nchar(prefix) + 1,
    nchar(basename(files)) - nchar(suffix)
  )
  valid_number <- grepl("^[0-9]+$", cluster_names)
  files <- files[valid_number]
  cluster_names <- cluster_names[valid_number]
  files[order(as.integer(cluster_names))]
}

# ==================================================
# 6. Analyse Tissues
# ==================================================

analyse_subset <- function(plot_data, cluster_results, tissue_label,
                           metabolite, ion_run) {
  plot_data$Niche <- droplevels(plot_data$Niche)
  
  p <- ggplot(plot_data, aes(x = Niche, y = Mean_Intensity)) +
    geom_boxplot(aes(group = Niche), fill = "grey90",
                 colour = "black", width = 0.6,
                 outlier.shape = NA, na.rm = TRUE)
  if (tissue_label == "All") {
    p <- p +
      geom_jitter(aes(colour = Tissue), width = 0.18, height = 0,
                  size = 2.5, alpha = 0.85) +
      labs(colour = "Tissue")
  } else {
    p <- p +
      geom_jitter(width = 0.15, height = 0, size = 2.5,
                  alpha = 0.85, colour = "black")
  }
  p <- p +
    theme_classic(base_size = 13) +
    labs(title = paste0(metabolite, " (", ion_run, ")"),
         subtitle = if (tissue_label == "All") "All tissues" else tissue_label,
         x = "Niche", y = "Mean Metabolite Intensity") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          plot.title = element_text(face = "bold"))
  summary_raw <- aggregate(
    Mean_Intensity ~ Tissue + Niche, data = plot_data,
    FUN = function(x) c(Mean = mean(x), SD = sd(x), N = length(x))
  )
  niche_summary <- data.frame(
    Tissue = summary_raw$Tissue,
    Niche = summary_raw$Niche,
    Mean = summary_raw$Mean_Intensity[, "Mean"],
    SD = summary_raw$Mean_Intensity[, "SD"],
    N_Clusters = summary_raw$Mean_Intensity[, "N"]
  )
  
  anova_data <- plot_data[
    is.finite(plot_data$Mean_Intensity) & !is.na(plot_data$Niche),
    , drop = FALSE
  ]
  anova_data$Niche <- droplevels(anova_data$Niche)
  niche_counts <- table(anova_data$Niche)
  valid_niches <- names(niche_counts)[niche_counts >= 2]
  anova_data <- anova_data[
    anova_data$Niche %in% valid_niches, , drop = FALSE
  ]
  anova_data$Niche <- droplevels(anova_data$Niche)
  
  anova_results <- data.frame(
    Comparison = character(), F_value = numeric(),
    p_value = numeric(), stringsAsFactors = FALSE
  )
  tukey_results <- data.frame(
    Comparison = character(), Niche_Comparison = character(),
    Mean_Difference = numeric(), CI_Lower = numeric(),
    CI_Upper = numeric(), p_value = numeric(), stringsAsFactors = FALSE
  )
  
  if (nlevels(anova_data$Niche) >= 2) {
    anova_model <- aov(Mean_Intensity ~ Niche, data = anova_data)
    anova_table <- summary(anova_model)[[1]]
    anova_results <- data.frame(
      Comparison = tissue_label,
      F_value = anova_table[["F value"]][1],
      p_value = anova_table[["Pr(>F)"]][1]
    )
    tukey <- TukeyHSD(anova_model, "Niche")$Niche
    tukey_results <- data.frame(
      Comparison = tissue_label,
      Niche_Comparison = rownames(tukey),
      Mean_Difference = tukey[, "diff"],
      CI_Lower = tukey[, "lwr"],
      CI_Upper = tukey[, "upr"],
      p_value = tukey[, "p adj"],
      row.names = NULL
    )
  } else {
    message("Skipping ANOVA/Tukey for ", tissue_label,
            ": requires at least two niches with >=2 clusters each.")
  }
  
  anova_results$FDR <- p.adjust(anova_results$p_value, method = "BH")
  tukey_results$FDR <- p.adjust(tukey_results$p_value, method = "BH")
  format_p <- function(x) ifelse(is.na(x), NA_character_,
                                 ifelse(x < 0.001, "<0.001", sprintf("%.3f", x)))
  anova_results$formatted_p_value <- format_p(anova_results$p_value)
  anova_results$formatted_FDR <- format_p(anova_results$FDR)
  tukey_results$formatted_p_value <- format_p(tukey_results$p_value)
  tukey_results$formatted_FDR <- format_p(tukey_results$FDR)
  tukey_results$Significance <- cut(
    tukey_results$FDR,
    breaks = c(-Inf, 0.0001, 0.001, 0.01, 0.05, Inf),
    labels = c("****", "***", "**", "*", "ns")
  )
  niche_summary$ANOVA_p_value <- if (nrow(anova_results)) anova_results$p_value[1] else NA_real_
  niche_summary$ANOVA_FDR <- if (nrow(anova_results)) anova_results$FDR[1] else NA_real_
  
  invisible(list(plot = p, summary = niche_summary,
                 anova = anova_results, tukey = tukey_results,
                 clusters = cluster_results))
}

###############################################################################
# 7. Process each ion run
###############################################################################

all_results <- list()

for (run_idx in seq_len(nrow(selected_annotations))) {
  ion_run <- selected_annotations$Run[run_idx]
  target_mz <- selected_annotations$Measured_mz[run_idx]
  cat("\n========== ", selected_metabolite, " / ", ion_run,
      " / m/z ", target_mz, " ==========\n", sep = "")
  
  results_list <- list()
  counter <- 1L
  
  for (tissue in names(tissue_niches)) {
    cat("Processing tissue: ", tissue, "\n", sep = "")
    for (niche in tissue_niches[[tissue]]) {
      cluster_files <- find_cluster_files(base_dir, ion_run, tissue, niche)
      if (!length(cluster_files)) {
        warning("No cluster files found for ", ion_run, " / ", tissue, " / ", niche)
        next
      }
      for (file in cluster_files) {
        cluster_name <- sub("-Total Ion Count\\.csv$", "", basename(file))
        cluster_name <- sub(paste0("^", niche, "_niche_"), "", cluster_name)
        spectra <- load_spectra(file)
        intensity_result <- extract_metabolite_intensity(spectra, target_mz)
        results_list[[counter]] <- data.frame(
          Tissue = tissue, Niche = niche, Cluster = cluster_name,
          Metabolite = selected_metabolite, Ion_Run = ion_run,
          Mean_Intensity = intensity_result$Mean_Intensity,
          Matched_mz = intensity_result$Matched_mz,
          N_Spectra = intensity_result$N_Spectra,
          File = basename(file), stringsAsFactors = FALSE
        )
        counter <- counter + 1L
      }
    }
  }
  if (!length(results_list)) {
    warning("No clusters found for run ", ion_run, "; skipping.")
    next
  }
  
  cluster_results <- do.call(rbind, results_list)
  cluster_results$Niche <- factor(cluster_results$Niche, levels = niche_order)
  cat("Clusters with missing intensities: ",
      sum(!is.finite(cluster_results$Mean_Intensity)), "\n", sep = "")
  
  plot_data <- cluster_results[
    is.finite(cluster_results$Mean_Intensity) & !is.na(cluster_results$Niche),
    , drop = FALSE
  ]
  if (!nrow(plot_data)) {
    warning("No valid intensities for run ", ion_run, "; skipping plots.")
    next
  }
  
  all_results[[ion_run]] <- list()
  for (tissue in names(tissue_niches)) {
    tissue_plot_data <- plot_data[plot_data$Tissue == tissue, , drop = FALSE]
    if (!nrow(tissue_plot_data)) {
      message("Skipping ", tissue, ": no valid intensities for ", ion_run)
      next
    }
    tissue_cluster_data <- cluster_results[
      cluster_results$Tissue == tissue, , drop = FALSE
    ]
    all_results[[ion_run]][[tissue]] <- analyse_subset(
      tissue_plot_data, tissue_cluster_data, tissue,
      selected_metabolite, ion_run
    )
  }
  
  all_results[[ion_run]][["All"]] <- analyse_subset(
    plot_data, cluster_results, "All",
    selected_metabolite, ion_run
  )
}

###############################################################################
# 8. Combine all boxplots
###############################################################################

combined_plots <- list()

for (ion_run in names(all_results)) {
  run_results <- all_results[[ion_run]]
  
  plot_order <- c(names(tissue_niches), "All")
  plot_order <- plot_order[plot_order %in% names(run_results)]
  if (!length(plot_order)) next
  
  run_plots <- lapply(plot_order, function(tissue) {
    run_results[[tissue]]$plot
  })
  names(run_plots) <- paste(ion_run, plot_order, sep = " / ")
  
  combined_plots <- c(combined_plots, run_plots)
}

# Output Single SVG of ion run and tissue.
if (length(combined_plots)) {
  all_patchwork <- wrap_plots(combined_plots, ncol = 2)
  all_svg <- file.path(
    output_dir,
    "Combined_Boxplots.svg"
  )
  ggsave(
    filename = all_svg,
    plot = all_patchwork,
    device = "svg",
    width = 16,
    height = 6 * ceiling(length(combined_plots) / 2),
    units = "in",
    limitsize = FALSE
  )
  cat("Saved combined SVG: ", all_svg, "\n", sep = "")
}

###############################################################################
# 9. Merge all output tables
###############################################################################

result_columns <- c(
  "Result_Type", "Metabolite", "Ion_Run", "Analysis",
  "Tissue", "Niche", "Cluster", "File",
  "Mean_Intensity", "Matched_mz", "N_Spectra",
  "Mean", "SD", "N_Clusters",
  "F_value", "ANOVA_p_value", "ANOVA_FDR",
  "Niche_Comparison", "Mean_Difference", "CI_Lower", "CI_Upper",
  "Tukey_p_value", "Tukey_FDR", "Significance"
)

make_combined_rows <- function(df, type, ion_run, analysis_label) {
  if (!nrow(df)) return(NULL)
  
  # Initialise a consistent column set before filling available values.
  result <- as.data.frame(
    matrix(NA_character_, nrow = nrow(df), ncol = length(result_columns)),
    stringsAsFactors = FALSE
  )
  names(result) <- result_columns
  result$Result_Type <- type
  result$Metabolite <- selected_metabolite
  result$Ion_Run <- ion_run
  result$Analysis <- analysis_label
  
  common <- intersect(names(df), c(
    "Tissue", "Niche", "Cluster", "File", "Mean_Intensity",
    "Matched_mz", "N_Spectra", "Mean", "SD", "N_Clusters",
    "F_value", "ANOVA_p_value", "ANOVA_FDR",
    "Niche_Comparison", "Mean_Difference", "CI_Lower",
    "CI_Upper", "Significance"
  ))
  for (column in common) {
    result[[column]] <- as.character(df[[column]])
  }
  
  if (type == "ANOVA") {
    result$Tissue <- analysis_label
    result$ANOVA_p_value <- as.character(df$p_value)
    result$ANOVA_FDR <- as.character(df$FDR)
  }
  if (type == "Tukey") {
    result$Tissue <- analysis_label
    result$Tukey_p_value <- as.character(df$p_value)
    result$Tukey_FDR <- as.character(df$FDR)
  }
  result
}

merged_parts <- list()
part_idx <- 1L

for (ion_run in names(all_results)) {
  run_results <- all_results[[ion_run]]
  for (analysis_label in names(run_results)) {
    item <- run_results[[analysis_label]]
    
    if (analysis_label == "All") {
      merged_parts[[part_idx]] <- make_combined_rows(
        item$clusters, "Cluster", ion_run, "All"
      )
      part_idx <- part_idx + 1L
    }
    
    for (type in c("Summary", "ANOVA", "Tukey")) {
      data_type <- switch(type,
                          Summary = item$summary,
                          ANOVA = item$anova,
                          Tukey = item$tukey
      )
      if (!nrow(data_type)) next
      merged_parts[[part_idx]] <- make_combined_rows(
        data_type, type, ion_run, analysis_label
      )
      part_idx <- part_idx + 1L
    }
  }
}

if (length(merged_parts)) {
  combined_results <- do.call(rbind, merged_parts)
  rownames(combined_results) <- NULL
  
  combined_csv <- file.path(
    output_dir, paste0(selected_metabolite, "_Combined_Results.csv")
  )
  write.csv(combined_results, combined_csv, row.names = FALSE, na = "")
  cat("Saved merged results CSV: ", combined_csv, "\n", sep = "")
} else {
  warning("No results for combined CSV export.")
}

