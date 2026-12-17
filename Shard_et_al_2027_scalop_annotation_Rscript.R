###############################################################################
# SCALOP SPATIAL ANNOTATION
###############################################################################

# This script requires the following sections of "Shard_et_al_2027_Spatial_Niche_Characterisation_Rscript" to be run first:

# 1) Library imports, directory settings and spatial tissue loading
# 2) Shared gene-list functions (load_gene_csv, clean_genes, extract_sig)
# 3) CNV adjustment settings (cnv_filter_objects, cnv_col, non_malignant_label)

# Signature scoring, LISA annotation, adjacency precomputation
# and aggregation analysis are not required.

# Libraries ----
library(scalop)

###############################################################################
# ANALYSIS SETTINGS
###############################################################################

# Options: 
#"niche" this is to run malignant cell state signatures
#"tumour" this is to run tumour region signatures
#"ECM" this is to run cell state associated ECM signatures 
#"all"
analysis_type <- "ECM"

stopifnot(analysis_type %in% c("niche", "tumour", "ECM", "all"))

run_niche <- analysis_type %in% c("niche", "all")
run_tumour <- analysis_type %in% c("tumour", "all")
run_ECM <- analysis_type %in% c("ECM", "all")

# Select tissues of interest (NULL = all loaded tissues)
selected_tissues <- c("T260")

tissues_to_process <- if (is.null(selected_tissues)) names(objects) else
  intersect(selected_tissues, names(objects))

# Expression assay and layer
expression_assay <- "Spatial"
expression_layer <- "data"

###############################################################################
# MALIGNANT CELL-STATE SIGNATURES
###############################################################################

# filtered Neftel cell state signatures
if (run_niche) {
  NPC1.features <- c(
    "ASCL1", "DLL1", "HES6", "NPPA", "HCFC1", "FBN3", "EMILIN3", "HYAL2")
  
  NPC2.features <- c(
    "DCX", "DPYSL3", "DPYSL5", "DYNC1I1", "ELAVL4", "FNBP1L", "KIF5A",
    "KIF5C", "LBH", "MIAT", "NREP", "NSG1", "PAK3", "PKIA", "SEPT3",
    "SNAP25", "STMN2", "STMN4", "TAGLN3", "DLX5", "PRSS12", "FGF9",
    "IGF1", "MEGF6", "CLEC2L", "PLXNA4", "SEMA6C", "IGFBPL1",
    "NELL2", "NTNG2")
  
  AC.features <- c(
    "ACSBG1", "ADCYAP1R1", "ATP13A4", "ELOVL2", "FABP7", "GATM",
    "NDRG2", "SLC15A2", "MLC1", "AGT", "HEY1", "CST3", "IL17D",
    "GPC5", "SDC3", "SEMA6A", "NID1", "COL28A1")
  
  OPC.features <- c(
    "APOD", "CNTN1", "COL2A0A1", "HRASLS", "LUZP2", "P2RX7",
    "TMEM206", "FIBIN", "BCAS1", "RTKN", "PLLP", "CHADL", "KY",
    "MMP16", "MMP17", "PLAT", "FGF12", "WNT7B", "SEMA4D", "SFTPC",
    "LGI3", "TNR", "COL11A1", "COL9A1", "COL9A2")
  
  MES1.features <- c(
    "ANXA1", "C1R", "C8orf4", "EMP1", "OCIAD2", "BGN", "ESM1",
    "FMOD", "A2M", "ADAM12", "ADAM9", "ADAMTS12", "ADAMTS15",
    "CTSA", "CTSB", "CTSC", "CTSS", "F13A1", "FAM20A", "MMP7",
    "SERPINA1", "SERPINB1", "SERPING1", "SLPI", "TIMP1", "CCL2",
    "CLCF1", "CSF1", "CSF3", "CTF1", "CX3CL1", "CXCL10", "CXCL11",
    "CXCL14", "CXCL2", "CXCL3", "CXCL5", "CXCL9", "EREG", "IL1B",
    "S100A10", "S100A11", "S100A13", "S100A6", "TGFB1", "TNFSF10",
    "ANXA7", "C1QB", "GPC4", "LGALS1", "PLXND1", "EFEMP1", "EFEMP2",
    "EMILIN1", "FBLN5", "IGFBP6", "IGFBP7", "LAMB1", "MGP",
    "SRPX2", "THBS1", "TNC", "COL6A1", "COL8A1")
  
  MES2.features <- c(
    "ADM", "AK4", "PDK1", "INSIG2", "BNIP3", "SLC2A1", "EGLN1",
    "EGLN3", "ITIH1", "LOX", "P4HA1", "P4HA2", "PLOD1", "PLOD2",
    "SERPINB8", "CHRDL2", "EPO", "GDF15", "VEGFA", "GAS6",
    "IGFBP2", "IGFBP5", "PCOLCE2")
  
  niche_sigs <- list(
    NPC1.features = NPC1.features,
    NPC2.features = NPC2.features,
    AC.features = AC.features,
    OPC.features = OPC.features,
    MES1.features = MES1.features,
    MES2.features = MES2.features
  )
}

###############################################################################
# TUMOUR REGION SIGNATURES
###############################################################################

if (run_tumour) {
  tumour_sigs <- list(
    CT_genes = extract_sig(load_gene_csv("Puchlaski_CT_sig.csv"), "CT"),
    CTmvp_genes = extract_sig(load_gene_csv("Puchlaski_CTmvp_sig.csv"), "CTmvp"),
    CTpan_genes = extract_sig(load_gene_csv("Puchlaski_CTpan_sig.csv"), "CTpan"),
    LE_genes = extract_sig(load_gene_csv("Puchlaski_LE_sig.csv"), "LE"),
    IT_genes = extract_sig(load_gene_csv("IT_sig.csv"), "IT")
  )
  
  missing_signatures <- names(tumour_sigs)[lengths(tumour_sigs) == 0]
  if (length(missing_signatures)) {
    stop("Missing tumour region signatures: ",
         paste(missing_signatures, collapse = ", "))
  }
}

###############################################################################
# ECM SIGNATURES
###############################################################################

if (run_ECM) {
  ECM_signatures <- load_gene_csv("ECM_signatures.csv")
  
  ECM_sigs <- list(
    NPC2_ECM = extract_sig(ECM_signatures, "NPC2_ECM"),
    NPC1_OPC_all_ECM = extract_sig(ECM_signatures, "NPC1_OPC_all_ECM"),
    AC_ECM = extract_sig(ECM_signatures, "AC_ECM"),
    MES1_ECM = extract_sig(ECM_signatures, "MES1_ECM"),
    MES2_ECM = extract_sig(ECM_signatures, "MES2_ECM")
  )
  
  missing_signatures <- names(ECM_sigs)[lengths(ECM_sigs) == 0]
  if (length(missing_signatures)) {
    stop("Missing ECM signatures: ",
         paste(missing_signatures, collapse = ", "))
  }
}

###############################################################################
# SIGNATURE SCORING FUNCTION
###############################################################################

assign_signatures <- function(m, sigs, barcodes) {
  
  # Basic scoring of matrix by gene signatures
  m_scores <- baseScores(
    m, sigs,
    conserved.genes = 0.7
  )
  
  # Score matrix by gene signatures
  m_sigscores <- sigScores(
    m, sigs,
    groups = NULL,
    center.rows = TRUE,
    center = TRUE,
    expr.center = TRUE,
    expr.bin.m = NULL,
    expr.bins = NULL,
    expr.sigs = NULL,
    expr.nbin = 30,
    expr.binsize = 100,
    conserved.genes = 0.7,
    replace = FALSE
  )
  
  # Identify dominant signatures
  vector_max_sig <- maxcol_strict(
    m_sigscores,
    min = NULL,
    diff = NULL,
    splitByCol = FALSE
  )
  
  # Identify highest-scoring signature per spot
  highest_Sig_Column <- as.data.frame(
    colnames(m_sigscores)[
      max.col(m_sigscores, ties.method = "first")
    ]
  )
  
  rownames(highest_Sig_Column) <- rownames(m_sigscores)
  highest_Sig_Column$Spot <- rownames(highest_Sig_Column)
  colnames(highest_Sig_Column)[1] <- "Signature_status"
  
  # Match barcode order with Seurat metadata
  highest_Sig_Column_2 <- highest_Sig_Column[
    match(barcodes, highest_Sig_Column$Spot), ]
  
  return(highest_Sig_Column_2$Signature_status)
}

###############################################################################
# RUN SCALOP ANNOTATION ACROSS SELECTED TISSUES
###############################################################################

failed_tissues <- character()

message("Selected analysis: ", analysis_type)
message("Number of tissues: ", length(tissues_to_process))

for (id in tissues_to_process) {
  message("Processing: ", id)
  
  tryCatch({
    obj <- objects[[id]]
    
    # Extract normalised spatial expression matrix
    m <- as.matrix(GetAssayData(
      object = obj[[expression_assay]],
      layer = expression_layer
    ))
    
    barcodes <- rownames(obj@meta.data)
    
    # MALIGNANT NICHE ANNOTATION ----
    
    if (run_niche) {
      message("  Scoring niche signatures...")
      obj$Niche_SpotIDs <- assign_signatures(m, niche_sigs, barcodes)
      obj$adjusted_Niche_SpotIDs <- as.character(obj$Niche_SpotIDs)
      
      # Apply CNV adjustment using shared settings
      if (id %in% cnv_filter_objects) {
        if (cnv_col %in% colnames(obj@meta.data)) {
          non_malignant <- obj@meta.data[[cnv_col]] %in%
            c(non_malignant_label, "non-malignant")
          
          obj$adjusted_Niche_SpotIDs[non_malignant] <- non_malignant_label
          
          message("  CNV adjustment: ", sum(non_malignant),
                  " non-malignant spots")
        } else {
          warning(id, ": ", cnv_col, " not found. Annotations unchanged.")
        }
      }
    }
    
    # TUMOUR REGION ANNOTATION ----
    
    if (run_tumour) {
      message("  Scoring tumour region signatures...")
      obj$Tumour_region_SpotIDs <- assign_signatures(m, tumour_sigs, barcodes)
    }
    
    # ECM ANNOTATION ----
    
    if (run_ECM) {
      message("  Scoring ECM signatures...")
      obj$ECM_SpotIDs <- assign_signatures(m, ECM_sigs, barcodes)
    }
    
    # Update shared Seurat object list
    objects[[id]] <- obj
    
    rm(m, obj)
    gc(verbose = FALSE)
    message("  Completed: ", id)
    
  }, error = function(e) {
    message("  ERROR in ", id, ": ", conditionMessage(e))
    failed_tissues <<- c(failed_tissues, id)
  })
}

# Update individual Seurat objects in the global environment
list2env(objects, envir = .GlobalEnv)

###############################################################################
# PROCESSING SUMMARY
###############################################################################

successful_ids <- setdiff(tissues_to_process, failed_tissues)

if (length(failed_tissues)) {
  message("Failed tissues: ", paste(failed_tissues, collapse = ", "))
}

# Summarise tissues processed with CNV adjustment
if (run_niche) {
  cnv_adjusted_ids <- successful_ids[
    successful_ids %in% cnv_filter_objects &
      vapply(objects[successful_ids],
             function(obj) cnv_col %in% colnames(obj@meta.data),
             logical(1))]
  
  message("Tissues processed with CNV adjustment: ", length(cnv_adjusted_ids))
  print(cnv_adjusted_ids)
}

###############################################################################
# SPATIAL VISUALISATION
###############################################################################

# Select tissue of interest
id <- "T260"
plot_tissue <- TRUE
export_plots <- TRUE

# Niche annotation colours
niche_cols <- c(
  "MES2.features" = "#00B6EB",
  "OPC.features" = "#53B400",
  "NPC2.features" = "#B79F00",
  "MES1.features" = "#FB61D7",
  "NPC1.features" = "#F8766D",
  "AC.features" = "#A58AFF",
  "non_malignant" = "#BEBEBE"
)

# ECM annotation colours
ECM_cols <- c(
  "NPC2_ECM" = "#B79F00",
  "NPC1_OPC_all_ECM" = "#53B400",
  "AC_ECM" = "#A58AFF",
  "MES1_ECM" = "#FB61D7",
  "MES2_ECM" = "#00B6EB"
)

# Tumour region annotation colours
tumour_cols <- c(
  "CTmvp_genes" = "#A4A300",
  "CT_genes"    = "#F4766E",
  "IT_genes"    = "#0CB5E7",
  "CTpan_genes" = "#00C27E",
  "LE_genes"    = "#C85FD2"
)

if (plot_tissue && id %in% successful_ids) {
  
  # MALIGNANT NICHE PLOTS ----
  
  if (run_niche) {
    # Original niche annotations
    p_niche <- SpatialDimPlot(
      objects[[id]], group.by = "Niche_SpotIDs",
      label = FALSE, cols = niche_cols, pt.size.factor = 3000
    )
    
    # CNV-adjusted niche annotations
    p_niche_adjusted <- SpatialDimPlot(
      objects[[id]], group.by = "adjusted_Niche_SpotIDs",
      label = FALSE, cols = niche_cols, pt.size.factor = 3000
    )
    
    print(p_niche)
    print(p_niche_adjusted)
    
    if (export_plots) {
      ggsave(
        file.path(output_dir, paste0("Niche_scalop_", id, ".svg")),
        plot = p_niche, device = svglite::svglite,
        width = 18, height = 12, units = "in"
      )
      
      ggsave(
        file.path(output_dir, paste0("Niche_adjusted_scalop_", id, ".svg")),
        plot = p_niche_adjusted, device = svglite::svglite,
        width = 18, height = 12, units = "in"
      )
    }
  }
  
  # TUMOUR REGION PLOT ----
  
  if (run_tumour) {
    p_tumour <- SpatialDimPlot(
      objects[[id]], group.by = "Tumour_region_SpotIDs",
      label = FALSE, cols = tumour_cols, pt.size.factor = 3000
    )
    
    print(p_tumour)
    
    if (export_plots) {
      ggsave(
        file.path(output_dir, paste0("Tumour_region_scalop_", id, ".svg")),
        plot = p_tumour, device = svglite::svglite,
        width = 18, height = 12, units = "in"
      )
    }
  }
  
  # ECM PLOT ----
  
  if (run_ECM) {
    p_ECM <- SpatialDimPlot(
      objects[[id]], group.by = "ECM_SpotIDs",
      label = FALSE, cols = ECM_cols, pt.size.factor = 3000
    )
    
    print(p_ECM)
    
    if (export_plots) {
      ggsave(
        file.path(output_dir, paste0("ECM_scalop_", id, ".svg")),
        plot = p_ECM, device = svglite::svglite,
        width = 18, height = 12, units = "in"
      )
    }
  }
}