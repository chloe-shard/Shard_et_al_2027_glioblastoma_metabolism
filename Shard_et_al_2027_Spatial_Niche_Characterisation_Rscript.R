###############################################################
# Spatial niche characterisation
###############################################################

# This script requires RCTD and CNA annotated rds files

# Libraries ----
library(Seurat)
library(MERINGUE)
library(Matrix)
library(dplyr)
library(tidyr)
library(ggplot2)
library(readr)

# Set up directories
input_dir <- "Path_to_file"
output_dir <- "Path_to_file"
gene_list_dir <- "Path_to_file"

# specify tissues to load in enviroment
sample_ids <- c("T242","T243","T248","T251","T255","T256","T259", "T260","T262","T265","T266","T269","T275",
                "T296","T304","T313","T334","GBM_MGH258","GBM_ZH881inf",
                "GBM_ZH881T1","GBM_ZH916bulk","GBM_ZH916inf","GBM_ZH916T1",
                "GBM_ZH1007inf","GBM_ZH1007nec","GBM_ZH1019inf","GBM_ZH1019T1",
                "GBM_ZH8811Abulk","GBM_ZH8811Bbulk","GBM_ZH8812bulk",
                "SANTB00204", "SANTB00216", "SANTB00367", "SANTB00510",
                "SANTB00345", "SANTB00468", "SANTB00544", "SANTB00623")

# Load the Seurat objects
objects <- list()
load_from_rds <- TRUE  # FALSE: use objects in Environment
if (load_from_rds) {
  for (id in sample_ids) {
    fp <- file.path(input_dir,paste0(id,".rds"))
    if (!file.exists(fp)) { message("Missing RDS: ",id); next }
    obj <- readRDS(fp)
    if (!inherits(obj,"Seurat")) { warning("Not Seurat: ",id); next }
    objects[[id]] <- obj
    message("Loaded: ",id)
  }
} else {
  objects <- mget(intersect(sample_ids,ls(.GlobalEnv)), envir=.GlobalEnv)
  objects <- Filter(function(x) inherits(x,"Seurat"),objects)
}

if (!length(objects)) stop("No Seurat objects loaded; check input_dir and sample_ids")


############################################################
# set up codes shared across multiple analyses - run once
############################################################

# Immediate-neighbor distance tolerance (15%) for neighborhood analysis
adjacency_tolerance <- 0.15  

# Niche mappings (based on a average aggregation score >0.67 of High-High spots - i.e. 4/6 surrounding neighbours)
niche_sample_mapping <- list(
  
  AC_broad_LISA_cat = c("T243", "T248", "T269", "T275", "T304",
                        "GBM_MGH258", "GBM_ZH881T1", "GBM_ZH916bulk", "GBM_ZH916T1", "GBM_ZH1007inf", "GBM_ZH1007nec",
                        "GBM_ZH1019inf", "GBM_ZH8811Abulk", "GBM_ZH8811Bbulk", "GBM_ZH8812bulk", 
                        "SANTB00345", "SANTB00468", "SANTB00544", "SANTB00623", "SANTB00204", "SANTB00367", "SANTB00510"),
  
  MES1_broad_LISA_cat = c("T243", "T248", "T255", "T259", "T260", "T262", "T266", "T269", "T304", "T334", 
                          "GBM_ZH916bulk", "GBM_ZH916T1", "GBM_ZH1007inf", "GBM_ZH1007nec", "GBM_ZH1019inf", 
                          "SANTB00468", "SANTB00544", "SANTB00623", "SANTB00204",  "SANTB00216", "SANTB00367", "SANTB00510"),
  
  MES2_broad_LISA_cat = c("T243", "T248", "T255", "T259", "T260", "T265", "T275","T313", "T334",
                          "GBM_ZH881T1", "GBM_ZH916bulk", "GBM_ZH916inf", "GBM_ZH916T1", "GBM_ZH1007nec", "GBM_ZH1019inf",
                          "GBM_ZH1019T1", "GBM_ZH8811Abulk", "GBM_ZH8811Bbulk",
                          "SANTB00345", "SANTB00468", "SANTB00204", "SANTB00216", "SANTB00367", "SANTB00510"),
  
  OPC_broad_LISA_cat = c("T255", "T260", "GBM_ZH881T1", "GBM_ZH916T1", "GBM_ZH1007nec", 
                         "GBM_ZH8811Abulk", "GBM_ZH8811Bbulk", "SANTB00468", "SANTB00204", "SANTB00510"),
  
  NPC1_broad_LISA_cat = c("T266", "SANTB00345", "SANTB00468", "SANTB00204"),
  
  NPC2_broad_LISA_cat = c("T243", "T260", "T269", "T304", "T334", "GBM_ZH881inf", "GBM_ZH881T1",
                          "SANTB00468", "SANTB00544", "SANTB00623", "SANTB00367"
                          
  ))

# Select tissues from manually curated niche cohorts
get_eligible <- function(objects, niche) {
  ids <- intersect(niche_sample_mapping[[niche]], names(objects))
  ids[vapply(ids, function(id) niche %in% colnames(objects[[id]]@meta.data), logical(1))]
}

# dataset mapping for plotting
dataset_for <- function(x) {
  ifelse(grepl("^T",x), "Ravi", ifelse(grepl("^GBM",x),"Greenwald",
                                       ifelse(grepl("^(SANTB)",x),"Shard",NA_character_)))
}

# filter applied for NPC2 niche to remove non malignant spots in tissues with leading edge regions
cnv_filter_objects <- c("SANTB00367","SANTB00468","SANTB00544","SANTB00623","T242","T243",
                        "T256","T260","T262","T266","T269","T270","T275","T304","T334",
                        "GBM_ZH1007inf","GBM_ZH1019inf","GBM_ZH881inf","GBM_ZH916inf")
cnv_col <- "CNV_SpotIDs"
non_malignant_label <- "non_malignant"

# Identify malignant spots using CNV annotations
malignant_mask_for <- function(obj, id) {
  mask <- rep(TRUE,ncol(obj))
  if (id %in% cnv_filter_objects && cnv_col %in% colnames(obj@meta.data)) {
    cnv <- obj@meta.data[[cnv_col]]
    mask <- !is.na(cnv) & cnv != non_malignant_label
  }
  mask
}

# Extract spatial coordinates
get_xy <- function(obj) {
  co <- as.data.frame(GetTissueCoordinates(obj))
  if (all(c("x","y") %in% colnames(co))) co <- co[,c("x","y"),drop=FALSE]
  else if (all(c("imagecol","imagerow") %in% colnames(co))) {
    co <- co[,c("imagecol","imagerow"),drop=FALSE]
    colnames(co) <- c("x","y")
  } else stop("Unrecognised spatial coordinate columns")
  co
}

# Identify immediately adjacent spatial spots
get_adjacent_neighbours <- function(obj, tolerance=adjacency_tolerance) {
  co <- get_xy(obj)
  ids <- intersect(rownames(obj@meta.data), rownames(co))
  co <- as.matrix(co[ids, , drop=FALSE])
  if (length(ids) < 2L) return(NULL)
  if (any(!is.finite(co))) stop("Non-finite tissue coordinates found")
  nearest_distance <- vapply(seq_along(ids), function(i) {
    d <- sqrt(rowSums((sweep(co, 2, co[i, ], "-"))^2))
    d[i] <- Inf
    min(d)
  }, numeric(1))
  spacing <- stats::median(nearest_distance[is.finite(nearest_distance) & nearest_distance > 0])
  if (!is.finite(spacing) || spacing <= 0) stop("Cannot infer spot spacing")
  radius <- spacing * (1 + tolerance)
  neighbours <- lapply(seq_along(ids), function(i) {
    d <- sqrt(rowSums((sweep(co, 2, co[i, ], "-"))^2))
    which_adjacent <- which(seq_along(ids) != i & d > 0 & d <= radius)
    ids[which_adjacent]
  })
  names(neighbours) <- ids
  counts <- lengths(neighbours)
  if (any(counts > 6L)) {
    stop("More than six adjacent spots detected", "Check before calculating neighbourhood scores")
  }
  message("Immediate adjacency: median ", stats::median(counts),
          " observed neighbours (range ", min(counts), "-", max(counts),
          "); one-step spacing ", signif(spacing, 4))
  neighbours
}

# Function to save analysis results as CSV files
write_result <- function(x, filename) {
  write.csv(x, file.path(output_dir, filename), row.names=FALSE)
}

# Calculate adjacency once for every tissue in objects
adjacency_cache <- setNames(vector("list", length(objects)), names(objects))
for (id in names(objects)) {
  message("Calculating adjacency for: ", id)
  adjacency_cache[[id]] <- get_adjacent_neighbours(objects[[id]])
}
message("Adjacency precomputation complete.")

# Retrieve precomputed adjacency for a tissue
get_cached_adjacent_neighbours <- function(id) {
  if (!id %in% names(adjacency_cache)) {
    stop("Tissue not found in adjacency cache: ", id)
  }
  nn <- adjacency_cache[[id]]
  if (is.null(nn)) {
    warning("No valid adjacency information for tissue: ", id)
    return(NULL)
  }
  nn
}

###############################################################################
# SIGNATURE ANNOTATION
###############################################################################

# NULL = all loaded tissues; otherwise specify tissue names
selected_tissues <- NULL
# selected_tissues <- c("T243", "T248", "GBM_ZH881T1", "SANTB00367")

# TRUE = include all metabolic pathways from Met_gene_list.csv
# FALSE = include only individually specified signatures
calculate_all_metabolic_pathways <- TRUE

# NULL = all signatures in sig_list; otherwise specify signatures
selected_signatures <- NULL

min_expressed <- 5
expression_layer <- "data"

# Clean imported gene list to remove NA
clean_genes <- function(x) unique(as.character(stats::na.omit(x[nzchar(as.character(x))])))

load_gene_csv <- function(file) {
  path <- file.path(gene_list_dir, file)
  if (!file.exists(path)) { warning("Missing gene-list file: ", path); return(NULL) }
  suppressMessages(readr::read_csv(path, show_col_types = FALSE))
}

# Gene signature file names for import
met <- load_gene_csv("Met_gene_list.csv")
hypo <- load_gene_csv("Hypoxia_gene_list.csv")

# Extract signatures and clean
extract_sig <- function(tbl, col) {
  if (!is.null(tbl) && col %in% names(tbl)) clean_genes(tbl[[col]]) else character()
}

# Individually specified signatures
sig_list <- list(
  Glutathione_met = extract_sig(met, "Glutathione metabolism"),
  Hypoxia = extract_sig(hypo, "GSEA_HALLMARK_HYPOXIA")
)

# Include all metabolic pathways if selected
if (calculate_all_metabolic_pathways) {
  if (is.null(met)) stop("Met_gene_list.csv could not be loaded.")
  
  metabolic_sig_list <- lapply(met, clean_genes)
  names(metabolic_sig_list) <- gsub(" ", "_", names(metabolic_sig_list))
  
  sig_list <- c(metabolic_sig_list, sig_list)
  sig_list <- sig_list[!duplicated(names(sig_list))]
}

# CALCULATE SIGNATURE SCORES ----

calc_signature_avg <- function(obj, genes, min_expressed, layer) {
  present <- intersect(clean_genes(genes), rownames(obj))
  if (!length(present)) return(rep(NA_real_, ncol(obj)))
  mat <- t(as.matrix(FetchData(obj, vars = present, layer = layer)))
  score <- colMeans(mat)  # Includes expression zeros, matches source scripts
  score[colSums(mat > 0) < min_expressed] <- NA_real_
  score
}

if (!is.null(selected_signatures)) sig_list <- sig_list[intersect(names(sig_list), selected_signatures)]

tissues_to_run <- if (is.null(selected_tissues)) names(objects) else intersect(selected_tissues, names(objects))

# Process selected tissues
for (id in tissues_to_run) {
  obj <- objects[[id]]
  for (sig in names(sig_list)) {
    if (!length(sig_list[[sig]])) next
    col <- paste0(sig, "_avg_Score")
    obj[[col]] <- calc_signature_avg(obj, sig_list[[sig]], min_expressed = min_expressed, layer = expression_layer)
  }
  objects[[id]] <- obj
  message("Signatures added: ", id)
}

list2env(objects, envir = .GlobalEnv)

###############################################################################
# VESSEL SCORE (sum Endothelial and Pericyte composition scores)
###############################################################################

# NULL = all loaded tissues; otherwise specify tissue names
selected_tissues <- NULL
# selected_tissues <- c("SANTB00510")

# Select tissues
tissues_to_run <- if (is.null(selected_tissues)) names(objects) else intersect(selected_tissues, names(objects))

for (id in tissues_to_run) {
  obj <- objects[[id]]
  req <- c("Pericytes_broad","Endothelial_broad")
  if (!all(req %in% names(obj@meta.data))) {
    message("Skipping vessel_broad (missing metadata): ",id); next
  }
  obj$vessel_broad <- obj$Pericytes_broad + obj$Endothelial_broad
  objects[[id]] <- obj
}

list2env(objects, envir=.GlobalEnv)

#####################################################################################
# LISA ANNOTATION - create LISA "High-High" spot masks for cell states and signatures
#####################################################################################

# NULL = all loaded tissues; otherwise specify tissue names
selected_tissues <- NULL
#selected_tissues <- c("SANTB00510")

alpha <- 0.05
lisa_filter_dist <- 10

# specify cell states or cell types of interest to create a binary mask
cellstate_scores <- c("MES2_broad", "MES1_broad", "AC_broad", "OPC_broad", "NPC1_broad", "NPC2_broad")

# specify signatures of interest to create a binary mask
additional_lisa_scores <- c("Hypoxia_avg_Score")

lisa_columns <- unique(c(cellstate_scores, additional_lisa_scores))

# CALCULATE LISA SCORES ----
tissues_to_run <- if (is.null(selected_tissues)) names(objects) else intersect(selected_tissues, names(objects))

for (id in tissues_to_run) {
  obj <- objects[[id]]
  coords <- get_xy(obj)
  w <- getSpatialNeighbors(pos=coords,filterDist=lisa_filter_dist)
  if (all(rowSums(w)==0)) { warning("No neighbours for ",id); next }
  ids <- intersect(rownames(w),rownames(obj@meta.data))
  w <- Matrix::Matrix(w[ids,ids,drop=FALSE],sparse=TRUE)
  for (score_name in lisa_columns) {
    if (!score_name %in% colnames(obj@meta.data)) next
    x <- setNames(as.numeric(obj@meta.data[ids,score_name]),ids)
    if (any(!is.finite(x)) || is.na(sd(x)) || sd(x)==0) next
    slisa <- signedLisa(x,w)
    p_hi <- lisaTest(x,w,alternative="greater")$p.value
    p_lo <- lisaTest(x,w,alternative="less")$p.value
    category <- rep("Not-Significant",length(ids))
    category[p_hi<alpha & slisa>0] <- "High-High"
    category[p_lo<alpha & slisa<0] <- "Low-Low"
    score_out <- setNames(rep(NA_real_,ncol(obj)),colnames(obj))
    cat_out <- setNames(rep(NA_character_,ncol(obj)),colnames(obj))
    score_out[ids] <- as.numeric(slisa)
    cat_out[ids] <- category
    obj[[paste0(score_name,"_sLISA")]] <- score_out[colnames(obj)]
    obj[[paste0(score_name,"_LISA_cat")]] <- cat_out[colnames(obj)]
  }
  objects[[id]] <- obj
  message("LISA completed: ",id)
}

list2env(objects, envir=.GlobalEnv)

###############################################################################
# AGGREGATION SCORE (6 immediate neighbours, centre excluded)
###############################################################################

# Specify LISA mask of interest (cell type / state or signature)
aggregation_reference_columns <- c("MES2_broad_LISA_cat")

# Return tissue-level mean
calc_neighbour_fraction <- function(obj, obj_id, niche_col, target_col,
                                    centre_label="High-High", target_label="High-High",
                                    eligible=NULL, include_centre=FALSE) {
  m <- obj@meta.data
  if (!all(c(niche_col,target_col) %in% colnames(m))) return(NA_real_)
  nn <- get_cached_adjacent_neighbours(obj_id)
  if (is.null(nn)) return(NA_real_)
  centres <- intersect(names(nn),rownames(m)[!is.na(m[[niche_col]]) & m[[niche_col]]==centre_label])
  if (!is.null(eligible)) centres <- intersect(centres,rownames(m)[eligible])
  if (!length(centres)) return(NA_real_)
  fracs <- vapply(centres,function(id) {
    neighbours <- nn[[id]]
    if (include_centre) neighbours <- c(id, neighbours)
    if (!is.null(eligible)) neighbours <- intersect(neighbours,rownames(m)[eligible])
    vals <- m[neighbours,target_col,drop=TRUE]
    vals <- vals[!is.na(vals)]
    if (!length(vals)) return(NA_real_)
    mean(vals==target_label)
  }, numeric(1))
  if (all(is.na(fracs))) return(NA_real_)
  mean(fracs,na.rm=TRUE)
}

aggregation_results <- data.frame()
{
  rows <- list()
  for (ref in aggregation_reference_columns) for (id in names(objects)) {
    
    score <- calc_neighbour_fraction(objects[[id]],id,ref,ref)
    
    rows[[length(rows)+1]] <- data.frame(Object=id,Dataset=dataset_for(id), Reference=ref,Aggregation=score)
  }
  if (length(rows)) aggregation_results <- bind_rows(rows)
  write_result(aggregation_results,"aggregation_by_tissue.csv")
}

###############################################################################
# MANDERS ANALYSIS, PERMUTATIONS AND PLOTS
# Supports signature scores with "_LISA_cat"
###############################################################################

# "mapping" = use manually curated cell state niche_sample_mapping (based on aggregation score > 0.67)
# "custom" = specify your own LISA categories and tissues
analysis_mode <- "mapping"

# Custom settings (only used when analysis_mode = "custom")
custom_niches <- c("MES2_broad_LISA_cat")
custom_tissues <- c("T243", "T248", "GBM_ZH881T1", "SANTB00367")

# signature scores of interest
manders_target_scores <- c("Hypoxia_avg_Score")

# info to retrieve individual gene expression
gene_assay <- "Spatial"
gene_layer <- "data"

# settings
apply_cnv_to_manders <- TRUE # This will apply a filter for Non-malignant spots in NPC2 niche analysis
n_permutations <- 10000
set.seed(1)
run_permutation <- TRUE  # TRUE = run permutations; FALSE = skip
consistency_threshold <- 0.70  # Minimum fraction of tissues significantly enriched
fdr_threshold <- 0.05          # Significance threshold

# OUTPUT FILENAMES 

# Combine target gene/signature names
target_name <- paste(manders_target_scores, collapse="_")

# Identify whether analysis uses mapping or custom niches
niche_name <- if (analysis_mode == "mapping") {
  "mapping"
} else {
  paste(custom_niches, collapse="_")
}

# Remove _LISA_cat suffix from custom niche names
niche_name <- gsub("_LISA_cat", "", niche_name, fixed=TRUE)

# Generate filename prefix
file_prefix <- paste0("Manders_", target_name, "_", niche_name)

# SELECT NICHES AND TISSUES 

if (analysis_mode == "mapping") {
  selected_niche_mapping <- niche_sample_mapping
} else if (analysis_mode == "custom") {
  selected_niche_mapping <- setNames(rep(list(custom_tissues), length(custom_niches)), custom_niches)
} else {
  stop("analysis_mode must be 'mapping' or 'custom'")
}

get_selected_tissues <- function(niche) {
  ids <- intersect(selected_niche_mapping[[niche]], names(objects))
  ids[vapply(ids, function(id) niche %in% colnames(objects[[id]]@meta.data), logical(1))]
}

# EXTRACT TARGET EXPRESSION

get_target_expression <- function(obj, target) {
  m <- obj@meta.data
  if (target %in% colnames(m)) {
    return(as.numeric(m[[target]]))
  }
  if (!gene_assay %in% Assays(obj)) return(NULL)
  if (!target %in% rownames(obj[[gene_assay]])) return(NULL)
  expr <- FetchData(obj, vars=target, cells=rownames(m), assay=gene_assay, layer=gene_layer, clean=FALSE)
  as.numeric(expr[rownames(m), 1])
}

# MANDERS ANALYSIS ----

# Denominator: target expression within target HH
# Numerator: target expression within both niche HH and target HH
# Both apply malignant mask if configured.

manders_results <- data.frame()
{
  rows <- list()
  for (niche in names(selected_niche_mapping)) {
    for (id in get_selected_tissues(niche)) {
      obj <- objects[[id]]
      m <- obj@meta.data
      # Apply CNV filtering ONLY to NPC2 reference niche spots
      eligible <- if (apply_cnv_to_manders && niche == "NPC2_broad_LISA_cat") {
        malignant_mask_for(obj,id)
      } else {
        rep(TRUE,nrow(m))
      }
      cell_hh <- !is.na(m[[niche]]) & m[[niche]]=="High-High" & eligible
      for (target in manders_target_scores) {
        tcat <- paste0(target,"_LISA_cat")
        if (!tcat %in% names(m)) next
        expression <- get_target_expression(obj,target)
        if (is.null(expression)) next
        t_hh <- !is.na(m[[tcat]]) & m[[tcat]]=="High-High"
        num <- sum(expression[cell_hh & t_hh],na.rm=TRUE)
        den <- sum(expression[t_hh],na.rm=TRUE)
        prop <- if (den==0 || !is.finite(den)) NA_real_ else num/den
        rows[[length(rows)+1]] <- data.frame(Object=id, Dataset=dataset_for(id), Metadata_Column=niche,
                                             Score_Column=target, Co_localizing_Expression=num, Total_Expression=den, Proportion=prop)
      }
    }
  }
  if (length(rows)) manders_results <- bind_rows(rows)
  write_result(manders_results,paste0(file_prefix,"_by_tissue.csv"))
  if (nrow(manders_results)) {
    summary <- manders_results |>
      group_by(Metadata_Column,Score_Column,Dataset) |>
      summarise(Mean_Proportion=mean(Proportion,na.rm=TRUE),
                N_Tissues=sum(!is.na(Proportion)),.groups="drop")
    write_result(summary,paste0(file_prefix,"_summary_by_dataset.csv"))
    
    
    # PLOT MANDERS RESULTS 
    
    # Define cell-state order for plotting
    cellstate_order <- c("MES2_broad_LISA_cat", "MES1_broad_LISA_cat", "AC_broad_LISA_cat",
                         "OPC_broad_LISA_cat", "NPC1_broad_LISA_cat", "NPC2_broad_LISA_cat")
    
    # Apply ordering to plot data
    plot_data <- manders_results %>%
      mutate(Metadata_Column = factor(Metadata_Column, levels=cellstate_order))
    
    # Generate plot
    p <- ggplot(plot_data,aes(Metadata_Column,Proportion,colour=Dataset))+
      geom_jitter(width=.15,height=0,size=2,alpha=.85)+
      stat_summary(fun=mean,geom="point",shape=18,size=3,colour="black")+
      facet_wrap(~Score_Column)+theme_classic()+
      theme(axis.text.x=element_text(angle=45,hjust=1))+
      labs(x="Cell-state niche",y="Manders proportion")
    
    ggsave(file.path(output_dir,paste0(file_prefix,"_by_niche.svg")),p,width=11,height=5)
  }
}


# PLOT MANDERS RESULTS WITH BOXPLOTS ----

# Generate boxplot with individual tissue datapoints coloured by dataset
p_box <- ggplot(plot_data,aes(x=Metadata_Column,y=Proportion))+
  geom_boxplot(width=0.55,fill="white",colour="black", alpha=0.6,outlier.shape=NA)+
  geom_jitter(aes(colour=Dataset),width=0.15,height=0, size=2,alpha=0.85)+
  facet_wrap(~Score_Column)+
  theme_classic()+
  theme(axis.text.x=element_text(angle=45,hjust=1))+
  labs(x="Cell-state niche",y="Manders proportion",colour="Dataset")

print(p_box)

# Export boxplot
ggsave(file.path(output_dir,paste0(file_prefix,"_by_niche_boxplot.svg")), p_box,width=11,height=5)


# MANDERS PERMUTATION ANALYSIS ----

manders_perm_results <- data.frame()
{
  rows <- list()
  for (niche in names(selected_niche_mapping)) {
    for (id in get_selected_tissues(niche)) {
      obj <- objects[[id]]
      m <- obj@meta.data
      eligible <- if (apply_cnv_to_manders && niche == "NPC2_broad_LISA_cat") {
        malignant_mask_for(obj,id)
      } else {
        rep(TRUE,nrow(m))
      }
      niche_hh <- !is.na(m[[niche]]) & m[[niche]]=="High-High" & eligible
      ids <- seq_len(nrow(m))
      n_hh <- sum(niche_hh)
      if (n_hh==0 || !length(ids)) next
      for (target in manders_target_scores) {
        catcol <- paste0(target,"_LISA_cat")
        if (!catcol %in% names(m)) next
        x <- get_target_expression(obj,target)
        if (is.null(x)) next
        t_hh <- !is.na(m[[catcol]]) & m[[catcol]]=="High-High"
        den <- sum(x[t_hh],na.rm=TRUE)
        obs <- if (den==0 || !is.finite(den)) NA_real_ else sum(x[niche_hh & t_hh],na.rm=TRUE)/den
        if (is.na(obs)) {
          p <- NA_real_
        } else {
          null <- replicate(n_permutations,{
            shuffled <- sample(ids,n_hh,replace=FALSE)
            sum(x[shuffled[t_hh[shuffled]]],na.rm=TRUE)/den
          })
          p <- mean(null>=obs)
        }
        rows[[length(rows)+1]] <- data.frame(Object=id, Dataset=dataset_for(id), Metadata_Column=niche,
                                             Score_Column=target, Observed_Proportion=obs, N_Cellstate_HH=n_hh, N_Pathway_HH=sum(t_hh),
                                             N_Universe=length(ids), Empirical_P=p)
      }
    }
  }
  if (length(rows)) manders_perm_results <- bind_rows(rows)
  if (nrow(manders_perm_results)) {
    manders_perm_results$FDR <- p.adjust(manders_perm_results$Empirical_P,method="BH")
  }
  write_result(manders_perm_results,paste0(file_prefix,"_permutation.csv"))
}

# PATHWAY/SIGNATURE CONSISTENCY (i.e. identify signatures that are significant in >70 tissues profiled per niche) ----

if (nrow(manders_perm_results)) {
  perm_results_clean <- manders_perm_results %>%
    mutate(Significant = !is.na(FDR) & FDR < fdr_threshold,
           Niche = gsub("_broad_LISA_cat$", "", Metadata_Column))
  pathway_consistency <- perm_results_clean %>%
    group_by(Niche,Score_Column) %>%
    summarise(N_Tissues = n(), N_Significant = sum(Significant,na.rm=TRUE),
              Fraction_Significant = N_Significant/N_Tissues, .groups = "drop")
  consistent_pathways <- pathway_consistency %>%
    filter(Fraction_Significant >= consistency_threshold) %>%
    arrange(Niche,desc(Fraction_Significant))
  print(consistent_pathways)
  write_result(pathway_consistency, paste0(file_prefix,"_pathway_consistency_all.csv"))
  write_result(consistent_pathways, paste0(file_prefix,"_pathways_consistent_70percent.csv"))
}

######################################################################################################
# MANDERS - GENE EXPRESSION WITHIN LISA-DEFINED CELL-STATE NICHES
# Proportion of total tissue expression located within niche HH spots (i.e. raw scores not LISA_cat)
######################################################################################################

# Genes of interest
genes <- c("DCK", "TK1", "UCK1", "UCK2", "ENPP1", "NT5E")

# Niches to analyse (NULL = all manually curated niches)
selected_niches <- NULL
# selected_niches <- c("MES1_broad_LISA_cat", "MES2_broad_LISA_cat")

# Gene expression info
gene_assay <- "Spatial"
expression_layer <- "data"

# Permutation settings
run_permutation <- TRUE   # TRUE = run permutations; FALSE = skip
n_permutations <- 10000
apply_cnv_to_permutation <- TRUE
set.seed(1)

# SELECT NICHES AND TISSUES ----

# Use manually curated mapping from master setup
selected_niche_mapping <- niche_sample_mapping
if (!is.null(selected_niches)) {
  selected_niche_mapping <- selected_niche_mapping[intersect(names(selected_niche_mapping), selected_niches)
  ]
}

# Retrieve selected tissues containing niche metadata
get_selected_tissues <- function(niche) {
  ids <- intersect(selected_niche_mapping[[niche]], names(objects))
  ids[vapply(ids, function(id) niche %in% colnames(objects[[id]]@meta.data), logical(1))]
}

# CALCULATE EXPRESSION PROPORTIONS ----

results <- data.frame()
rows <- list()

for (metadata_column in names(selected_niche_mapping)) {
  for (object_name in get_selected_tissues(metadata_column)) {
    seurat_obj <- objects[[object_name]]
    metadata <- seurat_obj@meta.data[[metadata_column]]
    expression_matrix <- GetAssayData(seurat_obj, assay=gene_assay, layer=expression_layer)
    niche_positive <- !is.na(metadata) & metadata=="High-High"
    if (metadata_column == "NPC2_broad_LISA_cat") {
      niche_positive <- niche_positive & malignant_mask_for(seurat_obj,object_name)
    }
    for (gene_name in genes) {
      if (!gene_name %in% rownames(expression_matrix)) {
        warning("Gene ",gene_name," not found in ",object_name)
        next
      }
      co_localizing_expression <- sum(expression_matrix[gene_name,niche_positive], na.rm=TRUE)
      total_expression <- sum(expression_matrix[gene_name,],na.rm=TRUE)
      proportion_co_localizing <- if (total_expression>0) {
        co_localizing_expression/total_expression
      } else {
        NA_real_
      }
      rows[[length(rows)+1]] <- data.frame(Object=object_name, Gene=gene_name,
                                           Co_localizing_Expression=co_localizing_expression, Total_Expression=total_expression,
                                           Proportion=proportion_co_localizing, Metadata_Column=metadata_column)
    }
  }
}

if (length(rows)) results <- dplyr::bind_rows(rows)

# Display results
print(results)

# EXPORT RESULTS

write.csv(results, file.path(output_dir,"Gene_expression_all_LISA_niches.csv"), row.names=FALSE)


# PLOT RESULTS

# Specify gene to plot
gene_of_interest <- "UCK2"

# Select gene to plot and assign dataset labels
filtered_results <- results %>%
  filter(Gene == gene_of_interest) %>%
  mutate(Dataset = dataset_for(Object))

# Define cell-state order
metadata_order <- c("MES2_broad_LISA_cat", "MES1_broad_LISA_cat", "AC_broad_LISA_cat", "OPC_broad_LISA_cat",
                    "NPC1_broad_LISA_cat", "NPC2_broad_LISA_cat")

# Apply cell-state ordering
filtered_results <- filtered_results %>%
  mutate(Metadata_Column=factor(Metadata_Column,levels=metadata_order))

# Calculate mean proportion for each cell-state niche
means <- filtered_results %>%
  group_by(Metadata_Column) %>%
  summarise(mean_proportion=mean(Proportion,na.rm=TRUE),.groups="drop")

# Generate plot
p <- ggplot(filtered_results,aes(x=Metadata_Column,y=Proportion,colour=Dataset))+
  geom_jitter(width=0.15,height=0,size=2,alpha=0.85)+
  geom_point(data=means,aes(x=Metadata_Column,y=mean_proportion),
             inherit.aes=FALSE,shape=18,size=4,colour="black")+
  geom_segment(data=means, aes(x=as.numeric(Metadata_Column)-0.25, xend=as.numeric(Metadata_Column)+0.25,
                               y=mean_proportion,yend=mean_proportion), inherit.aes=FALSE,linewidth=0.8,colour="black")+
  theme_classic()+
  theme(axis.text.x=element_text(angle=45,hjust=1))+
  labs(title=paste("Proportion Co-localizing for",gene_of_interest), x="Cell-state niche",
       y="Proportion of total tissue gene expression", colour="Dataset")

print(p)

ggsave(file.path(output_dir,paste0("Gene_expression_",gene_of_interest,
                                   "_LISA_niches.svg")),p,width=8,height=5)

# PLOT RESULTS WITH BOXPLOTS

# Generate boxplot with individual tissue datapoints
p_box <- ggplot(filtered_results,aes(x=Metadata_Column,y=Proportion))+
  geom_boxplot(width=0.55,fill="white",colour="black", alpha=0.6,outlier.shape=NA)+
  geom_jitter(aes(colour=Dataset),width=0.15,height=0, size=2,alpha=0.85)+
  theme_classic()+
  theme(axis.text.x=element_text(angle=45,hjust=1))+
  labs(title=paste("Proportion Co-localizing for",gene_of_interest), x="Cell-state niche",
       y="Proportion of total tissue gene expression", colour="Dataset")

print(p_box)

# Export boxplot
ggsave(file.path(output_dir,paste0("Gene_expression_",gene_of_interest, "_LISA_niches_boxplot.svg")),
       p_box,width=8,height=5)

# GENE EXPRESSION PERMUTATION ANALYSIS ----

gene_perm_results <- data.frame()

if (run_permutation) {
  rows <- list()
  for (metadata_column in names(selected_niche_mapping)) {
    for (object_name in get_selected_tissues(metadata_column)) {
      seurat_obj <- objects[[object_name]]
      m <- seurat_obj@meta.data
      expression_matrix <- GetAssayData(seurat_obj, assay=gene_assay, layer=expression_layer)
      expression_matrix <- expression_matrix[,rownames(m),drop=FALSE]
      niche_hh <- !is.na(m[[metadata_column]]) & m[[metadata_column]]=="High-High"
      if (metadata_column == "NPC2_broad_LISA_cat") {
        niche_hh <- niche_hh & malignant_mask_for(seurat_obj,object_name)
      }
      ids <- seq_len(nrow(m))
      n_hh <- sum(niche_hh)
      if (n_hh==0 || !length(ids)) next
      for (gene_name in genes) {
        if (!gene_name %in% rownames(expression_matrix)) {
          warning("Gene ",gene_name," not found in ",object_name)
          next
        }
        x <- as.numeric(expression_matrix[gene_name,])
        den <- sum(x,na.rm=TRUE)
        obs <- if (den==0 || !is.finite(den)) NA_real_ else sum(x[niche_hh],na.rm=TRUE)/den
        if (is.na(obs)) {
          p <- NA_real_
          null_mean <- NA_real_
          null_sd <- NA_real_
        } else {
          null <- replicate(n_permutations,{
            shuffled <- sample(ids,n_hh,replace=FALSE)
            sum(x[shuffled],na.rm=TRUE)/den
          })
          p <- mean(null>=obs)
          null_mean <- mean(null)
          null_sd <- sd(null)
        }
        rows[[length(rows)+1]] <- data.frame(Object=object_name, Dataset=dataset_for(object_name),
                                             Metadata_Column=metadata_column, Gene=gene_name, Observed_Proportion=obs, Null_Mean=null_mean,
                                             Null_SD=null_sd, N_Niche_HH=n_hh, N_Universe=length(ids), Empirical_P=p)
      }
    }
  }
  if (length(rows)) gene_perm_results <- dplyr::bind_rows(rows)
  if (nrow(gene_perm_results)) {
    gene_perm_results$FDR <- p.adjust(gene_perm_results$Empirical_P,method="BH")
  }
  
  # Export tissue-level permutation results including FDR
  write.csv(gene_perm_results, file.path(output_dir,"Gene_expression_LISA_niches_permutation.csv"),
            row.names=FALSE)
}

# CONSISTENCY ACROSS TISSUES (i.e. identify genes that are significant in >70 tissues profiled per niche) ----)

if (run_permutation && nrow(gene_perm_results)) {
  consistency_threshold <- 0.70
  fdr_threshold <- 0.05
  gene_consistency <- gene_perm_results %>%
    mutate(Significant=!is.na(FDR) & FDR<fdr_threshold, Niche=gsub("_broad_LISA_cat$","",Metadata_Column)
    ) %>%
    group_by(Niche,Gene) %>%
    summarise(N_Tissues=n(), N_Significant=sum(Significant), Fraction_Significant=N_Significant/N_Tissues,
              .groups="drop")
  
  consistent_genes <- gene_consistency %>%
    filter(Fraction_Significant>=consistency_threshold) %>%
    arrange(Niche,desc(Fraction_Significant))
  
  print(consistent_genes)
  
  write.csv(gene_consistency, file.path(output_dir,"Gene_expression_LISA_niches_consistency_all.csv"),
            row.names=FALSE)
  
  write.csv(consistent_genes, file.path(output_dir,"Gene_expression_LISA_niches_consistent_70percent.csv"),
            row.names=FALSE)
}


###############################################################################
# NEIGHBOURHOOD COMPOSITION (NCS) ANALYSIS
###############################################################################

# "mapping" = use manually curated cell state niche_sample_mapping
# "custom" = specify your own reference niches and tissues
analysis_mode <- "mapping"

# Custom settings (only used when analysis_mode = "custom")
custom_niches <- c("Myeloid_broad_LISA_cat")
custom_tissues <- c("SANTB00345","SANTB00468")

# Neighbourhood target annotations
neighbour_target_columns <- c("Myeloid_broad_LISA_cat", "Pericytes_broad_LISA_cat", "Endothelial_broad_LISA_cat", "Oligodendrocyte_broad_LISA_cat", "Lymphocytes_broad_LISA_cat")

# CNV filtering applies only to NPC2 reference niche centres
apply_cnv_to_neighbourhood <- TRUE

# Permutation settings
run_permutation <- TRUE  # TRUE = run permutations; FALSE = skip
n_permutations <- 10000
set.seed(1)

# Reference niche ordering for plots
cellstate_order <- c("MES2_broad_LISA_cat", "MES1_broad_LISA_cat", "AC_broad_LISA_cat",
                     "OPC_broad_LISA_cat", "NPC1_broad_LISA_cat", "NPC2_broad_LISA_cat")

# SELECT NICHES AND TISSUES

if (analysis_mode == "mapping") {
  selected_niche_mapping <- niche_sample_mapping
} else if (analysis_mode == "custom") {
  selected_niche_mapping <- setNames(rep(list(custom_tissues), length(custom_niches)), custom_niches)
} else {
  stop("analysis_mode must be 'mapping' or 'custom'")
}

# Retrieve selected tissues containing reference niche metadata
get_selected_tissues <- function(niche) {
  ids <- intersect(selected_niche_mapping[[niche]], names(objects))
  ids[vapply(ids, function(id) {
    niche %in% colnames(objects[[id]]@meta.data)
  }, logical(1))]
}

# CALCULATE NEIGHBOUR FRACTION

# Returns tissue-level mean
# Aggregation excludes centre; NCS includes centre + all observed adjacent spots.
# CNV filtering applies only to reference niche centres, not neighbouring spots.

calc_neighbour_fraction <- function(obj, obj_id, niche_col, target_col, centre_label="High-High",
                                    target_label="High-High", eligible=NULL,
                                    include_centre=FALSE) {
  m <- obj@meta.data
  if (!all(c(niche_col,target_col) %in% colnames(m))) return(NA_real_)
  nn <- get_cached_adjacent_neighbours(obj_id)
  if (is.null(nn)) return(NA_real_)
  centres <- intersect(names(nn), rownames(m)[!is.na(m[[niche_col]]) & m[[niche_col]]==centre_label])
  if (!is.null(eligible))
    centres <- intersect(centres,rownames(m)[eligible])
  if (!length(centres)) return(NA_real_)
  fracs <- vapply(centres,function(id) {
    neighbours <- nn[[id]]
    if (include_centre) neighbours <- c(id, neighbours)
    vals <- m[neighbours,target_col,drop=TRUE]
    vals <- vals[!is.na(vals)]
    if (!length(vals)) return(NA_real_)
    mean(vals==target_label)
  }, numeric(1))
  if (all(is.na(fracs))) return(NA_real_)
  mean(fracs,na.rm=TRUE)
}

# NCS ANALYSIS

ncs_results <- data.frame()

{
  rows <- list()
  for (niche in names(selected_niche_mapping)) {
    for (id in get_selected_tissues(niche)) {
      obj <- objects[[id]]
      mask <- if (apply_cnv_to_neighbourhood &&
                  niche == "NPC2_broad_LISA_cat") {
        malignant_mask_for(obj,id)
      } else {
        NULL
      }
      for (target in neighbour_target_columns) {
        value <- calc_neighbour_fraction(obj,id,niche,target, eligible=mask, include_centre=TRUE)
        rows[[length(rows)+1]] <- data.frame(Object=id, Dataset=dataset_for(id), Niche_Column=niche,
                                             Neighbor_Column=target, Proportion=value)
      }
    }
  }
  
  if (length(rows)) ncs_results <- bind_rows(rows)
  write_result(ncs_results,"ncs_by_tissue.csv")
  if (nrow(ncs_results)) {
    ncs_summary <- ncs_results |>
      group_by(Niche_Column,Neighbor_Column) |>
      summarise(Mean_NCS=mean(Proportion,na.rm=TRUE), N_Tissues=sum(!is.na(Proportion)), .groups="drop")
    write_result(ncs_summary,"ncs_summary.csv")
    ncs_summary <- ncs_summary %>%
      mutate(Niche_Column=factor(Niche_Column,levels=cellstate_order))
    
    # HEATMAP 
    heatmap <- ggplot(ncs_summary, aes(Niche_Column,Neighbor_Column,fill=Mean_NCS))+
      geom_tile(colour="white")+
      scale_fill_viridis_c(na.value="grey90")+
      theme_minimal()+
      theme(axis.text.x=element_text(angle=45,hjust=1))+
      labs(x="Reference niche", y="Neighbour annotation", fill="Mean NCS")
    ggsave(file.path(output_dir,"ncs_heatmap.svg"), heatmap,width=10,height=6)
    
    # PREPARE PLOT DATA
    ncs_plot_data <- ncs_results %>%
      filter(is.finite(Proportion)) %>%
      mutate(Niche_Column=factor(Niche_Column,levels=cellstate_order))
    ncs_plot_means <- ncs_plot_data %>%
      group_by(Niche_Column,Neighbor_Column) %>%
      summarise(Mean_NCS=mean(Proportion), .groups="drop")
    
    # SCATTER PLOT
    scatter <- ggplot(ncs_plot_data, aes(Niche_Column,Proportion,colour=Dataset))+
      geom_jitter(width=.15,height=0,alpha=.8)+
      geom_point(data=ncs_plot_means, aes(x=Niche_Column,y=Mean_NCS), inherit.aes=FALSE,
                 shape=18,colour="black",size=3)+
      facet_wrap(~Neighbor_Column)+
      theme_classic()+
      theme(axis.text.x=element_text(angle=45,hjust=1))+
      labs(x="Cell-state niche", y="Neighbourhood composition score")
    ggsave(file.path(output_dir,"ncs_by_niche.svg"), scatter,width=11,height=6)
    
    # BOXPLOT
    p_box <- ggplot(ncs_plot_data, aes(x=Niche_Column,y=Proportion))+
      geom_boxplot(width=0.55, fill="white", colour="black", alpha=0.6, outlier.shape=NA)+
      geom_jitter(aes(colour=Dataset), width=0.15, height=0, size=2, alpha=0.85)+
      facet_wrap(~Neighbor_Column)+
      theme_classic()+
      theme(axis.text.x=element_text(angle=45,hjust=1))+
      labs(x="Cell-state niche", y="Neighbourhood composition score", colour="Dataset")
    print(p_box)
    ggsave(file.path(output_dir,"ncs_by_niche_boxplot.svg"), p_box,width=11,height=6)
  }
}

# NCS PERMUTATION ANALYSIS ----
# Number of sampled centres matches observed reference niche centres,

ncs_perm_results <- data.frame()
if (run_permutation) {
  rows <- list()
  for (niche in names(selected_niche_mapping)) {
    for (id in get_selected_tissues(niche)) {
      obj <- objects[[id]]
      m <- obj@meta.data
      nn <- get_cached_adjacent_neighbours(id)
      if (is.null(nn)) next
      ids <- intersect(names(nn),rownames(m))
      mask <- if (apply_cnv_to_neighbourhood &&
                  niche == "NPC2_broad_LISA_cat") {
        malignant_mask_for(obj,id)
      } else {
        rep(TRUE,nrow(m))
      }
      centres <- intersect(ids, rownames(m)[!is.na(m[[niche]]) & m[[niche]]=="High-High"])
      centres <- intersect(centres,rownames(m)[mask])
      if (!length(centres)) next
      for (target in neighbour_target_columns) {
        if (!target %in% names(m)) next
        per_spot <- vapply(ids,function(centre) {
          nbr <- c(centre,nn[[centre]])
          vals <- m[nbr,target,drop=TRUE]
          vals <- vals[!is.na(vals)]
          if (!length(vals)) NA_real_
          else mean(vals=="High-High")
        },numeric(1))
        observed <- mean(per_spot[centres],na.rm=TRUE)
        eligible_centres <- names(per_spot)[!is.na(per_spot)]
        n_selected <- sum(centres %in% eligible_centres)
        if (!is.finite(observed) || n_selected==0 || n_selected>length(eligible_centres)) next
        null <- replicate(n_permutations, mean(sample(per_spot[eligible_centres], size=n_selected,
                                                      replace=FALSE)))
        rows[[length(rows)+1]] <- data.frame(Object=id, Dataset=dataset_for(id), Niche_Column=niche,
                                             Neighbor_Column=target, Observed_NCS=observed, N_Centres=n_selected,
                                             Empirical_P=mean(null>=observed))
      }
    }
  }
  
  if (length(rows)) ncs_perm_results <- bind_rows(rows)
  if (nrow(ncs_perm_results)) {
    ncs_perm_results$FDR <- p.adjust(ncs_perm_results$Empirical_P, method="BH")
  }
  
  write_result(ncs_perm_results,"ncs_permutation.csv")
}

######################################################################################################
# TRIANGLE HEATMAP OF NCS RESULTS
# Uses merged malignant cell state and non-malignant cell type NCS analysis
######################################################################################################

# Load CSV file
NCS_data <- read_csv("Path_to_file/Combined_NSC_non_malignant_cells.csv")

# Specify cell type order
malignant_types <- c("MES2", "MES1", "AC", "OPC", "NPC1", "NPC2")

non_malignant_types <- c("Myeloid", "Pericytes", "Endothelial", "Oligodendrocyte", "Lymphocytes")

# Colour scale
low_colour <- "#FFFFFF"
high_colour <- "#6A0080"

# Display NCS values within triangles
show_values <- TRUE

# PREPARE DATA

# Remove suffix from cell type names
NCS_data <- NCS_data %>%
  mutate(Niche = sub("_broad_LISA_cat$", "", Niche_Column),
         Neighbor = sub("_broad_LISA_cat$", "", Neighbor_Column))

# Assign direction and standardise cell type pairs
plot_data <- NCS_data %>%
  mutate(Direction = case_when(Niche %in% non_malignant_types & Neighbor %in% malignant_types ~ "Upper",
                               Niche %in% malignant_types & Neighbor %in% non_malignant_types ~ "Lower"), Malignant = if_else(
                                 Direction == "Upper", Neighbor, Niche), Non_malignant = if_else(Direction == "Upper", Niche, Neighbor)
  ) %>%
  filter(!is.na(Direction)) %>%
  mutate(x = match(Malignant, malignant_types), y = match(Non_malignant, rev(non_malignant_types)),
         Triangle_ID = row_number())

# GENERATE TRIANGLE COORDINATES

triangle_data <- bind_rows(
  lapply(seq_len(nrow(plot_data)), function(i) {
    d <- plot_data[i, ]
    if (d$Direction == "Upper") {
      # Upper-left triangle
      x_coords <- c(d$x - 0.5, d$x + 0.5, d$x - 0.5)
      y_coords <- c(d$y + 0.5, d$y + 0.5, d$y - 0.5)
    } else {
      # Lower-right triangle
      x_coords <- c(d$x + 0.5, d$x + 0.5, d$x - 0.5)
      y_coords <- c(d$y + 0.5, d$y - 0.5, d$y - 0.5)
    }
    data.frame(x = x_coords, y = y_coords, Mean_NCS = d$Mean_NCS, Triangle_ID = d$Triangle_ID)
  })
)

# PREPARE VALUE LABELS

label_data <- plot_data %>%
  mutate(label_x = if_else(Direction == "Upper", x - 1/6, x + 1/6), label_y = if_else(
    Direction == "Upper", y + 1/6, y - 1/6), Label = sprintf("%.2f", Mean_NCS), Text_colour = if_else(
      Mean_NCS > 0.15, "white", "black"))

# PREPARE TISSUE COUNT LABELS

tissue_counts <- plot_data %>%
  filter(Direction == "Lower") %>%
  distinct(Malignant, N_Tissues)

x_labels <- paste0(malignant_types, "\n(n = ", tissue_counts$N_Tissues[
  match(malignant_types, tissue_counts$Malignant)], ")")

# PLOT SPLIT-TRIANGLE HEATMAP

p <- ggplot() +
  geom_polygon(data = triangle_data, aes(x = x, y = y, group = Triangle_ID, fill = Mean_NCS),
               colour = "white", linewidth = 0.5) +
  scale_fill_gradient(low = low_colour, high = high_colour,
                      limits = c(0, max(plot_data$Mean_NCS, na.rm = TRUE)), name = "Mean NCS") +
  scale_x_continuous(breaks = seq_along(malignant_types), labels = x_labels, position = "top",
                     expand = c(0, 0)) +
  scale_y_continuous(breaks = seq_along(non_malignant_types), labels = rev(non_malignant_types),
                     expand = c(0, 0)) +
  coord_fixed() +
  labs(x = NULL, y = NULL, caption = paste0("Upper-left: Non-malignant niche to malignant neighbour",
                                            "Lower-right: Malignant niche to non-malignant neighbour")) +
  theme_minimal(base_size = 12) +
  theme(panel.grid = element_blank(), axis.text.x = element_text(colour = "black", face = "bold", size = 11
  ), axis.text.y = element_text(colour = "black", size = 11), axis.ticks = element_blank(),
  legend.position = "right", plot.caption = element_text(hjust = 0, size = 9))

# Add numerical values if requested
if (show_values) {
  p <- p +
    geom_text(data = label_data, aes(x = label_x, y = label_y, label = Label, colour = Text_colour),
              size = 3) +
    scale_colour_identity()
}

# Display plot
print(p)

ggsave(file.path(output_dir, "Non_malignant_NCS_split_heatmap.svg"),
       plot = p, width = 10, height = 10, device = "svg")


##########################################################################################
# RELATIVE SIGNATURE EXPRESSION WITHIN CELL-STATE NICHES (used for the hypoxia signature)
##########################################################################################
# Relative expression of signature scores is applied to manually curated cell state niche_sample_mapping

# specify signature of interest
signature_score <- "Hypoxia_avg_"

apply_cnv_filter <- TRUE # Applied to the NPC2 niche

# CALCULATE RELATIVE EXPRESSION

rows <- list()
for (niche in names(niche_sample_mapping)) {
  message("Processing niche: ", niche)
  eligible_tissues <- get_eligible(objects, niche)
  for (id in eligible_tissues) {
    message("  Processing tissue: ", id)
    obj <- objects[[id]]
    m <- obj@meta.data
    if (!signature_score %in% colnames(m)) {
      warning("Missing signature score in: ", id)
      next
    }
    expression <- m[[signature_score]]
    eligible <- if (apply_cnv_filter && niche == "NPC2_broad_LISA_cat") {
      malignant_mask_for(obj, id)
    } else {
      rep(TRUE, nrow(m))
    }
    niche_hh <- !is.na(m[[niche]]) &
      m[[niche]] == "High-High" &
      eligible
    if (!any(niche_hh)) {
      warning("No eligible niche spots: ", id, " - ", niche)
      next
    }
    mean_tissue <- mean(expression, na.rm = TRUE)
    mean_niche <- mean(expression[niche_hh], na.rm = TRUE)
    relative_expression <- if (is.finite(mean_tissue) && is.finite(mean_niche) && mean_tissue != 0
    ) {
      mean_niche / mean_tissue
    } else {
      NA_real_
    }
    rows[[length(rows) + 1]] <- data.frame(Object = id, Dataset = dataset_for(id), Metadata_Column = niche,
                                           Niche = gsub("_broad_LISA_cat$", "", niche), Score_Column = signature_score, N_Tissue_Spots = nrow(m),
                                           N_Niche_Spots = sum(niche_hh), Mean_Tissue_Expression = mean_tissue,
                                           Mean_Niche_Expression = mean_niche, Relative_Expression = relative_expression)
  }
}

# Combine results
relative_expression_results <- bind_rows(rows)
if (!nrow(relative_expression_results)) {
  stop("No valid tissue-niche results generated.")
}

# Display results
print(relative_expression_results)

# Export results
write_result(relative_expression_results, paste0(signature_score, "_relative_expression_by_tissue.csv"))

# SUMMARISE BY NICHE 

relative_expression_summary <- relative_expression_results %>%
  group_by(Niche, Score_Column) %>%
  summarise(Mean_Relative_Expression = mean(Relative_Expression, na.rm = TRUE),
            Median_Relative_Expression = median(Relative_Expression, na.rm = TRUE),
            SD_Relative_Expression = sd(Relative_Expression, na.rm = TRUE),
            N_Tissues = sum(!is.na(Relative_Expression)), .groups = "drop")

print(relative_expression_summary)

write_result(relative_expression_summary, paste0(signature_score, "_relative_expression_summary.csv"))

# PLOT RELATIVE SIGNATURE EXPRESSION

cellstate_order <- c("MES2", "MES1", "AC", "OPC", "NPC1", "NPC2")

plot_data <- relative_expression_results %>%
  mutate(Niche = factor(Niche, levels = cellstate_order))

p_relative <- ggplot(plot_data, aes(x = Niche, y = Relative_Expression)) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_boxplot(width = 0.55, fill = "white", colour = "black", alpha = 0.6, outlier.shape = NA) +
  geom_jitter(aes(colour = Dataset), width = 0.15, height = 0, size = 2, alpha = 0.85) +
  theme_classic() +
  labs(x = "Cell-state niche", y = "Relative signature expression", colour = "Dataset",
       title = signature_score)

print(p_relative)

ggsave(file.path(output_dir, paste0(signature_score, "_relative_expression_boxplot.svg")), p_relative,
       width = 7, height = 5)

# ONE-WAY ANOVA 

anova_model <- aov(Relative_Expression ~ Niche, data = plot_data)

anova_results <- summary(anova_model)

print(anova_results)

# Export ANOVA results
write.csv(as.data.frame(anova_results[[1]]), file.path(output_dir,
                                                       paste0(signature_score, "_ANOVA_results.csv")), row.names = TRUE)

# TUKEY POST-HOC TESTS 

tukey_results <- TukeyHSD(anova_model, which = "Niche", conf.level = 0.95)

print(tukey_results)

tukey_df <- as.data.frame(tukey_results$Niche)
tukey_df$Comparison <- rownames(tukey_df)
rownames(tukey_df) <- NULL

# Rename and reorder columns
tukey_df <- tukey_df %>%
  rename(Mean_Difference = diff, Lower_CI = lwr, Upper_CI = upr, Adjusted_P_Value = `p adj`) %>%
  select(Comparison, Mean_Difference, Lower_CI, Upper_CI, Adjusted_P_Value) %>%
  mutate(Significance = case_when(Adjusted_P_Value < 0.0001 ~ "****", Adjusted_P_Value < 0.001  ~ "***",
                                  Adjusted_P_Value < 0.01   ~ "**", Adjusted_P_Value < 0.05   ~ "*", TRUE ~ "ns"))

print(tukey_df)

# Export Tukey results
write.csv(tukey_df, file.path(output_dir, paste0(signature_score, "_Tukey_results.csv")), row.names = FALSE)