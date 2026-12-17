###############################################################################
# Tumor region proteomics analysis
###############################################################################

# Libraries ----
library(readr)
library(multcomp)
library(dplyr)
library(tidyr)
library(ggplot2)
library(svglite)

# Set up directories
input_dir <- "Path_to_file"
output_dir <- "Path_to_file"

###############################################################################
# DATA IMPORT AND GENE ANNOTATION
###############################################################################

df <- read_csv(file.path(input_dir, "Averaged_patient_proteomics_data.csv"))

# Extract gene names from FASTA headers
df$Gene_Name <- sapply(df$`Fasta headers`, function(x) {
  match <- regmatches(x, regexpr("GN=[A-Za-z0-9]+", x))
  if (length(match) > 0) {
    gsub("GN=", "", match)
  } else {
    NA
  }
})

# Format dataframe and remove missing gene annotations
df <- df[, c("Gene_Name", setdiff(names(df), "Gene_Name"))]
df <- df[, !colnames(df) %in% c("Protein IDs", "Fasta headers")]
df <- df[!is.na(df$Gene_Name) & df$Gene_Name != "", ]
rownames(df) <- NULL
df$Gene_Name <- unname(df$Gene_Name)

###############################################################################
# SHARED FUNCTIONS AND PARAMETERS
###############################################################################

# Specify tumour regions
tumour_regions <- c("LE", "IT", "CT", "MVP", "PAN")

# Tumour region colours
region_colours <- c("LE"="#ff7f0e", "IT"="#d62728", "CT"="#1f77b4",
                    "MVP"="#9467bd", "PAN"="#2ca02c")

# Remove outliers using the interquartile range method
remove_outliers <- function(x) {
  Q1 <- quantile(x, probs=0.25, na.rm=TRUE)
  Q3 <- quantile(x, probs=0.75, na.rm=TRUE)
  IQR <- Q3 - Q1
  
  lower_bound <- Q1 - 1.5 * IQR
  upper_bound <- Q3 + 1.5 * IQR
  
  outliers <- which(x < lower_bound | x > upper_bound)
  x[outliers] <- NA_real_
  return(x)
}

###############################################################################
# AVERAGE PROTEIN ABUNDANCE BY TUMOUR REGION (OUTLIERS REMOVED)
###############################################################################

# Specify genes of interest
genes_of_interest <- c("ECHS1", "ALDH2", "HADHB", "CPT2", "ALDH9A1",
                       "ACADM", "BBOX1", "ECI2", "ECI1", "ACADVL")

# Subset proteomic data
df_subset <- df[df$Gene_Name %in% genes_of_interest, ]

# Initialise results
df_avg <- data.frame(Gene_Name=df_subset$Gene_Name)

# CALCULATE REGIONAL AVERAGE PROTEIN ABUNDANCE ----

for (region in tumour_regions) {
  region_columns <- grep(paste0("Average ", region, "-Patient"),
                         names(df_subset), value=TRUE)
  
  region_data <- as.matrix(sapply(df_subset[, region_columns], as.numeric))
  
  # Remove outliers independently for each protein
  region_data_clean <- t(apply(region_data, 1, remove_outliers))
  
  df_avg[[paste0("Average_", region)]] <- rowMeans(region_data_clean, na.rm=TRUE)
  
  message("Regional averaging completed: ", region)
}

# Display results
print(df_avg)

# Export average protein abundance
write.csv(df_avg,
          file.path(output_dir, "Average_regional_protein_abundance.csv"),
          row.names=FALSE)

###############################################################################
# INDIVIDUAL PROTEIN CHARACTERISATION (OUTLIERS REMOVED)
###############################################################################

# Specify protein of interest independently of genes_of_interest
protein_of_interest <- "GCLC"

# Retrieve protein from the original proteomic dataset
protein_data <- df %>% filter(Gene_Name == protein_of_interest)

if (nrow(protein_data) == 0) {
  stop("Protein not found: ", protein_of_interest)
}

if (nrow(protein_data) > 1) {
  stop("Multiple protein entries found for: ", protein_of_interest)
}

# PREPARE PATIENT-LEVEL DATA ----

pattern <- paste0("Average ", tumour_regions, "-Patient", collapse="|")
patient_columns <- grep(pattern, names(protein_data), value=TRUE)

if (!length(patient_columns)) {
  stop("No patient columns found for the specified tumour regions.")
}

long_data <- protein_data[, c("Gene_Name", patient_columns)] %>%
  pivot_longer(cols=all_of(patient_columns), names_to="Patient", values_to="Value") %>%
  mutate(Tumour_Region=gsub("Average (.*)-Patient.*", "\\1", Patient),
         Value=as.numeric(Value),
         Tumour_Region=factor(Tumour_Region, levels=tumour_regions))

# Remove outliers independently for each tumour region
long_data <- long_data %>%
  group_by(Tumour_Region) %>%
  mutate(Value=remove_outliers(Value)) %>%
  ungroup() %>%
  filter(!is.na(Value))

# Calculate regional mean protein abundance
means <- long_data %>%
  group_by(Tumour_Region) %>%
  summarise(mean_value=mean(Value, na.rm=TRUE), .groups="drop")

###############################################################################
# ONE-WAY ANOVA AND TUKEY POST-HOC TESTS
###############################################################################

# One-way ANOVA
anova_result <- aov(Value ~ Tumour_Region, data=long_data)
anova_results <- summary(anova_result)

print(anova_results)

# Tukey post-hoc tests
tukey_result <- glht(anova_result, linfct=mcp(Tumour_Region="Tukey"))
tukey_results <- summary(tukey_result)

print(tukey_results)

###############################################################################
# REGIONAL PROTEIN ABUNDANCE BOXPLOT
###############################################################################

p <- ggplot(long_data, aes(x=Tumour_Region, y=Value)) +
  geom_boxplot(width=0.55, fill="white", colour="black",
               alpha=0.6, outlier.shape=NA) +
  geom_jitter(aes(colour=Tumour_Region), width=0.15, height=0,
              size=2, alpha=0.85) +
  scale_colour_manual(values=region_colours) +
  theme_classic() +
  theme(legend.position="none",
        axis.text.x=element_text(angle=45, hjust=1)) +
  labs(title=protein_of_interest,
       x="Tumour region", y="Protein abundance")

print(p)

# Export boxplot
ggsave(file.path(output_dir, paste0(protein_of_interest, "_regional_protein_abundance.svg")),
       p, width=5, height=5, device=svglite::svglite)