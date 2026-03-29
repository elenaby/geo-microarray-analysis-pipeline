# # # Install BiocManager if not already installed
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

# # Install the required packages
# BiocManager::install("pd.clariom.d.human")
BiocManager::install("GEOquery")
BiocManager::install("tidyverse")
BiocManager::install("dplyr")
BiocManager::install("affy")
BiocManager::install("oligo")

install.packages("R.utils")
# install.packages("tibble")

# # Load the required packages
library(affy)
library(GEOquery)
library(tidyverse)
library(dplyr)
library(R.utils)
library(oligo)
library(GEOquery)
library(affy)
library(R.utils)     # for gunzip()
library(dplyr)
library(tidyr)
library(magrittr)    # for %>%

# Step 1: Download GEO data (if not done already)
gse <- getGEO("GSE30161", GSEMatrix = TRUE)

# Step 2: Extract phenotype (clinical) data and save to CSV
clinical_data <- pData(gse[[1]])
write.csv(clinical_data,
          file = "C:/Projects/R projects/CC_Ovarian_project/clinical_path_data_30161.csv",
          row.names = TRUE)

# Step 3: Untar raw CEL files archive (only if not already extracted)
untar("C:/Projects/R projects/CC_Ovarian_project/Databases/GSE30161_RAW.tar",
      exdir = "C:/Projects/R projects/CC_Ovarian_project/Databases/untar_GSE30161")

# Step 4: List all CEL.gz files in the extracted folder
gz_dir <- "C:/Projects/R projects/CC_Ovarian_project/Databases/untar_GSE30161"
cel_files_gz <- list.files(gz_dir, pattern = "\\.CEL\\.gz$", full.names = TRUE)

# Step 5: Decompress all .CEL.gz files (keep original .gz files)
for (gz_file in cel_files_gz) {
  cel_file <- sub("\\.gz$", "", gz_file)
  if (!file.exists(cel_file)) {
    gunzip(gz_file, remove = FALSE)
  } else {
    message(paste("Skipping already decompressed file:", cel_file))
  }
}

# Step 6: Get the list of unzipped CEL file paths
cel_files <- gsub("\\.gz$", "", cel_files_gz)

# Step 7: Read Affy CEL files
affy_data <- ReadAffy(filenames = cel_files)

# Optional: check class and summary
print(class(affy_data))
print(summary(affy_data))

# Step 8: Normalize expression data using RMA
normalised.data <- affy::rma(affy_data)
normalised.exprs <- as.data.frame(exprs(normalised.data))

# Step 9: Extract feature data (probe IDs and gene symbols) from GEO object
feature.data <- gse$GSE30161_series_matrix.txt.gz@featureData@data
feature.data <- feature.data[, c("ID", "Gene Symbol")]
print(head(feature.data))

# Step 10: Merge normalized expression data with feature data by probe ID
normalised.e <- normalised.exprs %>%
  rownames_to_column(var = "ID") %>%
  inner_join(feature.data, by = "ID")

# Step 11: Extract metadata and subset relevant columns
metadata <- pData(phenoData(gse[[1]]))
metadata.subset <- metadata %>%
  select(
    geo_accession,
    characteristics_ch1.1,
    characteristics_ch1.4,
    characteristics_ch1.5,
    characteristics_ch1.6,
    characteristics_ch1.8,
    characteristics_ch1.15,
    characteristics_ch1.17,
    characteristics_ch1.18,
    characteristics_ch1.19,
    characteristics_ch1.20
  )

# Step 12: Clean sample names in expression data to match geo_accession
colnames(normalised.e) <- gsub(".CEL", "", colnames(normalised.e))
colnames(normalised.e) <- gsub("_.*", "", colnames(normalised.e))

# Rename "Gene Symbol" column to "gene" for convenience
colnames(normalised.e)[colnames(normalised.e) == "Gene Symbol"] <- "gene"
print(head(colnames(normalised.e)))

# Step 13: Reshape expression data to long format
normalised.e_long <- normalised.e %>%
  pivot_longer(cols = -c(ID, gene), names_to = "samples", values_to = "Expression")

# Step 14: Select needed columns only
normalised.modified <- normalised.e_long %>%
  select(samples, Expression, gene)

# Step 15: Merge expression data with metadata on sample accession
dat.long <- merge(normalised.modified, metadata.subset,
                  by.x = "samples", by.y = "geo_accession",
                  all.x = TRUE)

# Optional: check for any samples with missing metadata after merge
print(sum(is.na(dat.long$characteristics_ch1.1)))

# Step 16: Define output folder and create it if missing
output_folder <- "C:/Projects/R projects/CC_Ovarian_project/Processed_Data"
if (!dir.exists(output_folder)) {
  dir.create(output_folder, recursive = TRUE)
}

# Step 17: Save the merged data to CSV
output_file <- file.path(output_folder, "merged_GSE30161.csv")
write.csv(dat.long, file = output_file, row.names = FALSE)

# Final print statement
cat("Data processing complete. Output saved to:", output_file, "\n")

#version 2 - not optimised
# gse <- getGEO("GSE30161", GSEMatrix = TRUE)
# 
# # Extract the phenotype (clinical) data
# clinical_data <- pData(gse[[1]])
# 
# write.csv(clinical_data,
#           file = "C:\\Projects\\R projects\\CC_Ovarian_project\\clinical_path_data_30161.csv",
#           row.names = TRUE)
# 
# untar("C:/Projects/R projects/CC_Ovarian_project/Databases/GSE30161_RAW.tar", exdir = "C:/Projects/R projects/CC_Ovarian_project/Databases/untar_GSE30161")
# 
# gz_dir <- "C:/Projects/R projects/CC_Ovarian_project/Databases/untar_GSE30161"
# cel_files <- list.files(gz_dir, pattern = "\\.CEL\\.gz$", full.names = TRUE)
# 
# for (gz_file in cel_files) {
#   gunzip(gz_file, remove = FALSE)  # `remove = FALSE` keeps the original .gz file
# }
# 
# affy_data <- ReadAffy(filenames = cel_files)
# class(affy_data)
# summary(affy_data)
# normalised.data <- affy::rma(affy_data)
# normalised.exprs <- as.data.frame(exprs(normalised.data))
# 
# #extract gene symbols and attache gene symbol
# feature.data <- gse$GSE30161_series_matrix.txt.gz@featureData@data
# feature.data <-feature.data[,c("ID", "Gene Symbol")]
# print(head(feature.data))
# # 
# # 
# normalised.e <- normalised.exprs %>%
#   rownames_to_column(var = "ID") %>%
#   inner_join(feature.data, by = "ID")
# 
# metadata <- pData(phenoData(gse[[1]]))
# metadata.subset <- dplyr::select(
#   metadata,
#   c(
#     "geo_accession",
#     "characteristics_ch1.1",
#     "characteristics_ch1.4",
#     "characteristics_ch1.5",
#     "characteristics_ch1.6",
#     "characteristics_ch1.15",
#     "characteristics_ch1.17",
#     "characteristics_ch1.18",
#     "characteristics_ch1.19",
#     "characteristics_ch1.20"
#   )
# )
# colnames(normalised.e) <- gsub(".CEL.gz", "", colnames(normalised.e))
# colnames(normalised.e) <- gsub("_.*", "", colnames(normalised.e))
# colnames(normalised.e)[colnames(normalised.e) == "Gene Symbol"] <- "gene"
# print(colnames(normalised.e))
# 
# normalised.e_long <- normalised.e %>%
#   gather(key = 'samples', value = 'Expression', -gene, -ID)
# normalised.modified <- select(normalised.e_long, c(2,3,4))
# 
# dat.long <- merge(normalised.modified, metadata.subset, 
#                   by.x = "samples", by.y = "geo_accession", 
#                   all.x = TRUE)  # Use all.x = TRUE for a left join
# output_folder <- "C:/Projects/R projects/CC_Ovarian_project/Processed_Data"
# 
# # Create the folder if it doesn't exist
# if (!dir.exists(output_folder)) {
#   dir.create(output_folder, recursive = TRUE)
# }
# 
# # Define the full output file path
# output_file <- file.path(output_folder, "merged_GSE30161.csv")
# 
# # Save the CSV
# write.csv(dat.long, file = output_file, row.names = FALSE)
