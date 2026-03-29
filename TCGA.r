if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

# Install TCGAbiolinks from Bioconductor
BiocManager::install("TCGAbiolinks")

# Load it
library(TCGAbiolinks)

install.packages("survival")
library(survival)
print("R is working!")

# Install and load DESeq2
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install("DESeq2")
library(DESeq2)

                                    
query_TCGA_OV <- GDCquery(
  project = 'TCGA-OV',
  data.category = 'Transcriptome Profiling',
  data.type = 'Gene Expression Quantification',
  experimental.strategy = 'RNA-Seq',
  workflow.type = 'STAR - Counts',
  sample.type = c("Primary Tumor"),
#   barcode = tumour,
  access = 'open')

# output_query<-getResults(query_TCGA_OV)
GDCdownload(query_TCGA_OV)
tcga_ov_data <- GDCprepare(query_TCGA_OV, summarizedExperiment=TRUE)
ov_matrix <-assay(tcga_ov_data, 'unstranded')

gene_metadata <- as.data.frame(rowData(tcga_ov_data))
coldata <- as.data.frame(colData(tcga_ov_data))

dds <- DESeqDataSetFromMatrix(countData = ov_matrix,
                              colData = coldata,
                              design = ~ 1)

keep <- rowSums(counts(dds)) >= 10
dds <- dds[keep,]

vsd <-vst(dds, blind=FALSE)
ov_matrix_vst <-assay(vsd)


# # Write gene_metadata to a CSV file
write.csv(gene_metadata, file = "gene_metadata.csv", row.names = FALSE)

# # Write ov_matrix_vst to a CSV file
write.csv(ov_matrix_vst, file = "ov_matrix_vst.csv", row.names = TRUE)


library(TCGAbiolinks)
library(openxlsx)  # For writing .xlsx files

# Get TCGA-OV clinical data
clinical_tcga_ov <- GDCquery_clinic("TCGA-OV", type = "clinical")

# Display all available clinical variables
cat("Available clinical variables in TCGA-OV:\n")
cat("-----------------------------------------\n")
print(colnames(clinical_tcga_ov))
cat("\nTotal variables available:", length(colnames(clinical_tcga_ov)), "\n\n")

# Save the clinical data to an Excel (.xlsx) file
write.xlsx(clinical_tcga_ov, file = "TCGA_OV_clinical.xlsx", rowNames = FALSE)

