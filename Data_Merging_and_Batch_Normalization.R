# ===========================
# Parameter settings
# ===========================

# Set working directory
setwd("D:\\BaiduNetdiskDownload\\Nettoxin+MachineLearning+MolecularDocking\\Data\\14. Data Merging and Batch Normalization")  # Set the working directory

# Get all CSV files in the directory
files = dir()  # Get all file names in the current working directory
files = grep("\\.csv$", files, value = TRUE)  # Filter files ending with ".csv"
cat("Found the following files:\n")
print(files)  # Print the file list to check if the files are loaded correctly

# Check if any matching files are found
if (length(files) == 0) {
  stop("No matching files found!")  # Stop execution if no matching files are found
}

# ===========================
# Load required R packages
# ===========================
#install.packages("BiocManager")
#BiocManager::install(version = "3.21")  # Specify the latest Bioconductor version
#BiocManager::install("limma")
#BiocManager::install("sva")
#install.packages("devtools")
#devtools::install_github("Bioconductor/Biostrings")

# Load necessary packages for data processing and batch effect correction
library(patchwork)
library(data.table)
library(limma)
library(ggplot2)
library(reshape2)
library(sva)   
library(tools)
library(ggpubr)
library(RColorBrewer)

# ===========================
# Initialize variables
# ===========================

# Create an empty list to store gene information
geneList = list()  

# Initialize progress bar
totalFiles = length(files)  # Calculate total number of files
progressBar = txtProgressBar(min = 0, max = totalFiles, style = 3)  # Initialize progress bar

# ===========================
# Read files and extract gene information
# ===========================

# Loop through each CSV file to extract gene information
for (i in 1:totalFiles) {
  
  file = files[i]  # Get the current file name
  
  # Skip the already processed raw and batch-corrected files
  if (file %in% c("combined_raw_data.csv", "batch_corrected_data.csv")) next
  
  cat("Processing file:", file, "\n")  # Print the current file being processed
  
  # Read the CSV file
  dataMatrix = read.csv(file, header = TRUE, check.names = FALSE)  
  geneNames = as.vector(dataMatrix[, 1])  # Extract the gene name column
  uniqueGene = unique(geneNames)  # Remove duplicate gene names
  
  # Extract unique identifier from the file name
  header = unlist(strsplit(file, "\\.|\\-"))
  geneList[[header[1]]] = uniqueGene  # Store gene names in geneList
  
  # Update progress bar
  setTxtProgressBar(progressBar, i)  # Update the progress bar
  
}

# ===========================
# Calculate common genes
# ===========================

# Get the common genes across all files
commonGenes = Reduce(intersect, geneList)  # Get intersection of genes
cat("There are", length(commonGenes), "common genes\n")

# ===========================
# Data merging
# ===========================

# Create a data frame to store merged data and batch information
combinedData = data.frame()  
batchType = c()  

# Loop through each file, read and merge data
for (i in 1:totalFiles) {
  
  file = files[i]  # Get the current file name
  
  # Skip the already merged raw and batch-corrected files
  if (file %in% c("combined_raw_data.csv", "batch_corrected_data.csv")) next
  
  # Extract unique identifier from the file name
  header = unlist(strsplit(file, "\\.|\\-"))
  
  # Read the expression matrix data
  rt = read.csv(file, header = TRUE, check.names = FALSE)
  rt = as.matrix(rt)  # Convert to matrix format
  rownames(rt) = rt[, 1]  # Set gene names as row names
  expr = rt[, -1]  # Remove gene name column, keep only expression data
  dimnames = list(rownames(expr), colnames(expr))  # Set row and column names
  
  # Convert to numeric matrix and process duplicate values
  numericData = matrix(as.numeric(as.matrix(expr)), nrow = nrow(expr), dimnames = dimnames)
  rt = avereps(numericData)  # Average replicate values
  
  # Modify column names, adding file identifiers
  colnames(rt) = paste0(header[1], "_", colnames(rt))
  
  # Merge current data into the total data frame
  if (i == 1) {
    combinedData = rt[commonGenes, ]  # Assign directly for the first file
  } else {
    combinedData = cbind(combinedData, rt[commonGenes, ])  # Merge by columns for subsequent files
  }
  
  batchType = c(batchType, rep(header[1], ncol(rt)))  # Use dataset name for batch information
}

# ===========================
# Create output folder
# ===========================

# Create an output folder "Processed_Data" to store the output files
outputDir = "Processed_Data"
if (!dir.exists(outputDir)) {
  dir.create(outputDir)  # Create the folder if it doesn't exist
  cat("Created folder:", outputDir, "\n")
}

# ===========================
# Save merged data - before normalization
# ===========================

# Save the merged data to a CSV file
finalData = rbind(geneNames = colnames(combinedData), combinedData)
outputFileRaw = file.path(outputDir, "combined_raw_data.csv")
write.table(finalData, file = outputFileRaw, sep = ",", quote = FALSE, col.names = FALSE)
cat("Raw data saved:", outputFileRaw, "\n")

# ===========================
# Batch effect correction - using ComBat
# ===========================

# Perform batch effect correction on the merged data
correctedData = ComBat(combinedData, batchType, par.prior = TRUE)  # Apply ComBat for batch effect correction
correctedData = rbind(geneNames = colnames(correctedData), correctedData)  # Add gene names

# Save the batch-corrected data
outputFileCorrected = file.path(outputDir, "batch_corrected_data.csv")
write.table(correctedData, file = outputFileCorrected, sep = ",", quote = FALSE, col.names = FALSE)
cat("Batch-corrected data saved:", outputFileCorrected, "\n")

# ===========================
# Advanced PCA function
# ===========================

pca_advanced_plot <- function(mat, batch_info, title, file=NULL){
  data_pca <- prcomp(t(mat), scale. = TRUE)
  pc_var   <- data_pca$sdev^2 / sum(data_pca$sdev^2)  # Variance explained ratio
  pca_df <- data.frame(
    Sample = rownames(data_pca$x),
    PC1   = data_pca$x[,1],
    PC2   = data_pca$x[,2],
    Batch = factor(batch_info, levels=unique(batch_info))
  )
  n_batch <- length(unique(batch_info))
  mycol <- brewer.pal(min(n_batch, 8), "Set1")
  if(n_batch > 8) mycol <- colorRampPalette(brewer.pal(9,"Set1"))(n_batch)
  pc1_lab <- paste0("PC1 (", round(pc_var[1]*100, 1),"%)")
  pc2_lab <- paste0("PC2 (", round(pc_var[2]*100, 1),"%)")
  
  p <- ggplot(pca_df, aes(x = PC1, y = PC2, color = Batch)) +
    geom_point(size=4, alpha=0.90) +
    stat_ellipse(aes(fill=Batch), geom="polygon", alpha=0.14, linetype=2, show.legend=FALSE) +
    scale_color_manual(values = mycol) +
    scale_fill_manual(values = mycol) +
    labs(title=title, x=pc1_lab, y=pc2_lab, color="Batch") +
    theme_bw(base_size=14) +
    theme(
      panel.grid.major = element_line(colour="gray90", linetype=2),
      legend.title = element_text(face="bold"),
      legend.background = element_rect(colour="black", fill=NA, size=0.25),
      plot.title = element_text(size=16, face="bold"),
      axis.title = element_text(face="bold")
    )
  if(!is.null(file)){
    ggsave(file, p, width=8, height=6)
  }
  return(p)
}

# Output PCA PDF
# Prepare data for PCA analysis
correctedDataForPCA <- as.matrix(correctedData[-1, ])  # Remove the first row with gene names
mode(correctedDataForPCA) <- "numeric"  # Ensure it's a numeric matrix

pca_advanced_plot(combinedData, batchType, "PCA Before Batch Effect Removal",
                  file.path(outputDir, "PCA_Advanced_Before_Batch_Removal.pdf"))
pca_advanced_plot(correctedDataForPCA, batchType, "PCA After Batch Effect Removal",
                  file.path(outputDir, "PCA_Advanced_After_Batch_Removal.pdf"))

# 8. Sample batch information table
sample_batch_df <- data.frame(
  Sample = colnames(combinedData),  # Use combinedData
  Batch  = batchType,  # Use batchType
  stringsAsFactors = FALSE
)
write.table(
  sample_batch_df, file = file.path(outputDir, "sample_batch_info.txt"),  # Use outputDir
  sep = "\t", row.names = FALSE, quote = FALSE
)

# 9. PCA scores table (before/after)
data_pca_before <- prcomp(t(combinedData), scale. = TRUE)  # Use combinedData
pca_score_before <- data.frame(
  Sample = colnames(combinedData),
  PC1 = data_pca_before$x[,1],
  PC2 = data_pca_before$x[,2],
  Batch = batchType
)
write.table(
  pca_score_before, file = file.path(outputDir, "PCA_scores_before.txt"),
  sep = "\t", row.names = FALSE, quote = FALSE
)

data_pca_after <- prcomp(t(correctedDataForPCA), scale. = TRUE)  # Use the batch-corrected data
pca_score_after <- data.frame(
  Sample = colnames(combinedData),
  PC1 = data_pca_after$x[,1],
  PC2 = data_pca_after$x[,2],
  Batch = batchType
)
write.table(
  pca_score_after, file = file.path(outputDir, "PCA_scores_after.txt"),
  sep = "\t", row.names = FALSE, quote = FALSE
)
