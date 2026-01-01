# Load the limma package
library(limma)  # Load limma package

# Define total number of steps (for progress bar display)
total_steps <- 8  # Define the total number of steps as 8
# Initialize the progress bar, min = 0, max = total_steps, style = 3 for progress bar style
pb <- txtProgressBar(min = 0, max = total_steps, style = 3)  # Initialize progress bar

# ---------------------- Step 1: Set Working Directory ----------------------
setwd("D:\\BaiduNetdiskDownload\\Virus+Machine_Learning+Molecular_Docking\\Data\\32.Extract_Model_Genes_as_Matrix_File")  # Set the working directory
Sys.sleep(0.5)  # Pause for 0.5 seconds to simulate processing delay
setTxtProgressBar(pb, 1)  # Update progress bar to Step 1

# ---------------------- Step 2: Check Input Files ----------------------
# Check if the expression matrix file exists
if (!file.exists("batch_corrected_data.csv")) {  # If the file does not exist
  stop("Error: batch_corrected_data.csv file does not exist!")  # Terminate the program and report the error
} else {  
  cat("batch_corrected_data.csv file found.\n")  # Otherwise, output a message
}
Sys.sleep(0.5)  # Pause for 0.5 seconds
setTxtProgressBar(pb, 2)  # Update progress bar to Step 2

# ---------------------- Step 3: Read Expression Matrix Data File ----------------------
rawData <- read.table("batch_corrected_data.csv", sep = ",", header = TRUE, check.names = FALSE)  # Read gene expression matrix data
Sys.sleep(0.5)  # Pause for 0.5 seconds
setTxtProgressBar(pb, 3)  # Update progress bar to Step 3

# ---------------------- Step 4: Data Preprocessing and Conversion ----------------------
rawDataMatrix <- as.matrix(rawData)  # Convert the data frame to a matrix
rownames(rawDataMatrix) <- rawDataMatrix[, 1]  # Set the first column as row names (assuming the first column contains gene names)
expData <- rawDataMatrix[, 2:ncol(rawDataMatrix)]  # Extract the expression data from the second column to the last column
backupExpData <- expData  # Backup the original expression data (for potential debugging later)
dimnamesList <- list(rownames(expData), colnames(expData))  # Define row and column names for the expression matrix
numericData <- matrix(as.numeric(as.matrix(expData)), nrow = nrow(expData), dimnames = dimnamesList)  # Convert expression data to a numeric matrix
Sys.sleep(0.5)  # Pause for 0.5 seconds
setTxtProgressBar(pb, 4)  # Update progress bar to Step 4

# ---------------------- Step 5: Handle Duplicates and Filter Low Expression Genes ----------------------
averagedData <- avereps(numericData)  # Average duplicate values
filteredData <- averagedData[rowMeans(averagedData) > 0, ]  # Filter out genes with row mean <= 0
# Check if the filtered data is empty
if (nrow(filteredData) == 0) {  # If the filtered data has no rows
  stop("Error: No data remaining after filtering!")  # Terminate the program and report the error
}
Sys.sleep(0.5)  # Pause for 0.5 seconds
setTxtProgressBar(pb, 5)  # Update progress bar to Step 5

# ---------------------- Step 6: Check and Read Gene List File ----------------------
# Check if the gene list file gene.csv exists
if (!file.exists("gene.csv")) {  # If the file does not exist
  stop("Error: gene.csv file does not exist!")  # Terminate the program and report the error
} else {  
  cat("gene.csv file found.\n")  # Otherwise, output a message
}
geneList <- read.table("gene.csv", header = FALSE, check.names = FALSE, sep = "\t")  # Read gene list data
Sys.sleep(0.5)  # Pause for 0.5 seconds
setTxtProgressBar(pb, 6)  # Update progress bar to Step 6

# ---------------------- Step 7: Find Common Genes and Extract Expression Data ----------------------
geneNames <- as.vector(geneList[, 1])  # Extract the first column from the gene list as gene names
commonGenes <- intersect(geneNames, rownames(filteredData))  # Find common genes between expression matrix and gene list
# Check if there are common genes
if (length(commonGenes) == 0) {  # If there are no common genes
  stop("Error: No common genes found!")  # Terminate the program and report the error
} else {
  cat("Found", length(commonGenes), "common genes.\n")  # Otherwise, output the number of common genes found
}
geneExpression <- filteredData[commonGenes, ]  # Extract expression data for the common genes
Sys.sleep(0.5)  # Pause for 0.5 seconds
setTxtProgressBar(pb, 7)  # Update progress bar to Step 7

# ---------------------- Step 8: Output the Results to CSV File ----------------------
outputMatrix <- rbind(ID = colnames(geneExpression), geneExpression)  # Add column names as the first row in the result matrix
write.table(outputMatrix, file = "geneexp.csv", sep = ",", quote = FALSE, col.names = FALSE)  # Write the result to a CSV file
Sys.sleep(0.5)  # Pause for 0.5 seconds
setTxtProgressBar(pb, 8)  # Update progress bar to Step 8

# Close the progress bar
close(pb)  # Close the progress bar
cat("\nAll steps completed, results saved to geneexp.csv file.\n")  # Output completion message
