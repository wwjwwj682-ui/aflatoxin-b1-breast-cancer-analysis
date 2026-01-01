# ===========================
# Parameter settings
# ===========================

# Set working directory, make sure the path is correct
setwd("D:\\BaiduNetdiskDownload\\Nettoxin+MachineLearning+MolecularDocking\\Data\\13. Add sample information and training set data")  

# Define the file paths for control and experimental group sample information
controlFile = "control.txt"       # Control group sample information
treatFile = "train.txt"           # Experimental group sample information

# Get all files starting with "GSE" and ending with ".txt"
gseFiles = dir(pattern = "^GSE.*\\.txt$")  
if (length(gseFiles) == 0) stop("No GSE files found!")  # Check if there are any matching files

cat("The following files were found:\n")
print(gseFiles)  # Output all found GSE files

# ===========================
# Load necessary R packages
# ===========================

# Load 'limma' package for data normalization and analysis
library(limma)      
# Load 'ggpubr' package for plotting
library(ggpubr)     
# Load 'pROC' package for drawing ROC curves
library(pROC)       

# ===========================
# Process each GSE file
# ===========================

# Initialize progress bar
totalFiles = length(gseFiles)
progressBar = txtProgressBar(min = 0, max = totalFiles, style = 3)

# Iterate through each GSE file
for (i in 1:totalFiles) {
  # Get the current GSE file name
  currentFile = gseFiles[i]
  cat("\nProcessing file:", currentFile, "\n")
  
  # Read the expression matrix file and convert it to a numeric matrix
  expressionData = tryCatch({
    read.table(currentFile, header = TRUE, sep = "\t", check.names = FALSE)
  }, error = function(e) {
    cat("Error reading file:", currentFile, "\n")
    return(NULL)
  })
  
  # If the file is empty, skip it
  if (is.null(expressionData) || nrow(expressionData) == 0) {
    cat("Warning: File", currentFile, "is empty or failed to load, skipping\n")
    next
  }
  
  # Convert the data to matrix format
  expressionDataMatrix = as.matrix(expressionData)
  rownames(expressionDataMatrix) = expressionDataMatrix[, 1]  # Set gene names as row names
  expressionDataMatrix = expressionDataMatrix[, -1]  # Remove the first column of gene names
  
  # Convert to numeric matrix and perform average replicate processing
  numericData = matrix(as.numeric(expressionDataMatrix), nrow = nrow(expressionDataMatrix), 
                       dimnames = list(rownames(expressionDataMatrix), colnames(expressionDataMatrix)))
  processedData = avereps(numericData)
  
  # Determine if log2 transformation is needed
  quantiles = quantile(processedData, c(0, 0.25, 0.5, 0.75, 0.99, 1.0), na.rm = TRUE)
  needLog = (quantiles[5] > 100) || ((quantiles[6] - quantiles[1]) > 50 && quantiles[2] > 0)
  
  if (needLog) {
    processedData[processedData < 0] = 0  # Set values below 0 to 0
    processedData = log2(processedData + 1)  # Apply log2 transformation
  }
  
  # Perform normalization
  normalizedData = normalizeBetweenArrays(processedData)
  
  # ===========================
  # Read sample information files
  # ===========================
  
  controlSamples = tryCatch({
    read.table(controlFile, header = FALSE, sep = "\t", check.names = FALSE)
  }, error = function(e) {
    stop("Error reading control group sample information file!")
  })
  
  treatSamples = tryCatch({
    read.table(treatFile, header = FALSE, sep = "\t", check.names = FALSE)
  }, error = function(e) {
    stop("Error reading experimental group sample information file!")
  })
  
  # Extract control and experimental sample data and match them
  controlSamplesNames = as.vector(controlSamples[, 1])
  treatSamplesNames = as.vector(treatSamples[, 1])
  
  # Ensure all samples are present in the data
  missingControl = setdiff(controlSamplesNames, colnames(normalizedData))
  missingTreat = setdiff(treatSamplesNames, colnames(normalizedData))
  
  if (length(missingControl) > 0) {
    cat("Warning: Control group samples", missingControl, "not found in data!\n")
  }
  
  if (length(missingTreat) > 0) {
    cat("Warning: Experimental group samples", missingTreat, "not found in data!\n")
  }
  
  # Extract matching sample data
  controlData = normalizedData[, controlSamplesNames[controlSamplesNames %in% colnames(normalizedData)]]
  treatData = normalizedData[, treatSamplesNames[treatSamplesNames %in% colnames(normalizedData)]]
  
  # Combine control and experimental group data
  combinedData = cbind(controlData, treatData)
  
  # Generate sample type labels
  sampleType = c(rep("con", ncol(controlData)), rep("tra", ncol(treatData)))
  finalData = rbind(id = paste0(colnames(combinedData), "_", sampleType), combinedData)
  
  # Output file name
  outputFile = paste0(gsub(".txt$", "", currentFile), ".csv")
  
  # Save the result to file
  write.table(finalData, file = outputFile, sep = ",", quote = FALSE, col.names = FALSE)
  cat("File saved:", outputFile, "\n")
  
  # Update progress bar
  setTxtProgressBar(progressBar, i)
}

# Close the progress bar
close(progressBar)
cat("\nAll files processed!\n")
