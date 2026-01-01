# Set working directory
setwd("E:\\BaiduNetdiskDownload\\207.Single Gene Expression Analysis in Pan-Cancer")

# Define parameters
gene <- "NQO2"

# Use command line arguments if provided
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 0) {
  gene <- args[1]
}

# Get all matching files in the current directory
files <- list.files(pattern = "^[A-Z]+\\.txt$", full.names = FALSE)

# Create result data frame
result_df <- data.frame(
  Id = character(),
  Gene = character(),
  Type = character(),
  CancerType = character(),
  stringsAsFactors = FALSE
)

# Set column names
colnames(result_df)[2] <- gene

# Check if matching files are found
if(length(files) == 0) {
  stop("No matching files found, please check the directory and file name format.")
}

# Process each file
for (file in files) {
  # Extract cancer type (remove .txt suffix from file name)
  type <- sub("\\.txt$", "", file)
  
  cat("Processing file:", file, "Cancer type:", type, "\n")
  
  # Read file
  tryCatch({
    data <- read.table(file, header = TRUE, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)
    
    # Find the target gene
    gene_row <- which(data[, 1] == gene)
    
    if (length(gene_row) > 0) {
      cat("Gene", gene, "found in", type, "\n")
      
      # Get sample names (column names, excluding the first column)
      sample_names <- colnames(data)[-1]
      
      # Get gene expression values
      gene_values <- as.numeric(data[gene_row, -1])
      
      # Process each sample
      for (i in seq_along(sample_names)) {
        sample_name <- sample_names[i]
        gene_value <- gene_values[i]
        
        # Determine sample type based on barcode
        barcode_parts <- strsplit(sample_name, "-")[[1]]
        if (length(barcode_parts) >= 4) {
          if (grepl("^0", barcode_parts[4])) {
            sample_type <- "Tumor"
          } else {
            sample_type <- "Normal"
          }
        } else {
          sample_type <- "Unknown"
        }
        
        # Add to result data frame
        new_row <- data.frame(
          Id = sample_name,
          Gene = gene_value,
          Type = sample_type,
          CancerType = type,
          stringsAsFactors = FALSE
        )
        colnames(new_row)[2] <- gene
        
        result_df <- rbind(result_df, new_row)
      }
    } else {
      cat("Gene", gene, "not found in", type, "\n")
    }
  }, error = function(e) {
    cat("Error reading file", file, ":", e$message, "\n")
  })
}

# Write result to file
if(nrow(result_df) > 0) {
  write.table(result_df, "singleGeneExp.txt", sep = "\t", row.names = FALSE, quote = FALSE)
  cat("Processing completed, results saved to singleGeneExp.txt\n")
  cat("A total of", nrow(result_df), "samples were processed\n")
  
  # Show sample count for each cancer type
  cat("Sample count for each cancer type:\n")
  print(table(result_df$CancerType, result_df$Type))
} else {
  cat("No matching gene data found\n")
}
