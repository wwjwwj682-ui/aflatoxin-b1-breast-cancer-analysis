# ===========================
# Parameter Settings and Package Loading
# ===========================
work_dir <- "D:\\BaiduNetdiskDownload\\Net Toxicology + Machine Learning + Molecular Docking\\Data\\30.Machine Learning Algorithm Construction Diagnostic Preparation Files"  # Working Directory
gene_file_path <- "IntersectionGenes.txt"   # Intersection Gene File Path
output_train <- "train.csv"            # Training Set Output File
output_test <- "test.csv"              # Test Set Output File
csv_pattern <- ".csv$"                      # Regular Expression to Match CSV Files

setwd(work_dir)   # Set Working Directory

library(limma)    # Differential Expression Analysis Package
library(sva)      # Batch Effect Correction
# ===========================
# Step 1. Search and Collect All Expression Matrix Files
# ===========================
cat("Step 1/6: Searching for Data Files...\n")
all_files <- list.files(pattern = csv_pattern)   # Get all CSV file names

if(length(all_files) == 0){
  stop("No CSV expression matrix files found, please check the directory!")
}

# ===========================
# Step 2. Extract Genes from Each File and Find the Intersection
# ===========================
cat("Step 2/6: Extracting Gene Names and Calculating Intersection...\n")
gene_collections <- list()    # Initialize an empty list to store gene names from each file

for (file in all_files) {
  df <- read.csv(file, header = TRUE, check.names = FALSE)   # Read the data
  gene_vec <- unique(as.character(df[, 1]))  # Get unique gene names from the first column
  # Use the head of the filename as a tag
  tag <- unlist(strsplit(basename(file), split = "[.\\-]"))[1]
  gene_collections[[tag]] <- gene_vec    # Store in the list
}

# Calculate the intersection of all datasets
if(length(gene_collections) < 2){
  stop("Less than 2 gene files, intersection cannot be calculated!")
}
common_genes <- Reduce(intersect, gene_collections)   # Find the intersection
if(length(common_genes) < 5){
  stop("Too few intersection genes, please check the input files!")
}

cat(sprintf("Found %d intersection genes.\n", length(common_genes)))

# ===========================
# Step 3. Read Data and Integrate to Build Full Expression Matrix
# ===========================
cat("Step 3/6: Integrating Expression Matrix (Including Batch Information)...\n")
library(progress)   # Load progress bar package
pb <- progress_bar$new(format = " Integration Progress [:bar] :percent  Remaining: :eta", total = length(all_files), clear = FALSE, width = 60)

exp_mat_full <- NULL       # Expression matrix to store all data
batch_vector <- c()        # Store batch labels

for (i in seq_along(all_files)) {
  pb$tick()    # Progress bar +1
  in_file <- all_files[i]
  id_tag <- unlist(strsplit(basename(in_file), "[.\\-]"))[1]
  df <- read.csv(in_file, header = TRUE, check.names = FALSE)
  rownames(df) <- as.character(df[, 1])     # Set gene names as row names
  mat <- as.matrix(df[, -1])                # Remove the first column and convert to matrix
  # Check: Ensure all row names are character
  rownames(mat) <- as.character(rownames(mat))
  # Only select intersection genes, ordered
  if(!all(common_genes %in% rownames(mat))){
    warning(sprintf("Some intersection genes are missing in the %s file, automatically filling with NA.", in_file))
  }
  sel_mat <- mat[common_genes, , drop = FALSE]
  # Average duplicate genes
  sel_mat <- avereps(sel_mat)
  colnames(sel_mat) <- paste0(id_tag, "_", colnames(sel_mat))
  # Combine expression matrix
  if(is.null(exp_mat_full)){
    exp_mat_full <- sel_mat
  } else {
    exp_mat_full <- cbind(exp_mat_full, sel_mat)
  }
  # Record batches
  batch_vector <- c(batch_vector, rep(i, ncol(sel_mat)))
}

# Basic data check
if(ncol(exp_mat_full) != length(batch_vector)){
  stop("Mismatch between batch information and expression matrix columns!")
}

# ===========================
# Step 4. Batch Correction (ComBat)
# ===========================
cat("\nStep 4/6: Performing Batch Effect Correction...\n")
if(any(is.na(exp_mat_full))){
  cat("The expression matrix contains missing values, ComBat will automatically ignore them. It is recommended to handle NA values later.\n")
}
corrected_mat <- ComBat(dat = exp_mat_full, batch = batch_vector, par.prior = TRUE)

# ===========================
# Step 5. Extract Target Genes and Separate Training/Test Sets
# ===========================
cat("Step 5/6: Extracting Target Genes and Separating Training/Test Sets...\n")
# Read target genes
if(!file.exists(gene_file_path)){
  stop("IntersectionGenes.txt not found, please check the path!")
}
target_genes <- read.table(gene_file_path, header = FALSE, sep = "\t", check.names = FALSE)[,1]
# Intersection, ordered by target file first
select_genes <- intersect(target_genes, rownames(corrected_mat))
if(length(select_genes) < 2){
  stop("Too few intersection genes between IntersectionGenes.txt and expression matrix!")
}
selected_data <- corrected_mat[select_genes, , drop = FALSE]
selected_data <- t(selected_data)   # Transpose so rows are samples, columns are genes

# Separate Training/Test Sets
is_train <- grepl("^batch_corrected_data", rownames(selected_data), ignore.case = TRUE) # Modify according to actual row names
train_mat <- selected_data[is_train, , drop = FALSE]
test_mat <- selected_data[!is_train, , drop = FALSE]

# ===========================
# Step 6. Handle Labels and Save Results
# ===========================
cat("Step 6/6: Adding Labels and Saving Output...\n")

# Extract Type information from sample names and encode
parse_type <- function(ids){
  # Assume sample names like A_xxx_con or A_xxx_case
  tp <- gsub("(.*)\\_(.*)\\_(.*)", "\\3", ids)
  tp2 <- ifelse(tolower(tp) == "con", 0, 1)
  return(tp2)
}
train_type <- parse_type(rownames(train_mat))
test_type <- parse_type(rownames(test_mat))
# Add Type column
train_out <- cbind(train_mat, Type = train_type)
test_out  <- cbind(test_mat, Type = test_type)

# Handle row names
rownames(train_out) <- gsub("merge_", "Train.", rownames(train_out))
rownames(test_out)  <- rownames(test_out) # Can retain original names

# Save output, first row as id
write.table(rbind(id = colnames(train_out), train_out), file = output_train, sep = ",", quote = FALSE, col.names = FALSE)
write.table(rbind(id = colnames(test_out),  test_out),  file = output_test,  sep = ",", quote = FALSE, col.names = FALSE)

cat("All steps completed!\n")
