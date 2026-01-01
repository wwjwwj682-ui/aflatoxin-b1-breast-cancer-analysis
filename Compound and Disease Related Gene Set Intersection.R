library(ggvenn)
library(RColorBrewer)
library(viridis)
library(ComplexUpset)
library(ggplot2)

# 1. Set working directory
setwd("")

# 2. Create output folder
output_folder <- "output_folder"
if (!dir.exists(output_folder)) dir.create(output_folder)

# 3. Get all TXT and CSV files and store them in a list
files <- list.files(pattern = "\\.txt$|\\.csv$", full.names = TRUE)

# 4. Read all files and store in the list
gene_list <- list()

for (file in files) {
  # Get the file name (without extension)
  file_name <- tools::file_path_sans_ext(basename(file))
  
  # Read the file content
  if (grepl("\\.txt$", file)) {
    rt <- read.table(file, header = FALSE, sep = "\t", check.names = FALSE)
  } else if (grepl("\\.csv$", file)) {
    rt <- read.csv(file, header = FALSE, check.names = FALSE)
  }
  
  # Add gene data to gene_list
  gene_list[[file_name]] <- as.vector(rt[, 1])
  
  # Print log
  cat(file_name, "Gene Count:", length(gene_list[[file_name]]), "\n")
}

# 5. Generate colors using the viridis color palette
nColors <- length(gene_list)
myColors <- viridis(nColors)

# 6. Create Venn diagram and save as PDF
pdf(file = file.path(output_folder, "venn.pdf"), width = 10, height = 10)  # Increase chart size

ggvenn(gene_list, show_percentage = TRUE,
       stroke_color = "white", stroke_size = 1.5,
       fill_color = myColors,       # Use viridis color palette
       set_name_color = "black",      # Set set names to black
       set_name_size = 8,             # Adjust font size of set names
       text_size = 6,                 # Adjust text size
       text_color = "black")          # Set text color to black

dev.off()

cat("Venn diagram saved to:", file.path(output_folder, "venn.pdf"), "\n")

# 7. Get the global intersection genes of all files and save (CSV format)
intersect_genes <- Reduce(intersect, gene_list)
cat("Number of global intersection genes:", length(intersect_genes), "\n")

# Convert global intersection to dataframe and save
global_intersect_df <- data.frame(Gene = intersect_genes, stringsAsFactors = FALSE)
write.csv(global_intersect_df,
          file = file.path(output_folder, "IntersectionGenes.csv"),
          row.names = FALSE,
          quote = FALSE)

cat("Global intersection genes saved to CSV file:", file.path(output_folder, "IntersectionGenes.csv"), "\n")

# 8. Generate pairwise intersection gene lists for each pair of TXT files and save as CSV table
pairwise_intersections <- data.frame(
  File1 = character(),
  File2 = character(),
  Intersection_Count = integer(),
  Intersection_Genes = character(),
  stringsAsFactors = FALSE
)

files <- names(gene_list)
for (i in 1:(length(files) - 1)) {
  for (j in (i + 1):length(files)) {
    file1 <- files[i]
    file2 <- files[j]
    
    common_genes <- intersect(gene_list[[file1]], gene_list[[file2]])
    
    pairwise_intersections <- rbind(pairwise_intersections,
                                    data.frame(
                                      File1 = file1,
                                      File2 = file2,
                                      Intersection_Count = length(common_genes),
                                      Intersection_Genes = paste(common_genes, collapse = ";"),
                                      stringsAsFactors = FALSE
                                    ))
  }
}

write.csv(pairwise_intersections,
          file = file.path(output_folder, "PairwiseIntersectionGenes.csv"),
          row.names = FALSE,
          quote = FALSE)

cat("Pairwise intersection gene table saved to CSV file:", file.path(output_folder, "PairwiseIntersectionGenes.csv"), "\n")

# Assuming gene_list is a named list where each element contains a vector of genes
all_genes <- unique(unlist(gene_list))
membership_df <- data.frame(Gene = all_genes, stringsAsFactors = FALSE)

# For each set in gene_list, add a column indicating whether the gene exists (1 for existence, 0 for non-existence)
for (set_name in names(gene_list)) {
  membership_df[[set_name]] <- as.integer(membership_df$Gene %in% gene_list[[set_name]])
}

# Check the first few rows to verify the structure
head(membership_df)
library(ComplexUpset)
library(ggplot2)

upset_plot <- ComplexUpset::upset(
  membership_df,
  intersect = names(gene_list),  # Use the columns of gene_list as sets
  name = "Gene",                 # Main column name
  sort_intersections_by = "degree",  # Sort by the number of intersections
  base_annotations = list(
    "Intersection Size" = ComplexUpset::intersection_size(
      text = element_text(size = 12)  # Set font size
    )
  )
)

# Display the plot
print(upset_plot)
# Assuming output_folder is defined as the target folder to save the file
ggsave(
  filename = file.path(output_folder, "ComplexUpSetPlot.pdf"),
  plot = upset_plot,
  width = 8,
  height = 6
)
