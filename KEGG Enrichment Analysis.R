# ------------------------ Load Necessary R Packages ------------------------
# install.packages("ggplot2")
# install.packages("clusterProfiler")
# install.packages("enrichplot")
# install.packages("progress")  # Progress bar package
# BiocManager::install("org.Hs.eg.db")

library("clusterProfiler")  # For KEGG enrichment analysis
library("org.Hs.eg.db")     # For gene symbol to Entrez ID conversion
library("enrichplot")       # For enrichment analysis visualization
library("ggplot2")          # For plotting
library("progress")         # Progress bar package

# ------------------------ Set Working Directory ------------------------
setwd("")  # Modify path as per your actual directory

# ------------------------ Read Gene Symbol Data ------------------------
read_gene_list <- function(file_path) {
  if (!file.exists(file_path)) {
    stop(paste("File", file_path, "does not exist!"))
  }
  genes <- read.table(file_path, header = FALSE, sep = ",", stringsAsFactors = FALSE)
  if (nrow(genes) == 0) {
    stop("File is empty! Please check the gene data file.")
  }
  return(genes$V1)
}

# ------------------------ Convert Gene Symbols to Entrez IDs ------------------------
convert_genes_to_entrez <- function(genes) {
  entrez_ids <- mget(genes, org.Hs.egSYMBOL2EG, ifnotfound = NA)
  if (any(is.na(entrez_ids))) {
    warning("Some gene symbols could not be converted to Entrez IDs, they have been ignored.")
  }
  return(as.character(entrez_ids))
}

# ------------------------ Save Results Function ------------------------
save_results <- function(data, path) {
  if (nrow(data) == 0) {
    stop("The data is empty, cannot save the file.")
  }
  write.table(data, path, sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)
}

# ------------------------ Run KEGG Enrichment Analysis ------------------------
run_kegg_enrichment <- function(entrez_ids) {
  if (length(entrez_ids) == 0) {
    stop("No valid Entrez IDs provided, cannot perform KEGG enrichment analysis.")
  }
  enrichment_result <- enrichKEGG(gene = entrez_ids, organism = "hsa", pvalueCutoff = 0.5)
  if (nrow(enrichment_result@result) == 0) {
    stop("No significant results from KEGG enrichment analysis!")
  }
  return(enrichment_result)
}

# ------------------------ Plot Enrichment Results ------------------------
plot_enrichment <- function(kegg_result, file_name) {
  if (nrow(kegg_result@result) == 0) {
    stop("No data to plot!")
  }
  pdf(file = file_name, width = 9, height = 13)
  barplot(kegg_result, showCategory = 30, color = "pvalue", drop = TRUE)
  dev.off()
}

# ------------------------ Initialize Progress Bar ------------------------
progress_bar <- progress::progress_bar$new(
  format = "  [:bar] :percent ETA: :eta",
  total = 9, clear = FALSE, width = 60
)

# ------------------------ Step 1: Load and Process Gene Data ------------------------
cat("Step 1: Loading gene data and converting to Entrez IDs...\n")
genes <- read_gene_list("IntersectionGenes.csv")
entrez_ids <- convert_genes_to_entrez(genes)

# Update progress bar
progress_bar$tick()

# ------------------------ Step 2: Merge Gene Symbols and Entrez IDs ------------------------
cat("Step 2: Merging gene symbols with Entrez IDs...\n")
gene_data <- data.frame(Gene = genes, EntrezID = entrez_ids)
save_results(gene_data, "gene_with_entrez.txt")
progress_bar$tick()

# ------------------------ Step 3: Perform KEGG Enrichment Analysis ------------------------
cat("Step 3: Running KEGG enrichment analysis...\n")
kegg_results <- tryCatch({
  run_kegg_enrichment(entrez_ids)
}, error = function(e) {
  cat("Error:", e$message, "\n")
  stop("KEGG enrichment analysis failed, stopping execution.")
})

# ------------------------ Step 4: Format KEGG Enrichment Results ------------------------
cat("Step 4: Formatting KEGG enrichment results...\n")
kegg_results@result$geneID <- sapply(kegg_results@result$geneID, function(ids) {
  # Split geneID and match Entrez IDs to gene symbols
  entrez_ids <- strsplit(ids, "/")[[1]]  # Split geneID
  genes_matched <- gene_data$Gene[match(entrez_ids, gene_data$EntrezID)]  # Get gene symbols based on Entrez IDs
  return(paste(genes_matched, collapse = "/"))  # Merge gene symbols into a string
})
progress_bar$tick()

# ------------------------ Step 5: Filter Significant KEGG Pathways ------------------------
cat("Step 5: Filtering significant KEGG pathways...\n")
filtered_kegg <- kegg_results@result[kegg_results@result$pvalue < 0.05 & kegg_results@result$qvalue < 1, ]
if (nrow(filtered_kegg) == 0) {
  warning("No significant KEGG pathways! Please adjust the filtering criteria.")
}
save_results(filtered_kegg, "filtered_kegg_results.txt")
progress_bar$tick()

# ------------------------ Step 6: Plot Bar Chart ------------------------
cat("Step 6: Plotting enrichment analysis bar chart...\n")

# Check if filtered_kegg has data
if (nrow(filtered_kegg) == 0) {
  stop("No significant KEGG pathways to plot. Please check the enrichment results.")
}

max_display <- min(nrow(filtered_kegg), 30)  # Ensure no more than 30 pathways are displayed
cat("Max categories to plot:", max_display, "\n")

# Plot bar chart
pdf(file = "barplot_kegg.pdf", width = 9, height = 13)

# Use filtered_kegg directly to plot the bar chart
barplot(kegg_results, showCategory = max_display, color = "pvalue", drop = TRUE)

dev.off()
progress_bar$tick()  # Update progress bar

# ------------------------ Step 7: Plot Bubble Chart ------------------------
cat("Step 7: Plotting enrichment analysis bubble chart...\n")
pdf("bubbleplot_kegg.pdf", width = 9, height = 13)
dotplot(kegg_results, showCategory = max_display, color = "pvalue")
dev.off()
progress_bar$tick()

# ------------------------ Final Completion Message ------------------------
cat("All analysis completed, figures and data saved.\n")
