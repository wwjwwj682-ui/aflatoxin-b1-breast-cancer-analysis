# ---------------------------------------------------
# 1. Set Parameters
# ---------------------------------------------------
inputFile <- "IntersectionGenes.csv"     # Input file path
outputDir <- "D:\\BaiduNetdiskDownload\\Net Toxicology + Machine Learning + Molecular Docking\\Data\\22.GO Enrichment Analysis"  # Set working directory
pvalueFilter <- 0.05            # Set p-value threshold
qvalueFilter <- 1               # Set q-value threshold
showNum <- 10                   # Set number of GO Terms to display

# ---------------------------------------------------
# 2. Load Required R Packages
# ---------------------------------------------------
library(clusterProfiler)       # Load clusterProfiler package for enrichment analysis
library(org.Hs.eg.db)           # Load org.Hs.eg.db package for human gene information
library(enrichplot)             # Load enrichplot for enrichment analysis visualization
library(ggplot2)                # Load ggplot2 for plotting

# ---------------------------------------------------
# 3. Set Working Directory and Read Input File
# ---------------------------------------------------
setwd(outputDir)  # Set working directory
if (!file.exists(inputFile)) {   # Check if input file exists
  stop("Input file does not exist, please check the path.")  # Stop execution and display error if the file does not exist
}
inputData <- read.table(inputFile, sep = ",", check.names = FALSE, header = FALSE)  # Read the input file
colnames(inputData)[1] <- "Gene"  # Rename the first column to "Gene"

# ---------------------------------------------------
# 4. Get Entrez ID for Genes
# ---------------------------------------------------
genes <- as.vector(inputData$Gene)  # Get gene list
entrezIDs <- mget(genes, org.Hs.egSYMBOL2EG, ifnotfound = NA)  # Convert gene symbols to Entrez ID
entrezIDs <- as.character(entrezIDs)  # Convert to character type

# ---------------------------------------------------
# 5. Process and Output Missing Entrez ID
# ---------------------------------------------------
outputData <- cbind(inputData, entrezID = entrezIDs)  # Combine Entrez ID with original data
outputData <- outputData[!is.na(outputData$entrezID), ]  # Remove rows with NA Entrez ID
write.table(outputData, file = "id.txt", sep = "\t", quote = FALSE, row.names = FALSE)  # Save to id.txt file

# ---------------------------------------------------
# 6. Set Parameters for GO Enrichment Analysis
# ---------------------------------------------------
geneList <- outputData$entrezID  # Extract Entrez ID list
colorSelection <- "qvalue"  # Default color by qvalue
if (qvalueFilter > 0.05) {
  colorSelection <- "pvalue"  # If qvalueFilter > 0.05, use pvalue for color
}

# ---------------------------------------------------
# 7. Run GO Enrichment Analysis
# ---------------------------------------------------
gofu <- enrichGO(gene = geneList, OrgDb = org.Hs.eg.db, pvalueCutoff = 0.05, qvalueCutoff = 0.05, ont = "all", readable = TRUE)

# If enrichment analysis fails, stop execution
if (is.null(gofu)) {
  stop("GO enrichment analysis failed, please check input data and parameters.")
}

# Convert result to dataframe
GOResults <- as.data.frame(gofu)

# ---------------------------------------------------
# 8. Filter Significant GO Terms
# ---------------------------------------------------
GOResults <- GOResults[(GOResults$pvalue < pvalueFilter & GOResults$qvalue < qvalueFilter), ]

# ---------------------------------------------------
# 9. Output GO Enrichment Results
# ---------------------------------------------------
write.table(GOResults, file = "GO.txt", sep = "\t", quote = FALSE, row.names = FALSE)  # Output significant GO Term results

# ---------------------------------------------------
# 10. Visualization
# ---------------------------------------------------
# Display the number of GO Terms
if (nrow(GOResults) < showNum) {
  showNum <- nrow(GOResults)  # If there are fewer significant GO Terms than set, display all
}

# Set progress bar
pb <- txtProgressBar(min = 0, max = 2, style = 3)

# Step 1: Create Bar Plot
setTxtProgressBar(pb, 1)  # Set progress bar to step 1
pdf(file = "barplot.pdf", width = 9, height = 18)
barPlot <- barplot(gofu, drop = TRUE, showCategory = showNum, split = "ONTOLOGY", color = colorSelection) + 
  facet_grid(ONTOLOGY ~ ., scale = 'free')  # Create bar plot and display by category
print(barPlot)  # Output bar plot
dev.off()  # Close PDF file

# ---------------------------------------------------
# 11. Create Bubble Plot
# ---------------------------------------------------
setTxtProgressBar(pb, 2)  # Set progress bar to step 2
pdf(file = "bubble.pdf", width = 9, height = 18)
bubblePlot <- dotplot(gofu, showCategory = showNum, orderBy = "GeneRatio", split = "ONTOLOGY", color = colorSelection) + 
  facet_grid(ONTOLOGY ~ ., scale = 'free')  # Create bubble plot and display by category
print(bubblePlot)  # Output bubble plot
dev.off()  # Close PDF file

# ---------------------------------------------------
# 12. Completion
# ---------------------------------------------------
close(pb)  # Close the progress bar
message("GO enrichment analysis completed, all results saved.")  # Output completion message
