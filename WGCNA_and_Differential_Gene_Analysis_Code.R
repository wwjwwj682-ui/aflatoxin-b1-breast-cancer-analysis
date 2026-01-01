# ===========================
# 0. Set working directory (modify as needed)
# ===========================
setwd("D:\\BaiduNetdiskDownload\\BioinformaticsAnalysis\\Toxicology+MachineLearning+MolecularDocking\\Data\\16.WGCNA Analysis for Two Groups")  # Recommend using forward slashes to avoid errors from Windows backslashes

threshold_logFC <- 0.585  # Log2 fold change threshold
threshold_adjP  <- 0.05    # Adjusted p-value threshold
max_display_genes <- 100    # Maximum number of genes to display in heatmap
result_dir <- "result_csv"
if(!dir.exists(result_dir)) dir.create(result_dir)

# Record Step 1 start time
step1_start <- Sys.time()
cat("[Step 1] Starting...\n")

# ------------------------ Load necessary packages -------------------------
library(limma)    # For linear models and differential expression analysis

# Check and install necessary packages
if (!requireNamespace("pheatmap", quietly = TRUE)) {
  install.packages("pheatmap")
}
if (!requireNamespace("ggplot2", quietly = TRUE)) {
  install.packages("ggplot2")
}
library(ggplot2)
library(ggrepel)
library(pheatmap) # For heatmap generation

# Check and install RColorBrewer (for richer color palettes)
if (!requireNamespace("RColorBrewer", quietly = TRUE)) {
  install.packages("RColorBrewer")
}
library(RColorBrewer)

# Record Step 1 end time
step1_end <- Sys.time()
cat("[Step 1] Completed, Time taken:", 
    round(difftime(step1_end, step1_start, units="secs"), 2), "seconds\n\n")


# ========================== 2. Set parameters and file paths ==========================
step2_start <- Sys.time()
cat("[Step 2] Setting parameters and file paths...\n")

# Define input file paths
file_expr  <- "GSE15852.csv"  # Gene expression matrix file

step2_end <- Sys.time()
cat("[Step 2] Completed, Time taken:", 
    round(difftime(step2_end, step2_start, units="secs"), 2), "seconds\n\n")

# ========================== Read expression matrix and ensure numeric format ==========================
file_expr <- "GSE15852.csv" # Modify to your actual data file name

# Auto-detect delimiter
tmp_head <- readLines(file_expr, 1)
sep <- ifelse(grepl(",", tmp_head), ",", "\t")

# Read expression file with gene names as rows and samples as columns
expr_raw <- read.table(file_expr, header=TRUE, sep=sep, check.names=FALSE, stringsAsFactors=FALSE)
rownames(expr_raw) <- expr_raw[, 1]
expr_mat <- expr_raw[, -1]
expr_mat_copy <- expr_mat

# Convert to numeric matrix
dimNames <- list(rownames(expr_mat_copy), colnames(expr_mat_copy))
numericData <- matrix(as.numeric(as.matrix(expr_mat_copy)), nrow = nrow(expr_mat_copy), dimnames = dimNames)

# Log2 transformation (if necessary)
# numericData <- log2(numericData + 1)

# Normalize using limma
normalizedData <- normalizeBetweenArrays(numericData)

# Filter low variance rows
filteredData <- normalizedData[apply(normalizedData, 1, sd, na.rm = TRUE) > 0.5, ]

# ========================== Automatic group identification and transpose ==========================
sample_names <- colnames(filteredData)
group_info <- ifelse(grepl("_con$", sample_names, ignore.case = TRUE), "Control",
                     ifelse(grepl("_tra$", sample_names, ignore.case = TRUE), "Treatment", "Unknown"))
if (any(group_info == "Unknown")) stop("There are samples with unknown group names, please check sample name suffixes!")
numControl <- sum(group_info == "Control")
numTreatment <- sum(group_info == "Treatment")

# Extract by group
dataControl   <- filteredData[, which(group_info == "Control"), drop=FALSE]
dataTreatment <- filteredData[, which(group_info == "Treatment"), drop=FALSE]
combinedData  <- cbind(dataControl, dataTreatment)
# Transpose for WGCNA (rows=sample, columns=genes)
exprMatrix    <- t(combinedData)

# Check sample size
if (nrow(exprMatrix) < 10) {
  warning("Sample size is too small for robust analysis!")
}

step <- step + 1
setTxtProgressBar(pb, step)

# ========================== Sample quality check and clustering ==========================
# Check if there are missing values
sampleCheck <- goodSamplesGenes(exprMatrix, verbose = 3)  # Check sample and gene quality
if (!sampleCheck$allOK) {                         
  if (sum(!sampleCheck$goodGenes) > 0) {           
    cat("Removed genes:", paste(names(exprMatrix)[!sampleCheck$goodGenes], collapse = ", "), "\n")
  }
  if (sum(!sampleCheck$goodSamples) > 0) {         
    cat("Removed samples:", paste(rownames(exprMatrix)[!sampleCheck$goodSamples], collapse = ", "), "\n")
  }
  exprMatrix <- exprMatrix[sampleCheck$goodSamples, sampleCheck$goodGenes]  # Remove low-quality samples/genes
}

# Perform hierarchical clustering to detect outliers
sampleDendro <- hclust(dist(exprMatrix), method = "average")  # Hierarchical clustering
pdf("Sample_Clustering.pdf", width = 12, height = 9)  # Save the sample clustering dendrogram
par(cex = 0.8)
par(mar = c(0, 4, 2, 0)) 
plot(sampleDendro, main = "Sample Clustering for Outlier Detection", sub = "", xlab = "", 
     cex.lab = 1.5, cex.axis = 1.2, cex.main = 2)  # Plot with English title
abline(h = 20000, col = "red", lwd = 2)           # Add reference line for cutting the tree
dev.off()                                        # Close the PDF device

# Perform static tree cutting based on clustering
clusterCut <- cutreeStatic(sampleDendro, cutHeight = 20000, minSize = 10)
if (length(unique(clusterCut)) > 1) {             # If there are multiple clusters
  keepSamples <- (clusterCut == 1)               # Keep the main cluster samples
  exprMatrix <- exprMatrix[keepSamples, ]        # Update the expression matrix
} else {
  cat("No obvious outlier samples detected, using all samples.\n")
}

step <- step + 1
setTxtProgressBar(pb, step)

# ========================== Clinical data and sample matching ==========================
# Create clinical data frame: 1 for control, 0 for treatment
clinicalData <- data.frame(
  Normal = c(rep(1, numControl), rep(0, numTreatment)),   # Control samples are marked as 1
  Disease = c(rep(0, numControl), rep(1, numTreatment))    # Treatment samples are marked as 1
)
rownames(clinicalData) <- colnames(combinedData)  # Set sample names as row names

# Match expression data with clinical data sample names
commonSamples <- intersect(rownames(exprMatrix), rownames(clinicalData))
exprMatrix <- exprMatrix[commonSamples, ]        # Update the expression matrix
clinicalData <- clinicalData[commonSamples, ]      # Update clinical data

# Secondary check: Ensure sample count is the same in both expression and clinical data
if (nrow(exprMatrix) != nrow(clinicalData)) {
  stop("The number of samples in the expression matrix does not match the clinical data!")
}

# Use base plotting to visualize sample clustering and clinical traits heatmap
sampleDendro2 <- hclust(dist(exprMatrix), method = "average")
traitColors <- numbers2colors(clinicalData, signed = FALSE)  # Convert trait data to colors
pdf("Sample_Heatmap.pdf", width = 12, height = 12)
plotDendroAndColors(sampleDendro2, traitColors,
                    groupLabels = names(clinicalData),
                    main = "Sample Dendrogram and Trait Heatmap", dendroLabels = FALSE)
dev.off()

step <- step + 1
setTxtProgressBar(pb, step)

# ========================== Soft-threshold selection and network construction ==========================
# Close all connections to avoid file connection errors
closeAllConnections()

# Enable WGCNA multithreading
enableWGCNAThreads()                              
powerVector <- 1:20                              # Define soft-threshold power vector
sftResult <- pickSoftThreshold(exprMatrix, powerVector = powerVector, verbose = 5)
if (is.null(sftResult$powerEstimate)) {           # Check if optimal power is found
  stop("Unable to determine optimal soft threshold! Please check the data.")
} else {
  optimalPower <- sftResult$powerEstimate         # Record optimal power
}

# Output scale-free topology and mean connectivity plots
pdf("Scale_Independence_and_Mean_Connectivity.pdf", width = 10, height = 6)
par(mfrow = c(1, 2))
cex1 <- 0.9
# Plot scale independence
plot(sftResult$fitIndices[, 1], -sign(sftResult$fitIndices[, 3]) * sftResult$fitIndices[, 2],
     xlab = "Soft Threshold (power)", ylab = "Scale Free Topology Model Fit (signed R^2)",
     type = "n", main = "Scale Independence Analysis", cex.axis = 1.2, cex.lab = 1.3)
text(sftResult$fitIndices[, 1], -sign(sftResult$fitIndices[, 3]) * sftResult$fitIndices[, 2],
     labels = powerVector, cex = cex1, col = "blue")
abline(h = 0.90, col = "red", lwd = 2)
# Plot mean connectivity
plot(sftResult$fitIndices[, 1], sftResult$fitIndices[, 5],
     xlab = "Soft Threshold (power)", ylab = "Mean Connectivity", type = "n",
     main = "Network Connectivity Analysis", cex.axis = 1.2, cex.lab = 1.3)
text(sftResult$fitIndices[, 1], sftResult$fitIndices[, 5],
     labels = powerVector, cex = cex1, col = "blue")
dev.off()

# Use optimal power to construct adjacency matrix
adjacencyMatrix <- adjacency(exprMatrix, power = optimalPower)
cat("Optimal soft threshold (power) is:", optimalPower, "\n")   # Output optimal power

# Compute topological overlap matrix (TOM) and its dissimilarity
TOMMatrix <- TOMsimilarity(adjacencyMatrix)
dissTOM <- 1 - TOMMatrix

step <- step + 1
setTxtProgressBar(pb, step)

# ------------------------ Gene clustering and module detection ---------------------------
# Perform gene hierarchical clustering using TOM dissimilarity
geneDendro <- hclust(as.dist(dissTOM), method = "average")
pdf("Gene_Clustering.pdf", width = 12, height = 9)
plot(geneDendro, xlab = "", sub = "", main = "Gene Clustering Based on TOM", labels = FALSE, hang = 0.04)
dev.off()

# Use dynamic tree cutting to identify modules
minModuleSize <- 50                              # Minimum module size threshold
dynamicModuleLabels <- cutreeDynamic(dendro = geneDendro, distM = dissTOM,
                                     deepSplit = 2, pamRespectsDendro = FALSE,
                                     minClusterSize = minModuleSize)
moduleColors <- labels2colors(dynamicModuleLabels)  # Convert module labels to colors
pdf("Dynamic_Tree_Modules.pdf", width = 8, height = 6)
plotDendroAndColors(geneDendro, moduleColors, "Dynamic Tree Cut Modules",
                    dendroLabels = FALSE, hang = 0.03, addGuide = TRUE, guideHang = 0.05,
                    main = "Gene Dendrogram and Module Colors")
dev.off()

# Compute module eigengenes and cluster similar modules
moduleEigengenesList <- moduleEigengenes(exprMatrix, colors = moduleColors)
MEs <- moduleEigengenesList$eigengenes
moduleDiss <- 1 - cor(MEs)                        # Compute dissimilarity between module eigengenes
moduleEigDendro <- hclust(as.dist(moduleDiss), method = "average")
mergeThreshold <- 0.25                           # Set module merging threshold
pdf("Module_Clustering.pdf", width = 8, height = 6)
plot(moduleEigDendro, main = "Clustering of Module Eigengenes", xlab = "", sub = "")
abline(h = mergeThreshold, col = "red", lwd = 2)
dev.off()
# Merge similar modules
mergeResult <- mergeCloseModules(exprMatrix, moduleColors, cutHeight = mergeThreshold, verbose = 3)
mergedModuleColors <- mergeResult$colors
mergedMEs <- mergeResult$newMEs

# Pre- and post-merging module comparison
pdf("Merged_Modules_Comparison.pdf", width = 10, height = 6)
plotDendroAndColors(geneDendro, cbind(moduleColors, mergedModuleColors),
                    c("Original Modules", "Merged Modules"), dendroLabels = FALSE, hang = 0.03,
                    addGuide = TRUE, guideHang = 0.05, main = "Module Comparison Pre- and Post-Merging")
dev.off()

# Update module information
moduleColors <- mergedModuleColors
moduleEigengenes <- mergedMEs

step <- step + 1
setTxtProgressBar(pb, step)

# ------------------------ Module-trait relationship analysis ---------------------------
# Calculate correlation between module eigengenes and clinical traits
moduleTraitCor <- cor(moduleEigengenes, clinicalData, use = "p")
moduleTraitPvalues <- corPvalueStudent(moduleTraitCor, nrow(exprMatrix))

# Use ggplot2 to plot enhanced module-trait heatmap
corDF <- melt(moduleTraitCor)
pvalDF <- melt(moduleTraitPvalues)
heatmapDF <- merge(corDF, pvalDF, by = c("Var1", "Var2"))
colnames(heatmapDF) <- c("Module", "Trait", "Correlation", "Pvalue")

pdf("Module_Trait_Heatmap.pdf", width = 7, height = 6)
ggplot(heatmapDF, aes(x = Trait, y = Module, fill = Correlation)) +
  geom_tile(color = "white") +                              # Plot with white borders
  scale_fill_gradient2(low = "blue", high = "red", mid = "white",
                       midpoint = 0, limit = c(-1,1), space = "Lab",
                       name = "Correlation") +
  geom_text(aes(label = sprintf("%.2f\n(%.1e)", Correlation, Pvalue)), size = 3) +
  theme_minimal() +                                         # Use minimal theme
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, size = 12),
        axis.text.y = element_text(size = 12),
        plot.title = element_text(hjust = 0.5, size = 16)) +
  ggtitle("Module-Trait Correlation Heatmap")
dev.off()

step <- step + 1
setTxtProgressBar(pb, step)

# ------------------------ Compute module membership and gene significance -----------------------
# Compute gene-module correlation (module membership, MM) and gene-trait correlation (gene significance, GS)
geneModuleMembership <- as.data.frame(cor(exprMatrix, moduleEigengenes, use = "p"))
geneMMPvalue <- as.data.frame(corPvalueStudent(as.matrix(geneModuleMembership), nrow(exprMatrix)))
# Compute gene-trait correlation (gene significance, GS)
geneTraitSignificance <- as.data.frame(cor(exprMatrix, clinicalData, use = "p"))
geneGSPvalue <- as.data.frame(corPvalueStudent(as.matrix(geneTraitSignificance), nrow(exprMatrix)))

# Construct a comprehensive data frame with gene names, module membership, GS, and P values
geneNames <- colnames(exprMatrix)
geneInfo <- data.frame(Gene = geneNames, Module = moduleColors)
# Add MM for each module
for (mod in colnames(moduleEigengenes)) {
  geneInfo[, paste("MM_", mod, sep = "")] <- geneModuleMembership[, mod]
  geneInfo[, paste("p.MM_", mod, sep = "")] <- geneMMPvalue[, mod]
}
# Add GS for each trait
for (trait in colnames(clinicalData)) {
  geneInfo[, paste("GS_", trait, sep = "")] <- geneTraitSignificance[, trait]
  geneInfo[, paste("p.GS_", trait, sep = "")] <- geneGSPvalue[, trait]
}
# Sort gene info by module color
geneInfo <- geneInfo[order(geneInfo$Module), ]
write.table(geneInfo, file = "GeneInfo_Modules.txt", sep = "\t", row.names = FALSE, quote = FALSE)

step <- step + 1
setTxtProgressBar(pb, step)

# ------------------------ Output gene lists for each module ------------------------
# Output gene lists for each module
uniqueModules <- unique(moduleColors)            # Get unique modules
for (mod in uniqueModules) {                       
  moduleGenes <- geneNames[moduleColors == mod]   # Extract genes for current module
  outFileName <- paste0("ModuleGenes_", mod, ".txt")  # Define output file name
  write.table(moduleGenes, file = outFileName, sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)
}

step <- step + 1
setTxtProgressBar(pb, step)

# ------------------------ Calculate number of genes per module ------------------------
moduleSizes <- table(moduleColors)
moduleSizeDF <- as.data.frame(moduleSizes)
colnames(moduleSizeDF) <- c("Module", "GeneCount")

# Plot the number of genes per module
pdf("Module_Gene_Counts.pdf", width = 8, height = 6)
ggplot(moduleSizeDF, aes(x = Module, y = GeneCount, fill = Module)) +
  geom_bar(stat = "identity") +
  theme_minimal() +
  ggtitle("Gene Counts per Module") +
  xlab("Module") +
  ylab("Gene Count") +
  theme(text = element_text(size = 12))
dev.off()

# ------------------------ Generate Module-Gene Correlation Plots ------------------------
targetTrait <- "Disease"
allModules <- unique(moduleColors)

for (mod in allModules) {
  pdf(file = paste0("MM_vs_GS_", mod, ".pdf"), width = 6, height = 6)
  
  moduleGenes <- (moduleColors == mod)
  mmColName <- paste0("ME", mod)
  gsColName <- targetTrait
  
  MM <- as.numeric(geneModuleMembership[moduleGenes, mmColName])
  GS <- as.numeric(geneTraitSignificance[moduleGenes, gsColName])
  
  if (sum(!is.na(MM) & !is.na(GS)) >= 2) {  # At least 2 non-NA values needed
    corTest <- cor.test(MM, GS)
    corVal <- corTest$estimate
    pVal <- corTest$p.value
    
    plot(MM, GS,
         xlab = paste("Module Membership in", mod, "module"),
         ylab = paste("Gene Significance for", targetTrait),
         main = paste0("Module: ", mod, 
                       "\ncor=", signif(corVal, 3),
                       ", p=", format(pVal, scientific = TRUE, digits = 2)),
         pch = 21, bg = adjustcolor(mod, alpha.f = 0.6),
         col = "black", cex = 1.5)
    
    abline(lm(GS ~ MM), col = "blue", lwd = 2, lty = 2)
    abline(v = 0.8, h = 0.2, col = "orange", lty = 3, lwd = 1.5)
  } else {
    cat("Skipping module ", mod, " due to insufficient data for correlation test.\n")
  }
  
  dev.off()
}

# Boxplot and Violin plot
pdf("Boxplot_MM.pdf", width = 7, height = 6)
p_box <- ggplot(df, aes(x = Module, y = MM, fill = Module)) +
  geom_boxplot(alpha = 0.7) +
  theme_minimal() +
  labs(title = "Boxplot of Module Membership across Modules", y = "Module Membership") +
  theme(legend.position = "none")
print(p_box)
dev.off()

pdf("ViolinPlot_GS.pdf", width = 7, height = 6)
p_violin <- ggplot(df, aes(x = Module, y = GS, fill = Module)) +
  geom_violin(alpha = 0.7) +
  theme_minimal() +
  labs(title = "Violin Plot of Gene Significance across Modules", y = "Gene Significance") +
  theme(legend.position = "none")
print(p_violin)
dev.off()

# ------------------------ Module-to-Module Correlation ------------------------
moduleCor <- cor(moduleEigengenes, use = "p")
moduleCor_melt <- melt(moduleCor)

pdf("Module_Module_Correlation.pdf", width = 7, height = 6)
ggplot(moduleCor_melt, aes(x = Var1, y = Var2, fill = value)) +
  geom_tile(color = "white") +
  scale_fill_gradient2(low = "blue", high = "red", mid = "white", 
                       midpoint = 0, limit = c(-1, 1), space = "Lab", 
                       name = "Correlation") +
  geom_text(aes(label = sprintf("%.2f", value)), size = 3) +
  theme_minimal() +
  ggtitle("Module-to-Module Correlation Heatmap") +
  xlab("Module Eigengenes") +
  ylab("Module Eigengenes") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1))
dev.off()
