# Load required R packages
library(Seurat)        # Main package for single-cell analysis
library(ggplot2)       # Plotting
library(patchwork)     # Combining multiple plots
library(dplyr)         # Data processing
library(Rfast2)        # Fast data processing
library(hdf5r)         # Read/write h5 files
library(viridis)
library(glmGamPoi)
library(SingleR)
library(celldex)
library(RColorBrewer)

# User-defined parameters
project_id <- "LIHC"    # Project/sample name
work_dir <- "D:\\BaiduNetdiskDownload\\Nettoxin+MachineLearning+MolecularDocking\\Materials\\SingleCell+SpatialTranscriptomics\\23.SpatialTranscriptomicsDataAnalysis"  # Working directory
output_dir <- "SpatialAnalysisResults"  # Output folder
raw_h5_file <- "GSM6177599_NYU_BRCA0_Vis_processed_filtered_feature_bc_matrix.h5" # Raw expression matrix file
genes_to_plot <- c("EGFR", "NR3C2", "MIF", "PPARG", "MET", "MME", "NQO2")  # Add more genes as needed
logfc_cutoff <- 1      # LogFC threshold
adjp_cutoff <- 0.05    # Adjusted p-value threshold

# =======================
# Step 1: Set working directory and output directory
# =======================
setwd(work_dir)  # Set the current working directory
if (!dir.exists(output_dir)) { dir.create(output_dir) }  # Create output folder if it doesn't exist

cat("Step 1/10: Renaming files to standard format...\n")  # Progress message

# Rename files and standardize the names of 10x spatial transcriptomics files
# Rename the raw 10x Genomics spatial transcriptomics files to the standard filenames that Seurat and other tools recognize
file.rename("GSM6177599_NYU_BRCA0_Vis_processed_spatial_tissue_hires_image.png", "tissue_hires_image.png")      # High-resolution tissue image
file.rename("GSM6177599_NYU_BRCA0_Vis_processed_spatial_tissue_lowres_image.png", "tissue_lowres_image.png")    # Low-resolution tissue image
file.rename("GSM6177599_NYU_BRCA0_Vis_processed_spatial_scalefactors_json.json", "scalefactors_json.json")      # Spatial scale factors
file.rename("GSM6177599_NYU_BRCA0_Vis_processed_spatial_tissue_positions_list.csv", "tissue_positions_list.csv")# Tissue spatial coordinates

cat("Step 2/10: Reading expression matrix...\n")  # Progress message
# Read expression matrix
expr_matrix <- Read10X_h5(raw_h5_file)  # Read h5 format expression matrix

cat("Step 3/10: Reading spatial images and spatial information...\n")  # Progress message
# Read spatial images and spatial information
spatial_img <- Read10X_Image(
  image.dir = ".",      # Current directory
  filter.matrix = TRUE  # Filter matrix
)

cat("Step 4/10: Create Seurat object and mount images...\n")  # Progress message
# Create Seurat object
sp_obj <- CreateSeuratObject(counts = expr_matrix, assay = "Spatial", project = project_id)  # Create object
spatial_img <- spatial_img[Cells(x = sp_obj)]  # Match cells
DefaultAssay(spatial_img) <- "Spatial"         # Set default assay
sp_obj[["spatial_slice"]] <- spatial_img       # Mount images to the object

cat("Step 5/10: Preprocessing visualization...\n")  # Progress message
# Get the number of groups (e.g., by cluster, otherwise it's 1)
group_count <- length(unique(Idents(sp_obj)))

my_colors <- viridis::viridis(group_count, option = "C")  # You can choose "A"/"B"/"D", etc.

# Plot the violin plot of nCount_Spatial (no points, narrow width, automatic multi-color)
vln_plot <- VlnPlot(
  sp_obj,
  features = "nCount_Spatial",
  pt.size = 0,                        # No points
  cols = my_colors                    # Automatically assign colors
) +
  geom_boxplot(width = 0.08, outlier.shape = NA, fill = "white", color = "black", alpha = 0.3) +  # Narrow boxplot
  theme_minimal(base_size = 16) +
  theme(
    panel.grid = element_blank(),
    axis.text = element_text(color = "black", size = 14),
    axis.title = element_text(size = 16, face = "bold"),
    plot.title = element_text(hjust = 0.5, size = 18, face = "bold"),
    legend.position = "none"
  ) +
  labs(
    title = "nCount_Spatial Distribution",
    x = "Group",
    y = "nCount_Spatial"
  )

spatial_plot <- SpatialFeaturePlot(sp_obj, features = "nCount_Spatial") + theme(legend.position = "right")  # Spatial distribution

# Output two separate plots
pdf(file = file.path(output_dir, "FeatureDistribution_violin.pdf"), width = 5, height = 6)
print(vln_plot)
dev.off()

pdf(file = file.path(output_dir, "FeatureDistribution_spatial.pdf"), width = 9, height = 6)
print(spatial_plot)
dev.off()

cat("Step 6/10: Data normalization...\n")  # Progress message
# SCTransform normalization
sp_obj <- SCTransform(sp_obj, assay = "Spatial", verbose = FALSE)  # Normalize data

cat("Step 7/10: Dimensionality reduction and clustering...\n")  # Progress message
# PCA dimensionality reduction
sp_obj <- RunPCA(sp_obj, assay = "SCT", verbose = FALSE)  # PCA
sp_obj <- FindNeighbors(sp_obj, reduction = "pca", dims = 1:30)  # Find neighbors
sp_obj <- FindClusters(sp_obj, verbose = FALSE)  # Clustering
sp_obj <- RunUMAP(sp_obj, reduction = "pca", dims = 1:30)  # UMAP dimensionality reduction

cat("Step 8/10: Clustering and spatial distribution visualization...\n")  # Progress message
# Clustering and spatial distribution visualization
umap_plot <- DimPlot(sp_obj, reduction = "umap", label = TRUE)  # UMAP clustering
spatial_cluster_plot <- SpatialDimPlot(sp_obj, label = TRUE, label.size = 3)  # Spatial clustering

# Output two separate plots
pdf(file = file.path(output_dir, "ClusterDistribution_umap.pdf"), width = 8, height = 6)
print(umap_plot)
dev.off()

pdf(file = file.path(output_dir, "ClusterDistribution_spatial.pdf"), width = 8, height = 6)
print(spatial_cluster_plot)
dev.off()

# Individual spatial distribution for each cluster
pdf(file = file.path(output_dir, "ClusterSingleSpatial.pdf"), width = 12, height = 8)
SpatialDimPlot(
  sp_obj,
  cells.highlight = CellsByIdentities(object = sp_obj, idents = levels(sp_obj$seurat_clusters)),
  facet.highlight = TRUE,
  ncol = 4
)
dev.off()
# Create a new folder to save individual spatial distribution plots for each cluster
single_cluster_dir <- file.path(output_dir, "ClusterSingleSpatial")
if (!dir.exists(single_cluster_dir)) dir.create(single_cluster_dir)

# Get all cluster IDs
cluster_ids <- levels(sp_obj$seurat_clusters)

# Loop through to output spatial distribution plot for each cluster
for (cid in cluster_ids) {
  # Generate spatial distribution plot for current cluster
  p <- SpatialDimPlot(
    sp_obj,
    cells.highlight = CellsByIdentities(object = sp_obj, idents = cid),
    facet.highlight = FALSE,
    cols.highlight = c("orange", "grey90"),  # Orange for highlight, grey for background
    label = TRUE,
    label.size = 4
  ) +
    ggtitle(paste("Spatial Distribution - Cluster", cid)) +
    theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold"))
  
  # Save as PDF
  pdf(file = file.path(single_cluster_dir, paste0("Cluster_", cid, "_Spatial.pdf")), width = 8, height = 8)
  print(p)
  dev.off()
}


cat("Step 9/10: Differential expression analysis...\n")  # Progress message
# Differential expression analysis
all_markers <- FindAllMarkers(
  object = sp_obj,
  only.pos = FALSE,
  min.pct = 0.1,
  logfc.threshold = logfc_cutoff
)
# Filter markers based on threshold
sig_markers <- all_markers[
  (abs(as.numeric(as.vector(all_markers$avg_log2FC))) > logfc_cutoff &
     as.numeric(as.vector(all_markers$p_val_adj)) < adjp_cutoff),
]
write.table(sig_markers, file = file.path(output_dir, "SignificantMarkers.csv"), sep = ",", row.names = FALSE, quote = FALSE)

# Visualize some marker genes
pdf(file = file.path(output_dir, "TopMarkersSpatial.pdf"), width = 10, height = 8)
SpatialFeaturePlot(object = sp_obj, features = rownames(all_markers)[1:6], alpha = c(0.1, 1), ncol = 3)
dev.off()
cat("Step 5/10: Preprocessing visualization...\n")  # Progress message

# Get group count (e.g., by cluster, otherwise it's 1)
group_count <- length(unique(Idents(sp_obj)))

# Automatically generate enough colors (more vibrant, suitable for SCI aesthetics)
library(viridis)
my_colors <- viridis::viridis(group_count, option = "C")  # You can change to "A"/"B"/"D" etc.

# Plot the violin plot of nCount_Spatial (no points, narrow width, automatic multi-color)
vln_plot <- VlnPlot(
  sp_obj,
  features = "nCount_Spatial",
  pt.size = 0,                        # No points
  cols = my_colors                    # Automatically assign colors
) +
  geom_boxplot(width = 0.08, outlier.shape = NA, fill = "white", color = "black", alpha = 0.3) +  # Narrow boxplot
  theme_minimal(base_size = 16) +
  theme(
    panel.grid = element_blank(),
    axis.text = element_text(color = "black", size = 14),
    axis.title = element_text(size = 16, face = "bold"),
    plot.title = element_text(hjust = 0.5, size = 18, face = "bold"),
    legend.position = "none"
  ) +
  labs(
    title = "Spatial Transcript Count Distribution",
    x = "Group",
    y = "nCount_Spatial"
  )

pdf(file = file.path(output_dir, "FeatureDistribution_nCount_Spatial.pdf"), width = 7, height = 5)  # Output PDF
print(vln_plot)
dev.off()  # Close device
cat("Step 10/10: Spatial variable gene analysis and saving...\n")  # Progress message
# Spatial variable gene analysis
sp_obj <- NormalizeData(sp_obj, assay = "Spatial")  # Normalize data
sp_obj <- FindVariableFeatures(sp_obj, assay = "Spatial", selection.method = "vst", nfeatures = 2000)  # Find variable genes
top_var_genes <- VariableFeatures(sp_obj, assay = "Spatial")[1:100]  # Top 100 variable genes
sp_obj <- ScaleData(sp_obj, assay = "Spatial", features = top_var_genes)  # Standardize data
sp_obj <- FindSpatiallyVariableFeatures(
  sp_obj,
  assay = "Spatial",
  features = top_var_genes,
  selection.method = "moransi"
)

# Extract spatially variable genes (new Seurat version directly use VariableFeatures)
top_spatial_genes <- head(VariableFeatures(sp_obj, assay = "Spatial"), 6)

# Visualize spatial variable genes
pdf(file = file.path(output_dir, "SpatiallyVariableGenes.pdf"), width = 10, height = 8)
SpatialFeaturePlot(sp_obj, features = top_spatial_genes, ncol = 3, alpha = c(0.1, 1))
dev.off()

for (gene in genes_to_plot) {
  # Spatial clustering distribution plot
  p_spatial <- SpatialDimPlot(sp_obj, label = TRUE, label.size = 3)
  # Specify gene spatial expression plot
  p_gene <- SpatialFeaturePlot(sp_obj, features = gene, alpha = c(0.1, 1))
  # Output PDF, one file for each gene
  pdf(file = file.path(output_dir, paste0(gene, "_Spatial.pdf")), width = 10, height = 8)
  print(p_spatial + p_gene)
  dev.off()
}
# Save Seurat object
save(sp_obj, file = file.path(output_dir, "SpatialSeuratObject.RData"))  # Save object
# Assuming sp_obj is Seurat object
expr_matrix <- as.data.frame(GetAssayData(sp_obj, slot = "counts"))  # Or "data" for normalized data
write.csv(expr_matrix, file = file.path(output_dir, "expression_matrix.csv"))
meta_data <- sp_obj@meta.data
write.csv(meta_data, file = file.path(output_dir, "metadata.csv"))
umap_coords <- Embeddings(sp_obj, "umap")
write.csv(umap_coords, file = file.path(output_dir, "umap_coordinates.csv"))

# 3. Spatial variable gene distribution plot
sp_obj <- FindSpatiallyVariableFeatures(sp_obj, assay = "Spatial", selection.method = "moransi")
top_spatial_genes <- head(VariableFeatures(sp_obj, assay = "Spatial"), 6)
pdf(file = file.path(output_dir, "SpatialFeaturePlot_TopSpatialGenes.pdf"), width = 12, height = 8)
print(SpatialFeaturePlot(sp_obj, features = top_spatial_genes, ncol = 3))
dev.off()


# 4. Specify gene spatial expression plot

for (gene in genes_to_plot) {
  pdf(file = file.path(output_dir, paste0("SpatialFeaturePlot_", gene, ".pdf")), width = 8, height = 6)
  print(SpatialFeaturePlot(sp_obj, features = gene))
  dev.off()
}


# 2. Get reference dataset (for human use HumanPrimaryCellAtlasData, for mouse use MouseRNAseqData)
ref <- celldex::HumanPrimaryCellAtlasData()
# ref <- celldex::MouseRNAseqData()  # If using mouse data, uncomment this line

# 3. Extract expression matrix (use normalized data, suitable for SingleR)
expr <- GetAssayData(sp_obj, slot = "data")

# 4. Run SingleR for automatic annotation
singleR_result <- SingleR(
  test = expr,
  ref = ref,
  labels = ref$label.main
)

# 5. Add annotation results to Seurat object
sp_obj$celltype <- singleR_result$labels

# 6. Plot UMAP of cell type distribution
library(RColorBrewer)
celltype_levels <- unique(sp_obj$celltype)
n_celltypes <- length(celltype_levels)
my_colors <- brewer.pal(min(n_celltypes, 12), "Set3")
if (n_celltypes > 12) {
  my_colors <- colorRampPalette(brewer.pal(12, "Set3"))(n_celltypes)
}

umap_celltype_plot <- DimPlot(
  sp_obj,
  reduction = "umap",
  group.by = "celltype",
  label = TRUE,
  label.size = 5,
  repel = TRUE,
  cols = my_colors
) +
  ggtitle("Cell Type UMAP") +
  theme(
    plot.title = element_text(hjust = 0.5, size = 22, face = "bold"),
    legend.title = element_blank(),
    legend.text = element_text(size = 14)
  )

pdf(file = file.path(output_dir, "UMAP_celltype_autoAnnot_Set3.pdf"), width = 9, height = 7)
print(umap_celltype_plot)
dev.off()

library(Seurat)
library(ggplot2)

# 1. Ensure celltype is in meta.data and not NA/empty
sp_obj@meta.data$celltype <- as.character(sp_obj@meta.data$celltype)
sp_obj@meta.data$celltype[is.na(sp_obj@meta.data$celltype) | sp_obj@meta.data$celltype == ""] <- "Unknown"
sp_obj@meta.data$celltype <- factor(sp_obj@meta.data$celltype)

# 2. Set cell type as current identity
Idents(sp_obj) <- sp_obj@meta.data$celltype

# 3. Plot spatial distribution (let Seurat automatically assign colors)
spatial_celltype_plot <- SpatialDimPlot(
  sp_obj,
  label = TRUE,
  label.size = 4,
  repel = TRUE
) +
  ggtitle("Spatial Cell Type Annotation") +
  theme(
    plot.title = element_text(hjust = 0.5, size = 20, face = "bold"),
    legend.title = element_blank(),
    legend.text = element_text(size = 14)
  )

# 4. Export as PDF
pdf(file = file.path(output_dir, "Spatial_CellType_Annotation_Set3.pdf"), width = 10, height = 8)
print(spatial_celltype_plot)
dev.off()
celltype_count <- as.data.frame(table(sp_obj$celltype))
colnames(celltype_count) <- c("CellType", "Count")
write.csv(celltype_count, file = file.path(output_dir, "CellType_Count.csv"), row.names = FALSE)
split_markers <- split(all_markers, all_markers$cluster)
for (cid in names(split_markers)) {
  write.csv(split_markers[[cid]], file = file.path(output_dir, paste0("Markers_Cluster_", cid, ".csv")), row.names = FALSE)
}
spatial_var_genes <- VariableFeatures(sp_obj, assay = "Spatial")
write.csv(spatial_var_genes, file = file.path(output_dir, "SpatiallyVariableGenes.csv"), row.names = FALSE)
meta_data <- sp_obj@meta.data
umap_coords <- Embeddings(sp_obj, "umap")
meta_umap <- cbind(meta_data, umap_coords)
write.csv(meta_umap, file = file.path(output_dir, "MetaData_UMAP.csv"))

cat("Analysis process completed, results saved to: ", output_dir, "\n")  # End message
