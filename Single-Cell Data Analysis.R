# ------------------- Preload R packages and dependencies --------------------
library(Seurat)       # Main package for single-cell analysis
library(dplyr)        # Data manipulation and pipeline operations
library(ggplot2)      # Plotting
library(magrittr)     # Pipe operator %>%
library(RColorBrewer) # Color schemes
library(limma)        # Differential analysis
library(tidyr)        # Data manipulation (e.g., converting between wide and long formats)
library(NMF)          # Non-negative matrix factorization (some dependencies)
library(CellChat)     # Cell communication analysis
library(ggalluvial)   # Alluvial plot
library(svglite)      # Exporting SVG format plots
library(celldex)      # SingleR annotation reference database
library(SingleR)      # Automated cell type annotation
library(monocle)      # Single-cell trajectory analysis
library(patchwork)    # Combining plots
library(Matrix)       # Matrix operations
library(monocle3)     # Monocle3 for trajectory analysis

# ----------------- Set working directory -----------------
workDir <- "D:\\BaiduNetdiskDownload\\netpoison+machinelearning+moleculardocking\\data\\singlecell+spatialtranscriptome\\19.SinglecellAnalysis-ER+BreastCancer"  # Working directory
setwd(workDir)  # Set to working directory

# ----------- 1. Parameter settings ------------
logFC_filter       <- 1        # LogFC threshold for differential analysis
p_adj_filter       <- 0.05     # Adjusted p-value threshold for differential analysis
min_cells_gene     <- 5        # Genes must be detected in at least 5 cells
min_genes_per_cell <- 200      # Each cell must detect at least 200 genes
post_filter_cells  <- 300      # Minimum number of genes in a cell after secondary filtering
post_filter_mito   <- 20       # Mitochondrial percentage must not exceed this value (%)
n_top_var_features <- 2500     # Select top 2500 variable genes
n_pcs              <- 22       # Number of principal components for PCA
n_topmarker_heat   <- 10       # Display top 10 markers in heatmap for each cluster
cluster_resolution <- 0.6      # Clustering resolution
neighbor_dims      <- 15       # Number of principal components used for clustering and UMAP
qc_vln_width       <- 15       # Width of QC violin plot
qc_vln_height      <- 7        # Height of QC violin plot
input_expr_file    <- "expression_matrix.csv"  # Input expression data file
output_dir         <- "analysis_results"      # Output folder for results
# ----- Custom genes to focus on -----
target_genes <- c("EGFR", "NR3C2", "MIF", "PPARG", "MET", "MME", "NQO2")   # Multiple genes can be specified

# ----------- 2. Check if output directory exists -------
if(!dir.exists(output_dir)) dir.create(output_dir, recursive=TRUE)  # Create output directory if it does not exist
cat("Output directory set to:", output_dir, "\n")  # Output directory message

# ----------- 3. Data reading and preprocessing -------
cat("Step 1: Reading expression data...\n")  # Process progress message
if(!file.exists(input_expr_file)) stop("Expression data file does not exist!")  # Check if the input file exists
expr_table <- read.csv(input_expr_file, header=TRUE, sep=",", stringsAsFactors=FALSE, check.names=FALSE) # Read expression matrix
if(nrow(expr_table)==0) stop("Expression matrix is empty!")  # Check if the matrix is not empty
rownames(expr_table) <- expr_table[,1]   # First column is gene names, set as row names
gene_names <- expr_table[,1]             # Save gene names vector
expr_values <- as.matrix(expr_table[,-1]) # Remove the first column for the original expression values
expr_matrix <- expr_values                # Expression matrix to be used in Seurat later

# ----------- 4. Create Seurat object and QC violin plot ---------
cat("Step 2: Creating Seurat object...\n") # Process message
scObject <- CreateSeuratObject(
  counts = as.matrix(expr_matrix),         # Raw expression data
  project = "scRNAseqProject",             # Project name
  min.cells = min_cells_gene,              # Genes must appear in at least this many cells
  min.features = min_genes_per_cell,       # Cells must detect at least this many genes
  names.delim = "_"                        # Separator
)
scObject[["percent.mito"]] <- PercentageFeatureSet(scObject, pattern = "^MT-") # Mitochondrial gene percentage
pdf(file.path(output_dir, "QC_violin_basicMetrics_pubstyle.pdf"), width=12, height=6)
p <- VlnPlot(
  scObject,
  features = c("nFeature_RNA", "nCount_RNA", "percent.mito"),
  pt.size = 0,
  group.by = "orig.ident"
) +
  theme_classic(base_size = 16) +  # Advanced styling
  theme(
    legend.position = "right",
    axis.title.x = element_text(size = 15, face = "bold"),
    axis.title.y = element_text(size = 15, face = "bold"),
    axis.text.x  = element_text(size = 12, face = "bold", angle = 45, vjust=1, hjust=1),
    axis.text.y  = element_text(size = 12, face = "bold"),
    strip.text   = element_text(size = 15, face = "bold", color = "black")
  )
print(p)  # Must print
dev.off()

# ----------- 5. Secondary filtering and QC scatter plot -------
cat("Step 3: Secondary cell quality control...\n") # Process message
cell_num_before <- ncol(scObject) # Number of cells before filtering
scObject <- subset(scObject, subset = nFeature_RNA > post_filter_cells & percent.mito < post_filter_mito) # Filter based on gene count and mitochondrial percentage
cell_num_after <- ncol(scObject) # Number of cells after filtering
cat(sprintf("Cell filtering: Before %d, After %d.\n", cell_num_before, cell_num_after)) # Output cell filtering message
if(cell_num_after < 10) stop("Too few cells after filtering, check the thresholds!") # Stop if there are too few cells

pdf(file.path(output_dir, "QC_scatter_metrics.pdf"), width=13, height=7) # PDF output
plot1 <- FeatureScatter(scObject, feature1 = "nCount_RNA", feature2 = "percent.mito", pt.size = 1.5)   # UMI-mitochondrial ratio
plot2 <- FeatureScatter(scObject, feature1 = "nCount_RNA", feature2 = "nFeature_RNA", pt.size = 1.5)   # UMI-gene count
CombinePlots(plots = list(plot1, plot2)) # Combine plots
dev.off()

# ----------- 6. Normalization and variable genes -------
cat("Step 4: Normalization and variable genes...\n") # Process message
scObject <- NormalizeData(scObject, normalization.method="LogNormalize", scale.factor=10000) # Normalize
scObject <- FindVariableFeatures(scObject, selection.method="vst", nfeatures=n_top_var_features) # Find variable genes
pdf(file.path(output_dir, "VarGenes_overview.pdf"), width=10, height=6) # Output variable gene distribution
VariableFeaturePlot(scObject)
dev.off()

# ----------- 7. PCA dimensionality reduction and visualization ----------
cat("Step 5: PCA dimensionality reduction...\n") # Process message
scObject <- ScaleData(scObject) # Standardize data (mean 0, variance 1)
scObject <- RunPCA(scObject, npcs=n_pcs, features=VariableFeatures(scObject)) # PCA dimensionality reduction, using n_pcs principal components
pdf(file.path(output_dir, "PCA_geneLoadings.pdf")) # Visualize top genes of principal components
VizDimLoadings(scObject, dims=1:3, reduction="pca", nfeatures=25)
dev.off()
pdf(file.path(output_dir, "PCA_heatmap_topGenes.pdf"), width=8, height=7) # Heatmap of top genes for first three principal components
DimHeatmap(scObject, dims=1:3, cells=400, balanced=TRUE)
dev.off()

# ----------- 8. Clustering and UMAP dimensionality reduction ----------
cat("Step 6: Clustering and UMAP dimensionality reduction...\n") # Process message
scObject <- FindNeighbors(scObject, dims=1:neighbor_dims)      # Construct K-nearest neighbors graph
scObject <- FindClusters(scObject, resolution=cluster_resolution) # Clustering
scObject <- RunUMAP(scObject, dims=1:neighbor_dims)            # UMAP dimensionality reduction
nColors <- length(unique(scObject$seurat_clusters))             # Count number of clusters
myColors <- colorRampPalette(brewer.pal(12, "Set3"))(nColors)  # Custom colors
pdf(file.path(output_dir, "UMAP_clustered_samples.pdf"), width=7, height=5)
DimPlot(scObject, reduction="umap", label=TRUE, cols=myColors) # UMAP plot with labels
dev.off()
write.csv(data.frame(Cell=colnames(scObject), Cluster=scObject$seurat_clusters), 
          file=file.path(output_dir, "CellCluster_UMAP_assignments.csv"), row.names=FALSE) # Save cluster info for each cell

# ----------- 9. Differential gene search / Heatmap -----------
cat("Step 7: Differential expression analysis...\n") # Process message
marker_df <- tryCatch({
  FindAllMarkers(scObject, only.pos=TRUE, min.pct=0.2, logfc.threshold=logFC_filter) # Differential expression markers for all clusters
}, error=function(e){cat("Marker analysis failed\n"); NULL})
if(!is.null(marker_df) && nrow(marker_df)>0){
  sigMarkers <- marker_df[abs(marker_df$avg_log2FC)>logFC_filter & marker_df$p_val_adj<p_adj_filter,]
  write.csv(sigMarkers, file=file.path(output_dir, "Cluster_Markers_DEGs.csv"), row.names=FALSE)
  topmarker <- marker_df %>% group_by(cluster) %>% top_n(n_topmarker_heat, avg_log2FC)
  # Check if genes are in object
  valid_genes <- topmarker$gene[topmarker$gene %in% rownames(scObject)]
  if(length(valid_genes) > 0){
    pdf(file.path(output_dir, "Markers_DoHeatmap.pdf"))
    print(DoHeatmap(scObject, features=valid_genes, size=4) + NoLegend())
    dev.off()
  } else {
    cat("No valid marker genes found for heatmap.\n")
  }
} else {
  cat('No significant markers found.\n')
}

# ----------- 10. SingleR cell type annotation + Merge marker table (immediately after marker analysis, to avoid variable loss) -----------
cat("Step 8: SingleR automated cell type annotation...\n") # Process message
expr4singler <- GetAssayData(scObject, slot = "data")                # Get expression data for SingleR
clusters4singler <- scObject$seurat_clusters                         # Get cluster labels
ref_hpa <- celldex::HumanPrimaryCellAtlasData()                      # Load human primary cell reference
singler_result <- SingleR(
  test = expr4singler,
  ref = ref_hpa,
  labels = ref_hpa$label.main,
  clusters = clusters4singler
)   # Run SingleR annotation
scObject$SingleR_celltype <- singler_result$labels[as.numeric(scObject$seurat_clusters)+1]  # Write annotation back to metadata
write.csv(
  data.frame(Cluster=rownames(singler_result), CellType=singler_result$labels),
  file = file.path(output_dir, "CellCluster_AutoAnno_SingleR.csv"), row.names=FALSE
)   # Output annotation table
if(!is.null(marker_df) && !is.null(singler_result)) {
  cluster_anno <- data.frame(
    cluster = as.character(rownames(singler_result)),
    CellType = singler_result$labels,
    stringsAsFactors = FALSE
  )  # Create cluster annotation table
  marker_df$cluster <- as.character(marker_df$cluster)
  marker_df_anno <- marker_df %>% left_join(cluster_anno, by = "cluster") # Merge marker and annotation
  write.csv(marker_df_anno, file=file.path(output_dir,"Cluster_Markers_DEGs_with_CellType.csv"), row.names=FALSE)
}

nCellTypes <- length(unique(scObject$SingleR_celltype))  # Count number of cell types
celltypeColors <- colorRampPalette(brewer.pal(12, "Set3"))(nCellTypes) # Colors
pdf(file.path(output_dir, "UMAP_celltype_autoAnnot_Set3.pdf"), width = 8, height = 6)
DimPlot(scObject, group.by = "SingleR_celltype", reduction = "umap", label = TRUE, cols = celltypeColors) # UMAP plot with cell type annotation
dev.off()

# ----------- 11. Cell type statistics and visualization (Alluvial plot etc.) -----------
cat("Step 9: Various statistical visualizations...\n") # Process message
meta_df <- scObject@meta.data
celltype_stats <- as.data.frame(table(
  Sample = meta_df$orig.ident, 
  CellType = meta_df$SingleR_celltype
))         # Count by sample and cell type
celltype_stats <- celltype_stats %>%
  group_by(Sample) %>%
  mutate(Ratio = Freq / sum(Freq)) %>%
  ungroup()  # Calculate proportion of each cell type in each sample
celltype_stats$Sample <- factor(celltype_stats$Sample, levels = unique(celltype_stats$Sample)) # Factorize
celltype_stats$CellType <- factor(celltype_stats$CellType, levels = unique(celltype_stats$CellType)) # Factorize
cell_types <- levels(celltype_stats$CellType) # Get all cell types
nColors <- length(cell_types) # Count of cell types
myColors <- colorRampPalette(brewer.pal(12, "Set3"))(nColors) # Colors
names(myColors) <- cell_types # Name colors by cell type

pdf(file.path(output_dir, "Sample_CellType_Composition_barplot.pdf"), width=7, height=6) # Open PDF
ggplot(celltype_stats, aes(x = Sample, y = Ratio, fill = CellType)) +
  geom_bar(stat = "identity", position = "fill", width = 0.7, color = "grey70") +
  scale_y_continuous(expand = c(0,0), labels = scales::percent, name = "Proportion") +
  scale_fill_manual(values = myColors, name="Cell Type") +
  labs(x = "Sample") +
  theme_classic(base_size=16) +
  coord_flip() +  
  theme(
    legend.title=element_text(size=14),
    legend.text=element_text(size=13),
    axis.text = element_text(size=13),
    axis.title = element_text(size=14)
  ) # Plot bar chart of cell type proportions per sample
dev.off()

cell_counts <- as.data.frame(table(Sample = meta_df$orig.ident, CellType = meta_df$SingleR_celltype)) # Count per sample
write.csv(cell_counts, file.path(output_dir, "CellNumber_perSample_CellType.csv"), row.names = FALSE) # Output count table
celltype_matrix <- celltype_stats %>% select(Sample, CellType, Ratio) %>%
  tidyr::spread(CellType, Ratio, fill = 0)
write.csv(celltype_matrix, file.path(output_dir, "CellType_Proportion_Matrix.csv"), row.names=FALSE) # Output matrix
cell_annot <- data.frame(CellBarcode = rownames(meta_df), Sample = meta_df$orig.ident,
                         Cluster = meta_df$seurat_clusters, CellType = meta_df$SingleR_celltype)
write.csv(cell_annot, file.path(output_dir, "Cell_Full_Annotation.csv"), row.names=FALSE) # Output full annotation table

# Marker count and plot
if (exists("marker_df_anno") && nrow(marker_df_anno) > 0) {
  gene_count_by_celltype <- marker_df_anno %>%
    group_by(CellType) %>%
    summarise(gene_number = n_distinct(gene)) %>%
    arrange(desc(gene_number))
  write.csv(gene_count_by_celltype, file = file.path(output_dir, "GeneNumber_per_CellType.csv"), row.names = FALSE)
  pdf(file.path(output_dir, "MarkerGeneCount_perCellType_bar.pdf"), width=8, height=5)
  p_bar <- ggplot(gene_count_by_celltype, aes(x = reorder(CellType, gene_number), y = gene_number, fill=CellType)) +
    geom_bar(stat="identity", width=0.7, color="grey40") +
    scale_fill_manual(values=colorRampPalette(brewer.pal(8,"Set2"))(nrow(gene_count_by_celltype))) +
    coord_flip() +
    labs(x="Cell Type", y="Number of Marker Genes", title="Number of Marker Genes per Cell Type") +
    theme_classic(base_size=16) +
    theme(legend.position = "none")
  print(p_bar)
  dev.off()
}

# Alluvial plot
top_genes_per_CT <- marker_df_anno %>%
  group_by(CellType) %>% top_n(5, abs(avg_log2FC)) %>% ungroup() # Top 5 markers per cell type
pdf(file.path(output_dir, "MarkerGene_CellType_Alluvial.pdf"), width=9, height=6)
ggplot(top_genes_per_CT, aes(axis1 = CellType, axis2 = gene, y = abs(avg_log2FC))) +
  geom_alluvium(aes(fill=CellType), width=1/12) +
  geom_stratum(width=1/6, fill="grey90", color="black") +
  geom_text(stat="stratum", aes(label=after_stat(stratum)), size=3) +
  scale_x_discrete(limits = c("CellType","target_genes"), expand = c(.05, .05)) +
  theme_minimal(base_size=14) +
  ggtitle("Top Marker Genes Alluvial Plot")
dev.off()


# ----------- PCA variance explained and recommended number of PCs output -----------
pca_stdev <- scObject[["pca"]]@stdev
pca_var_explained <- (pca_stdev^2) / sum(pca_stdev^2)
cumulative_var <- cumsum(pca_var_explained)
pca_table <- data.frame(
  PC = seq_along(pca_var_explained),
  Variance_Explained = pca_var_explained,
  Cumulative_Variance = cumulative_var
)
write.csv(pca_table, file = file.path(output_dir, "PCA_Variance_Explained.csv"), row.names=FALSE)

opt_cutoff <- 0.8  # Recommended principal component cumulative variance threshold
best_n_pcs <- which(cumulative_var >= opt_cutoff)[1]
write.csv(
  data.frame(Recommended_n_PCs = best_n_pcs, Cumulative_Variance = cumulative_var[best_n_pcs]),
  file = file.path(output_dir, "PCA_Recommended_nPCs.csv"),
  row.names=FALSE
)

# Loop over target genes for specific analysis and plots
for (target_gene in target_genes) {
  # ---- Check if the gene is in the data ----
  if(! target_gene %in% rownames(scObject)) {
    cat("Warning: Specified gene", target_gene, "is not in the expression matrix!\n")
    next
  }
  
  # --- 1. Plot UMAP gene expression ---
  pdf(file.path(output_dir, paste0(target_gene, "_UMAP_FeaturePlot.pdf")), width=7, height=6)
  print(
    FeaturePlot(
      scObject, 
      features = target_gene, 
      reduction = "umap", 
      cols = c("lightgrey", "red"), 
      pt.size = 1,
      label = TRUE
    ) + 
      ggtitle(paste(target_gene, "Expression (UMAP)"))
  )
  dev.off()
  
  # By cluster
  pdf(file.path(output_dir, paste0(target_gene, "_VlnPlot_byCluster.pdf")), width=8, height=6)
  p2 <- VlnPlot(
    scObject, 
    features = target_gene, 
    group.by = "seurat_clusters", 
    pt.size = 0, # No small dots displayed
    slot = "data"
  ) +
    geom_boxplot(width=0.15, outlier.size=0, fill=NA, color="black", lwd=0.7) +
    theme_classic(base_size=16) +
    theme(
      legend.position = "right",
      axis.title.x = element_text(size = 15, face = "bold"),
      axis.title.y = element_text(size = 15, face = "bold"),
      axis.text.x  = element_text(size = 12, face = "bold", angle = 45, vjust=1, hjust=1),
      axis.text.y  = element_text(size = 12, face = "bold"),
      strip.text   = element_text(size = 15, face = "bold", color = "black")
    ) +
    labs(x = NULL, y = "Normalized Expression") +
    ggtitle(paste(target_gene, "by Cluster"))
  print(p2)
  dev.off()
  
  # --- 3. Export mean expression per group (cell type/cluster) ---
  avg_by_celltype <- AverageExpression(scObject, features = target_gene, group.by = "SingleR_celltype")$RNA
  avg_by_cluster  <- AverageExpression(scObject, features = target_gene, group.by = "seurat_clusters")$RNA
  
  write.csv(avg_by_celltype, file.path(output_dir, paste0(target_gene, "_Average_By_CellType.csv")))
  write.csv(avg_by_cluster,  file.path(output_dir, paste0(target_gene, "_Average_By_Cluster.csv")))
  
  # --- 4. Export expression per cell ---
  gene_expr_vec <- FetchData(scObject, vars = target_gene)
  cell_anno <- data.frame(
    CellBarcode = colnames(scObject),
    CellType = scObject$SingleR_celltype,
    Cluster = scObject$seurat_clusters,
    Gene_Expression = as.vector(gene_expr_vec[,1])
  )
  write.csv(cell_anno, file.path(output_dir, paste0(target_gene, "_Expression_perCell.csv")), row.names=FALSE)
  
  # ====== Custom UMAP + bar chart (same cluster colors, full cell type names) ======
  # Read annotation table
  anno_path <- file.path(output_dir, "CellCluster_AutoAnno_SingleR.csv")
  anno_df <- read.csv(anno_path, stringsAsFactors = FALSE)
  cluster_col <- grep("cluster", colnames(anno_df), ignore.case = TRUE, value = TRUE)[1]
  celltype_col <- grep("cell.*type", colnames(anno_df), ignore.case = TRUE, value = TRUE)[1]
  if(is.na(cluster_col) | is.na(celltype_col)) stop("Cluster or cell type columns not found in the annotation table!")
  anno_df[[cluster_col]] <- as.character(anno_df[[cluster_col]])
  
  # UMAP data
  umap_df <- as.data.frame(Embeddings(scObject, "umap"))
  umap_cols <- grep("UMAP|Dim", colnames(umap_df), value = TRUE, ignore.case = TRUE)
  if(length(umap_cols) >= 2) {
    colnames(umap_df)[match(umap_cols[1:2], colnames(umap_df))] <- c("UMAP_1", "UMAP_2")
  } else if(ncol(umap_df) == 2) {
    colnames(umap_df) <- c("UMAP_1", "UMAP_2")
  } else {
    stop("Cannot find UMAP coordinate columns!")
  }
  umap_df$Cluster <- as.character(scObject$seurat_clusters)
  umap_df$CellBarcode <- rownames(umap_df)
  gene_found <- grep(paste0("^", target_gene, "$"), rownames(scObject), value = TRUE, ignore.case = TRUE)
  if(length(gene_found) == 0) stop(paste("Gene", target_gene, "not found in expression matrix!"))
  gene_to_use <- gene_found[1]
  umap_df$Expression <- FetchData(scObject, vars = gene_to_use)[,1]
  
  # Merge annotation
  umap_df <- left_join(umap_df, anno_df, by = setNames(cluster_col, "Cluster"))
  if(!(celltype_col %in% colnames(umap_df))) stop(paste("Cell type column", celltype_col, "not found after merge!"))
  
  # Calculate mean expression per cluster
  cluster_stats <- umap_df %>%
    group_by(Cluster, .data[[celltype_col]]) %>%
    summarise(AvgExpr = mean(Expression), .groups = "drop") %>%
    arrange(Cluster)
  colnames(cluster_stats)[2] <- "CellType"
  
  # Calculate cluster center for labels
  label_df <- umap_df %>%
    group_by(Cluster, .data[[celltype_col]]) %>%
    summarise(UMAP_1 = mean(UMAP_1), UMAP_2 = mean(UMAP_2), .groups = "drop")
  colnames(label_df)[2] <- "CellType"
  
  # Color palette
  cluster_levels <- sort(unique(umap_df$Cluster))
  cluster_colors <- setNames(colorRampPalette(brewer.pal(12, "Set3"))(length(cluster_levels)), cluster_levels)
  
  # UMAP main plot
  p_umap <- ggplot(umap_df, aes(x=UMAP_1, y=UMAP_2)) +
    geom_point(aes(color=factor(Cluster)), size=1, alpha=0.7) +
    scale_color_manual(values=cluster_colors, name="Cluster") +
    geom_text(data=label_df,
              aes(label=paste0("c-", Cluster, "\n", CellType)),
              color="black", size=4, fontface="bold") +
    theme_classic(base_size=16) +
    ggtitle(target_gene) +
    theme(
      plot.title = element_text(size=22, face="bold", hjust=0.5),
      legend.position = "none"
    )
  
  # Bar chart
  cluster_stats$ClusterLabel <- paste0("c-", cluster_stats$Cluster)
  cluster_stats$ClusterLabel <- factor(cluster_stats$ClusterLabel, levels = paste0("c-", cluster_levels))
  cluster_stats$CellTypeLabel <- cluster_stats$CellType
  max_expr <- max(cluster_stats$AvgExpr)
  offset <- max_expr * 0.03  # Move 3% to the right to display full names
  
  cluster_stats$Cluster <- as.character(cluster_stats$Cluster)
  cluster_stats$ClusterLabel <- paste0("c-", cluster_stats$Cluster)
  cluster_stats$ClusterLabel <- factor(cluster_stats$ClusterLabel, levels = paste0("c-", cluster_levels))
  cluster_stats$CellTypeLabel <- cluster_stats$CellType
  
  p_legend <- ggplot(cluster_stats, aes(x=ClusterLabel, y=AvgExpr, fill=Cluster)) +
    geom_bar(stat="identity", width=0.7) +
    scale_fill_manual(values=cluster_colors, guide="none") +
    geom_text(aes(x=ClusterLabel, y=AvgExpr + offset, label=CellTypeLabel),
              hjust=0, vjust=0.5, size=5, fontface="plain", color="black") +
    coord_flip(clip = "off") +
    labs(x=NULL, y="Avg Expression", title="") +
    theme_minimal(base_size=14) +
    theme(
      axis.text.y = element_text(size=13, face="bold"),
      axis.text.x = element_text(size=12),
      axis.title.x = element_text(size=14),
      plot.margin = margin(5, 80, 5, 5)
    )
  
  # Combine plots
  p_final <- p_umap + p_legend + patchwork::plot_layout(widths = c(2.5, 1.2))
  
  pdf(file.path(output_dir, paste0(target_gene, "_UMAP_withLegend.pdf")), width=12, height=6)
  print(p_final)
  dev.off()
  cat("Custom UMAP expression plot output: ", file.path(output_dir, paste0(target_gene, "_UMAP_withLegend.pdf")), "\n")
}

cat("All results/tables/plots have been output to the folder: ", output_dir, "\n") # Process end message
