# ========================== 0. Set Working Directory (Modify as per your actual path) ==========================
setwd("E:\\BaiduNetdiskDownload\\Bioinformatics_Analysis\\Virus+Machine_Learning+Molecular_Docking\\Data\\15..Differential_Expression_Analysis_Control_vs_Experiment-Multi-Data")  # It's recommended to use forward slashes to avoid errors caused by Windows backslashes

threshold_logFC <- 0.585  # Log2 fold change threshold
threshold_adjP  <- 0.05    # Adjusted p-value threshold
max_display_genes <- 100    # Maximum number of genes to display in the heatmap for both upregulated and downregulated sides
result_dir <- "result_csv"  # Result output directory
if(!dir.exists(result_dir)) dir.create(result_dir)  # Create result folder

# Record Step 1 start time
step1_start <- Sys.time()
cat("[Step 1] Starting...\n")

# Load required R packages -----------------------------------------------------
library(limma)    # For linear model and differential expression analysis

# Check and install pheatmap package -----------------------------------------------------
if (!requireNamespace("pheatmap", quietly = TRUE)) {
  install.packages("pheatmap")
}
if (!requireNamespace("ggplot2", quietly = TRUE)) {
  install.packages("ggplot2")
}
library(ggplot2)
library(ggrepel)
library(pheatmap) # For creating heatmaps

# Check and install RColorBrewer package (for richer color schemes) ---------------------------
if (!requireNamespace("RColorBrewer", quietly = TRUE)) {
  install.packages("RColorBrewer")
}
library(RColorBrewer)

# Record Step 1 end time
step1_end <- Sys.time()
cat("[Step 1] Completed, time taken:", 
    round(difftime(step1_end, step1_start, units="secs"), 2), "seconds\n\n")

# ========================== 2. Parameter Setup and File Path Configuration ==========================
step2_start <- Sys.time()
cat("[Step 2] Starting parameter setup and file path configuration...\n")

# Define input file paths (modify as per actual data) -----------------------
file_expr  <- "GSE15852.csv"  # Gene expression matrix file

step2_end <- Sys.time()
cat("[Step 2] Completed, time taken:", 
    round(difftime(step2_end, step2_start, units="secs"), 2), "seconds\n\n")

# ========================== Read Expression Matrix and Ensure Numeric Data Type ==========================
file_expr <- "GSE15852.csv" # Modify to your actual data file name

# Automatically detect delimiter
tmp_head <- readLines(file_expr, 1)
sep <- ifelse(grepl(",", tmp_head), ",", "\t")

# Read the raw expression file, with genes as rows and samples as columns
expr_raw <- read.table(file_expr, header=TRUE, sep=sep, check.names=FALSE, stringsAsFactors=FALSE)
rownames(expr_raw) <- expr_raw[,1]
expr_mat <- expr_raw[,-1, drop=FALSE]

# Force convert to matrix and ensure numeric type
expr_mat <- as.matrix(expr_mat)
expr_mat <- apply(expr_mat, 2, as.numeric) # Convert each column to numeric
rownames(expr_mat) <- rownames(expr_raw)
colnames(expr_mat) <- colnames(expr_raw)[-1] # Keep column names
combined_expr <- expr_mat

# Check if all elements are numeric
if(!is.numeric(expr_mat)) stop("Expression matrix contains non-numeric columns!")
cat("Expression matrix dimensions:", dim(expr_mat)[1], "genes x", dim(expr_mat)[2], "samples\n")

# ========================== Automatically Determine Group Information ==========================
sample_names <- colnames(expr_mat)
group_info <- ifelse(grepl("_con$", sample_names, ignore.case = TRUE), "Control",
                     ifelse(grepl("_tra$", sample_names, ignore.case = TRUE), "Treatment", "Unknown"))
if(any(group_info == "Unknown")) stop("Unknown group in sample names, please check the suffix!")
num_ctrl <- sum(group_info == "Control")
num_treat <- sum(group_info == "Treatment")
cat("Group information: Control =", num_ctrl, ", Treatment =", num_treat, "\n")

# ========================== Differential Expression Analysis (LIMMA) ==========================
library(limma)
group_labels <- factor(group_info, levels = c("Control", "Treatment"))
design_mat <- model.matrix(~0 + group_labels)
colnames(design_mat) <- c("Control", "Treatment")
fit <- lmFit(expr_mat, design_mat)
contrast_mat <- makeContrasts(Treatment - Control, levels = design_mat)
fit2 <- contrasts.fit(fit, contrast_mat)
fit2 <- eBayes(fit2)
all_diff_results <- topTable(fit2, adjust.method = "fdr", number = Inf)
cat("Differential analysis completed! Genes with FDR < 0.05:", sum(all_diff_results$adj.P.Val < 0.05), "\n")

# Optional: Output the full differential expression table
write.table(cbind(Gene=rownames(all_diff_results), all_diff_results),
            file="DE_results.csv", sep=",", quote=FALSE, row.names=FALSE)

# ========================== Step 6: Filter Significant Differentially Expressed Genes and Output ==========================
step6_start <- Sys.time()
cat("[Step 6] Starting to filter significant differentially expressed genes and output the table with necessary information...\n")

# Filter significant upregulated or downregulated genes based on the set thresholds
significant_DEGs <- all_diff_results[with(all_diff_results,
                                          (abs(logFC) > threshold_logFC & adj.P.Val < threshold_adjP)), ]

# Organize the output format, add "Gene" column to display gene names
output_DEGs <- cbind(Gene = rownames(significant_DEGs), significant_DEGs)

# Calculate standard error (SE)
SE <- ifelse(as.numeric(output_DEGs[, "t"]) != 0,
             abs(as.numeric(output_DEGs[, "logFC"]) / as.numeric(output_DEGs[, "t"])),
             NA)
output_DEGs <- cbind(output_DEGs, SE = SE)

# Write the output table to a file, ensuring all necessary information is displayed
write.table(output_DEGs, file = "DE_significant_genes.csv", sep = ",", quote = FALSE, row.names = FALSE)

step6_end <- Sys.time()
cat("[Step 6] Completed, time taken:", round(difftime(step6_end, step6_start, units = "secs"), 2), "seconds\n\n")

# ========================== 7. Plot Heatmap ==========================
step7_start <- Sys.time()
cat("[Step 7] Starting to plot heatmap\n")

# 1. Prepare Data for Plotting ------------------------------------------------------------
ordered_DEGs <- significant_DEGs[order(as.numeric(as.vector(significant_DEGs$logFC))), ]
ordered_gene_names <- rownames(ordered_DEGs)
total_DEG_count <- length(ordered_gene_names)

if (total_DEG_count > (max_display_genes * 2)) {
  selected_gene_set <- ordered_gene_names[c(1:max_display_genes, 
                                            (total_DEG_count - max_display_genes + 1):total_DEG_count)]
} else {
  selected_gene_set <- ordered_gene_names
}
heatmap_expr <- combined_expr[selected_gene_set, ]

# 2. Build Sample Annotation and Set Group Colors ------------------------------------------
sample_annotation <- data.frame(Group = factor(c(rep("Control", num_ctrl), 
                                                 rep("Treat", num_treat))))
rownames(sample_annotation) <- colnames(combined_expr)

annotation_colors <- list(
  Group = c("Control" = "#66C2A5",    # Light Green
            "Treat"   = "#FC8D62")     # Light Orange
)

# 3. Define Richer Color Palette Using RColorBrewer's "RdYlBu" Reversed Palette ------------------
color_palette <- colorRampPalette(rev(brewer.pal(11, "RdYlBu")))(255)

# 4. Prepare Heatmap Object (Add Main Title), silent=TRUE means no direct plot --------
heatmap_result <- pheatmap(
  mat               = heatmap_expr,
  annotation_col    = sample_annotation,
  annotation_colors = annotation_colors,
  color             = color_palette,
  cluster_cols      = FALSE,
  show_colnames     = FALSE,
  scale             = "row",
  fontsize          = 12,
  fontsize_row      = 7,
  fontsize_col      = 10,
  border_color      = NA,
  main              = "Differential Expression Heatmap",
  silent            = TRUE
)

# 5. Calculate the Sample Counts for Control and Treatment Groups, and Combine Text ------------------------------------
control_count <- num_ctrl
treatment_count <- num_treat
sample_text <- paste("Control:", control_count, "| Treat:", treatment_count)

# 6. Save Plot to PDF Using Grid Layout, Heatmap and Text in Two Parts -----------------------
library(grid)
pdf(file = "DE_heatmap.pdf", height = 8, width = 10)
grid.newpage()
pushViewport(viewport(layout = grid.layout(nrow = 2, 
                                           heights = unit(c(0.93, 0.07), "npc"))))
grid.draw(heatmap_result$gtable)
popViewport()
grid.text(label = sample_text,
          x = 0.5, 
          y = 0.5,
          gp = gpar(fontsize = 13, fontface = "bold", col = "#333333"))
popViewport()
popViewport()
dev.off()

step7_end <- Sys.time()
cat("[Step 7] Completed, time taken:", 
    round(difftime(step7_end, step7_start, units="secs"), 2), "seconds\n\n")

# ========================== 8. Plot Volcano Plot ==========================
step8_start <- Sys.time()
cat("[Step 8] Starting to plot volcano plot...\n")

# Add significance status to each gene, output label with space
significance_status <- ifelse(
  (all_diff_results$adj.P.Val < threshold_adjP & abs(all_diff_results$logFC) > threshold_logFC),
  ifelse(all_diff_results$logFC > threshold_logFC, "Up regulated", "Down regulated"),
  "Not Significant"
)
all_diff_results$Significance <- significance_status

# Construct volcano plot and update color mapping to match significance status
volcano_plot <- ggplot(all_diff_results, aes(x = logFC, y = -log10(adj.P.Val))) +
  geom_point(aes(color = Significance), size = 2.5, alpha = 0.8) +
  scale_color_manual(values = c("Down regulated"  = "#1E90FF", 
                                "Not Significant" = "#808080", 
                                "Up regulated"    = "#FF4500")) +
  geom_vline(xintercept = c(-threshold_logFC, threshold_logFC), 
             linetype = "dashed", color = "black", size = 0.5) +
  geom_hline(yintercept = -log10(threshold_adjP), 
             linetype = "dashed", color = "black", size = 0.5) +
  labs(title = "Volcano Plot of Differential Expression",
       x = "Log2 Fold Change",
       y = "-Log10 Adjusted P-value") +
  theme_minimal(base_size = 14) +
  theme(plot.title    = element_text(face = "bold", hjust = 0.5, color = "#2F4F4F"))

# Save the volcano plot to PDF
ggsave("DE_volcano_with_labels.pdf", volcano_plot, width=8, height=8, dpi=300)
# ========================== All steps completed ==========================
cat("All steps completed successfully!\n")
