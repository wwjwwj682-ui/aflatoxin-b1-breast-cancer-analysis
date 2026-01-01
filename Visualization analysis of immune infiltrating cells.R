# If not installed yet, uncomment the code below to install the packages

# ------------------ Load Required Packages ------------------
library(reshape2)
library(ggplot2)
library(RColorBrewer)
library(ggpubr)
library(dplyr)
library(broom)
library(ggsci)
library(corrplot)
library(ggridges)

library(ggcorrplot)  
# ------------------ Set Working Directory and Data Path ------------------
setwd("I:\\2025 Tutorials New\\11.7.5, Bioinformatics and Machine Learning to Identify Key Diagnostic Genes\\31.Immune Infiltration Cell Visualization Analysis")
inputFile <- "CIBERSORT-Results.csv"

# ------------------ Data Reading and Preprocessing ------------------
# Read data (assuming each row represents a sample, and columns are proportions of immune cells)
rt <- read.table(inputFile, header = TRUE, sep = ",", 
                 check.names = FALSE, row.names = 1)

# Determine groups based on row names: rows ending with _con are Control, and those ending with _tre are Treat
rt$Group <- ifelse(grepl("_con$", rownames(rt), ignore.case = TRUE), "Control",
                   ifelse(grepl("_tre$", rownames(rt), ignore.case = TRUE), "Treat", NA))
# Add sample name column
rt$Sample <- rownames(rt)

# Get the sample names for Control and Treat, and construct the sample order: Control -> gap -> Treat
control_samples <- rownames(rt)[rt$Group == "Control"]
treat_samples   <- rownames(rt)[rt$Group == "Treat"]
all_samples_ordered <- c(control_samples, "gap", treat_samples)

# ------------------ Data Transformation ------------------
data_long <- melt(rt, id.vars = c("Sample", "Group"), 
                  variable.name = "Immune", 
                  value.name = "Fraction")
# Specify factor levels to ensure "gap" stays
data_long$Sample <- factor(data_long$Sample, levels = all_samples_ordered)

# -------- Export Table 1: Long-format Data --------
write.csv(data_long, file = "barplot_data_long.csv", row.names = FALSE)
cat("Barplot long-format data has been saved as: barplot_data_long.csv\n")

# ------------------ Draw Box Plot ------------------
# Calculate sample count for each group
countControl <- length(unique(data_long$Sample[data_long$Group == "Control"]))
countTreat   <- length(unique(data_long$Sample[data_long$Group == "Treat"]))
myCuteColors <- c("Control" = "#FFC0CB", "Treat" = "#87CEFA")

boxplot_cute <- ggboxplot(
  data_long,
  x = "Immune", 
  y = "Fraction",
  fill = "Group",           
  palette = myCuteColors,  
  xlab = "",
  ylab = "Fraction",
  legend.title = "Group",
  notch = FALSE,
  width = 0.8
) +
  stat_compare_means(
    aes(group = Group),
    label = "p.signif",
    symnum.args = list(
      cutpoints = c(0, 0.001, 0.01, 0.05, 1),
      symbols = c("***", "**", "*", "ns")
    )
  ) +
  theme_classic(base_size = 14) +
  theme(
    legend.position = "top",
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.line = element_line(color = "black", size = 1),
    axis.ticks = element_line(color = "black", size = 1)
  ) +
  labs(
    title = "Immune Cell Comparison",
    subtitle = paste0(" (Control n=", countControl, ", Treat n=", countTreat, ")")
  )

ggsave("immune_diff-points_n.pdf", boxplot_cute, width = 8, height = 6)
cat("Boxplot has been saved as: immune_diff-points_n.pdf\n")

# -------- Export Table 2: Statistical Summary --------
summary_table <- data_long %>%
  filter(!is.na(Group)) %>%
  group_by(Immune, Group) %>%
  summarise(
    MeanFraction = mean(Fraction, na.rm = TRUE),
    MedianFraction = median(Fraction, na.rm = TRUE),
    SD = sd(Fraction, na.rm = TRUE),
    Count = n(),
    .groups = "drop"
  )
write.csv(summary_table, file = "boxplot_summary_table.csv", row.names = FALSE)
cat("Boxplot statistical summary table has been saved as: boxplot_summary_table.csv\n")

# ------------------ Calculate Immune Cell p-values ------------------
pvalue_table <- data_long %>%
  filter(!is.na(Group)) %>%
  group_by(Immune) %>%
  do(tidy(wilcox.test(Fraction ~ Group, data = .))) %>%
  select(Immune, p.value)
write.csv(pvalue_table, file = "immune_pvalues.csv", row.names = FALSE)
cat("P-values for immune cells between the two groups have been saved as: immune_pvalues.csv\n")

# ------------------ Single Immune Cell Boxplot (Style) ------------------
output_folder <- "immune_boxplots_"
if(!dir.exists(output_folder)) {
  dir.create(output_folder)
  cat("Folder created: ", output_folder, "\n")
} else {
  cat("Folder already exists: ", output_folder, "\n")
}

immune_types <- unique(data_long$Immune)
for (immune_cell in immune_types) {
  data_subset <- subset(data_long, Immune == immune_cell & !is.na(Group))
  y_pos <- max(data_subset$Fraction, na.rm = TRUE) * 1.1
  if (y_pos == 0) y_pos <- 0.001
  
  p <- ggplot(data_subset, aes(x = Group, y = Fraction, fill = Group)) +
    geom_boxplot(width = 0.6, outlier.shape = NA, color = "black", alpha = 0.8) +
    geom_jitter(shape = 21, color = "black", alpha = 0.7, width = 0.15, size = 2) +
    scale_fill_npg() +
    stat_compare_means(aes(group = Group), label = "p.format", method = "wilcox.test",
                       label.x = 1.5, label.y = y_pos) +
    theme_classic(base_size = 16) +
    theme(
      plot.title = element_text(face = "bold", size = 20, hjust = 0.5),
      plot.subtitle = element_text(face = "italic", size = 14, hjust = 0.5, color = "gray30"),
      axis.title.x = element_text(face = "bold", size = 16),
      axis.title.y = element_text(face = "bold", size = 16),
      axis.text = element_text(size = 14, color = "black"),
      axis.line = element_line(color = "black"),
      legend.position = "none"
    ) +
    labs(
      title = paste("Immune Cell:", immune_cell),
      subtitle = paste0("Control n=", sum(data_subset$Group == "Control"),
                        ", Treat n=", sum(data_subset$Group == "Treat")),
      x = NULL,
      y = "Fraction"
    )
  
  output_file <- file.path(output_folder, paste0(immune_cell, "_boxplot_.pdf"))
  ggsave(output_file, p, width = 6, height = 8)
  cat("Boxplot has been saved as: ", output_file, "\n")
}

# ------------------ Draw Correlation Heatmap ------------------
mat <- rt[, !(colnames(rt) %in% c("Group", "Sample"))]
pdf("immune_corrplot.pdf", width = 11, height = 11)
corrplot(cor(mat, method = "spearman", use = "pairwise.complete.obs"),
         method = "circle", type = "upper",
         tl.col = "black", tl.srt = 45,
         addCoef.col = "black", number.cex = 0.7)
dev.off()
cat("Correlation heatmap has been saved as: immune_corrplot.pdf\n")

# ------------------ Draw Ridgeline Plot for Two Groups ------------------
p_ridges <- ggplot(data_long, aes(x = Fraction, y = Immune, fill = Group, color = Group)) +
  geom_density_ridges(alpha = 0.5, position = "identity", scale = 0.8, size = 0.8) +
  theme_minimal() +
  labs(
    title = "Ridgeline Plot of Immune Cells (Overlayed)",
    x = "Fraction",
    y = "Immune Cell"
  )
ggsave("immune_ridges_overlay.pdf", p_ridges, width = 10, height = 8)
cat("Overlayed Ridgeline Plot has been saved as: immune_ridges_overlay.pdf\n")


p_box_with_points <- ggplot(data_long, aes(x = Group, y = Fraction, fill = Group)) +
  geom_boxplot(outlier.shape = NA, width = 0.7) +
  geom_jitter(aes(color = Group), 
              position = position_jitter(width = 0.2), 
              size = 2, alpha = 0.7) +
  # Add label.y.npc parameter here, placing p-value label at 80% of the panel y-axis range (can adjust value)
  stat_compare_means(label = "p.format", method = "wilcox.test", 
                     label.y.npc = 0.8) +
  scale_fill_npg() +
  scale_color_npg() +
  theme_classic(base_size = 14) +
  facet_wrap(~ Immune, scales = "free") +
  labs(title = "Boxplot with Sample Distribution Points",
       x = "Group", y = "Fraction")

ggsave("boxplot_with_points.pdf", p_box_with_points, width = 13, height = 15)
cat("Boxplot (with sample distribution points) has been saved as: boxplot_with_points.pdf\n")

# ------------------ Draw Boxplot (with Sample Points) ------------------
boxplot_with_points <- ggboxplot(
  data_long,
  x = "Immune", 
  y = "Fraction",
  fill = "Group",           
  palette = myCuteColors,  
  xlab = "",
  ylab = "Fraction",
  legend.title = "Group",
  notch = FALSE,
  width = 0.8
) +
  stat_compare_means(
    aes(group = Group),
    label = "p.signif",
    symnum.args = list(
      cutpoints = c(0, 0.001, 0.01, 0.05, 1),
      symbols = c("***", "**", "*", "ns")
    )
  ) +
  geom_jitter(shape = 21, color = "black", alpha = 0.7, width = 0.15, size = 2) +  # Add sample points
  theme_classic(base_size = 14) +
  theme(
    legend.position = "top",
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.line = element_line(color = "black", size = 1),
    axis.ticks = element_line(color = "black", size = 1)
  ) +
  labs(
    title = "Immune Cell Comparison",
    subtitle = paste0(" (Control n=", countControl, ", Treat n=", countTreat, ")")
  )

ggsave("immune_diff-points_n_with_samples.pdf", boxplot_with_points, width = 8, height = 6)
cat("Boxplot with sample points has been saved as: immune_diff-points_n_with_samples.pdf\n")


# First recreate the heatmap_data object
cat("=== Recreating Heatmap Data ===\n")

# Prepare heatmap data: remove Group and Sample columns, keep only immune cell data
heatmap_data <- rt[, !(colnames(rt) %in% c("Group", "Sample"))]

# Create sample group annotation
sample_annotation <- data.frame(
  Group = rt$Group,
  row.names = rownames(rt)
)

# Set colors
ann_colors <- list(
  Group = c("Control" = "#FFC0CB", "Treat" = "#87CEFA")
)

cat("Heatmap data has been recreated\n")
cat("Data dimensions: ", dim(heatmap_data), "\n")

# Fix boxplot color issue
cat("\n=== Fixing Boxplot Colors ===\n")

# Redefine colors to match the data
myCuteColors_fixed <- c("Control" = "#FFC0CB", "Treat" = "#87CEFA")

# Check groups in data
unique_groups <- unique(data_long$Group[!is.na(data_long$Group)])
cat("Groups in data: ", unique_groups, "\n")

# Redraw boxplot (fixed version)
boxplot_with_points_fixed <- ggboxplot(
  data_long,
  x = "Immune", 
  y = "Fraction",
  fill = "Group",           
  palette = myCuteColors_fixed,  # Use fixed colors
  xlab = "",
  ylab = "Fraction",
  legend.title = "Group",
  notch = FALSE,
  width = 0.8
) +
  stat_compare_means(
    aes(group = Group),
    label = "p.signif",
    symnum.args = list(
      cutpoints = c(0, 0.001, 0.01, 0.05, 1),
      symbols = c("***", "**", "*", "ns")
    )
  ) +
  geom_jitter(aes(fill = Group), shape = 21, color = "black", alpha = 0.7, width = 0.15, size = 2) +  # Fix sample point colors
  theme_classic(base_size = 14) +
  theme(
    legend.position = "top",
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.line = element_line(color = "black", size = 1),
    axis.ticks = element_line(color = "black", size = 1)
  ) +
  labs(
    title = "Immune Cell Comparison (Fixed)",
    subtitle = paste0(" (Control n=", countControl, ", Treat n=", countTreat, ")")
  )

ggsave("immune_diff-points_n_with_samples_fixed.pdf", boxplot_with_points_fixed, width = 8, height = 6)
cat("Fixed boxplot with sample points has been saved as: immune_diff-points_n_with_samples_fixed.pdf\n")

# Now perform depth data diagnostics
cat("\n=== Depth Data Diagnostics ===\n")

# 1. Check detailed data information
cat("Data dimensions: ", dim(heatmap_data), "\n")
cat("Data type: ", class(heatmap_data), "\n")
cat("Column names: ", colnames(heatmap_data), "\n")

# 2. Check for outliers
cat("\n=== Outlier Check ===\n")
cat("NA count: ", sum(is.na(heatmap_data)), "\n")
cat("Inf count: ", sum(is.infinite(as.matrix(heatmap_data))), "\n")
cat("NaN count: ", sum(is.nan(as.matrix(heatmap_data))), "\n")

# 3. Check data distribution for each column
cat("\n=== Data Distribution Check ===\n")
for(i in 1:min(5, ncol(heatmap_data))) {  # Only check the first 5 columns to avoid too much output
  col_name <- colnames(heatmap_data)[i]
  col_data <- heatmap_data[, i]
  cat("Column", col_name, "：")
  cat("Range [", min(col_data, na.rm = TRUE), ",", max(col_data, na.rm = TRUE), "]")
  if(sd(col_data, na.rm = TRUE) > 0) {
    cat("，Coefficient of Variation: ", round(sd(col_data, na.rm = TRUE)/mean(col_data, na.rm = TRUE), 4))
  } else {
    cat("，Coefficient of Variation: 0 (zero variance)")
  }
  cat("\n")
}

# 4. Thorough data cleaning
cat("\n=== Data Cleaning ===\n")

# Create a fully cleaned dataset
heatmap_data_clean <- heatmap_data

# Replace all outliers
heatmap_data_clean[is.na(heatmap_data_clean)] <- 0
heatmap_data_clean[is.infinite(as.matrix(heatmap_data_clean))] <- 0
heatmap_data_clean[is.nan(as.matrix(heatmap_data_clean))] <- 0

# Ensure all values are numeric
heatmap_data_clean <- as.data.frame(lapply(heatmap_data_clean, as.numeric))
rownames(heatmap_data_clean) <- rownames(heatmap_data)

# 5. Check for zero variance columns (which may cause clustering issues)
zero_var_cols <- apply(heatmap_data_clean, 2, function(x) var(x, na.rm = TRUE) == 0)
if(any(zero_var_cols)) {
  cat("Found zero variance columns: ", colnames(heatmap_data_clean)[zero_var_cols], "\n")
  # Add tiny random noise to zero variance columns
  for(col in which(zero_var_cols)) {
    heatmap_data_clean[, col] <- heatmap_data_clean[, col] + rnorm(nrow(heatmap_data_clean), 0, 1e-10)
  }
  cat("Added noise to zero variance columns\n")
} else {
  cat("No zero variance columns found\n")
}

# 6. Final verification
cat("Cleaned data dimensions: ", dim(heatmap_data_clean), "\n")
cat("Cleaned NA count: ", sum(is.na(heatmap_data_clean)), "\n")
cat("Cleaned Inf count: ", sum(is.infinite(as.matrix(heatmap_data_clean))), "\n")

# 7. Update sample annotations
sample_annotation_clean <- sample_annotation[rownames(heatmap_data_clean), , drop = FALSE]

# 8. Draw heatmap
cat("\n=== Drawing Heatmap ===\n")
# Method 1: Basic heatmap (no clustering)
pdf("immune_heatmap_basic_fixed.pdf", width = 12, height = 8)
tryCatch({
  pheatmap(t(heatmap_data_clean),
           annotation_col = sample_annotation_clean,
           annotation_colors = ann_colors,
           cluster_rows = FALSE,
           cluster_cols = FALSE,
           scale = "none",  # No standardization
           color = colorRampPalette(c("#10E3E5", "white", "#FFE7D3"))(100),
           main = "Immune Cell Infiltration Heatmap (No Clustering)",
           fontsize = 10,
           fontsize_row = 8,
           fontsize_col = 6,
           show_colnames = FALSE)  # Hide column names (sample names)
  cat("Basic heatmap (no clustering) drawn successfully\n")
}, error = function(e) {
  cat("Basic heatmap drawing failed: ", e$message, "\n")
})
dev.off()

# Method 2: Attempt clustering version
pdf("immune_heatmap_clustered_fixed.pdf", width = 12, height = 8)
tryCatch({
  pheatmap(t(heatmap_data_clean),
           annotation_col = sample_annotation_clean,
           annotation_colors = ann_colors,
           cluster_rows = TRUE,
           cluster_cols = TRUE,
           scale = "row",
           color = colorRampPalette(c("#10E3E5", "white", "#FFE7D3"))(100),
           main = "Immune Cell Infiltration Heatmap (Clustered)",
           fontsize = 10,
           fontsize_row = 8,
           fontsize_col = 6,
           clustering_distance_rows = "euclidean",
           clustering_distance_cols = "euclidean",
           clustering_method = "complete",
           show_colnames = FALSE)  # Hide column names (sample names)
  cat("Clustered heatmap drawn successfully\n")
}, error = function(e) {
  cat("Clustered heatmap drawing failed: ", e$message, "\n")
})
dev.off()

# Export cleaned data
write.csv(heatmap_data_clean, "heatmap_data_final_clean.csv", row.names = TRUE)
write.csv(heatmap_long_clean, "heatmap_long_final_clean.csv", row.names = FALSE)


# ggcorrplot function
create_ggcorrplot_fixed <- function(data, output_name = "ggcorr_plot_") {
  # Calculate correlation matrix
  cor_matrix <- cor(data, method = "spearman", use = "pairwise.complete.obs")
  
  # Retain only color scheme 2: Nature style
  p2 <- ggcorrplot(cor_matrix, 
                   method = "square",
                   type = "full",
                   hc.order = TRUE,  
                   outline.color = "white",
                   lab = TRUE,
                   lab_size = 3,
                   colors = c("#4575b4", "white", "#d73027"),
                   title = "Immune Cell Correlation Matrix (Nature Style)") +
    theme_minimal() +
    theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
          axis.text = element_text(size = 10),
          legend.title = element_text(size = 12))
  
  ggsave(paste0(output_name, "_nature.pdf"), p2, width = 10, height = 8)
  
  # Color scheme 4: High-impact journal style
  p4 <- ggcorrplot(cor_matrix, 
                   method = "circle",
                   type = "upper",
                   hc.order = TRUE,
                   outline.color = "grey90",
                   lab = TRUE,
                   lab_size = 2.5,
                   colors = c("#2166AC", "white", "#B2182B"),
                   title = "Immune Cell Correlation Matrix ( High-Impact)") +
    theme_classic() +
    theme(plot.title = element_text(hjust = 0.5, size = 18, face = "bold"),
          axis.text = element_text(size = 12, color = "black"),
          axis.text.x = element_text(angle = 45, hjust = 1),
          legend.title = element_text(size = 12, face = "bold"),
          legend.text = element_text(size = 10),
          panel.grid = element_blank(),
          axis.line = element_line(color = "black"))
  
  ggsave(paste0(output_name, "__high_impact.pdf"), p4, width = 12, height = 10)
}

# Create an extra gorgeous version
create_gorgeous_corrplot <- function(data, output_name = "gorgeous_corr_") {
  # Calculate correlation matrix
  cor_matrix <- cor(data, method = "spearman", use = "pairwise.complete.obs")
  
  # Gorgeous color scheme 1: Rainbow style
  pdf(paste0(output_name, "_rainbow.pdf"), width = 12, height = 12)
  corrplot(cor_matrix, 
           method = "circle", 
           type = "upper",
           order = "hclust",
           tl.col = "black", 
           tl.srt = 45,
           tl.cex = 0.9,
           addCoef.col = "black", 
           number.cex = 0.6,
           col = rainbow(100),
           title = "Immune Cell Correlation Matrix (Rainbow Style)",
           mar = c(0,0,2,0))
  dev.off()
  
  # Gorgeous color scheme 2: Heatmap style
  pdf(paste0(output_name, "_heat.pdf"), width = 12, height = 12)
  corrplot(cor_matrix, 
           method = "color", 
           type = "full",
           order = "hclust",
           tl.col = "black", 
           tl.srt = 45,
           tl.cex = 0.9,
           addCoef.col = "white", 
           number.cex = 0.6,
           col = colorRampPalette(c("#000080", "#0000FF", "#00FFFF", 
                                    "#FFFF00", "#FF8000", "#FF0000"))(100),
           title = "Immune Cell Correlation Matrix (Heat Style)",
           mar = c(0,0,2,0))
  dev.off()
  
  # Gorgeous color scheme 3: Gem style
  pdf(paste0(output_name, "_gem.pdf"), width = 12, height = 12)
  corrplot(cor_matrix, 
           method = "pie", 
           type = "upper",
           order = "hclust",
           tl.col = "black", 
           tl.srt = 45,
           tl.cex = 0.9,
           col = colorRampPalette(c("#9400D3", "#0000FF", "#00FF00", 
                                    "#FFFF00", "#FF7F00", "#FF0000"))(100),
           title = "Immune Cell Correlation Matrix (Gem Style)",
           mar = c(0,0,2,0))
  dev.off()
}

# Run the functions
if(exists("heatmap_data_clean")) {
  create_sci_corrplot(heatmap_data_clean)
  create_ggcorrplot_fixed(heatmap_data_clean)  # Use the fixed version (removed unnecessary plots)
  create_network_corrplot(heatmap_data_clean)
  create_gorgeous_corrplot(heatmap_data_clean)  # New addition for the gorgeous version
  
  cat("All high-quality correlation charts have been generated!\n")
  cat("Files include:\n")
  cat("- correlation_plot__classic.pdf\n")
  cat("- correlation_plot__nature.pdf\n")
  cat("- correlation_plot__modern.pdf\n")
  cat("- ggcorr_plot__nature.pdf\n")
  cat("- ggcorr_plot___high_impact.pdf\n")
  cat("- network_corr_.pdf\n")
  cat("- gorgeous_corr__rainbow.pdf\n")
  cat("- gorgeous_corr__heat.pdf\n")
  cat("- gorgeous_corr__gem.pdf\n")
} else {
  cat("Please ensure the data heatmap_data_clean exists\n")
}
