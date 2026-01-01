# Load necessary libraries
library(ggplot2)
library(GGally)
library(dplyr)
library(RColorBrewer)

# 1. Set working directory
setwd("D:\\BaiduNetdiskDownload\\TF+ImmuneInfiltration\\28.TFs_and_Feature_Gene_Expression_Correlation_Heatmap")

# Read data file
data <- read.csv("geneexp.csv", row.names = 1)

# Transpose data (make samples rows, genes columns)
data_t <- t(data)

# Get the number of variables
nColors <- ncol(data_t)

# Use colorRampPalette to extend the RColorBrewer Set3 palette with enough colors
myColors <- colorRampPalette(brewer.pal(12, "Set3"))(nColors)

# Create PDF output
pdf("Gene_Correlation_Matrix_Enhanced.pdf", width = 14, height = 12)

# Custom correlation coefficient display function
my_cor <- function(data, mapping, ...) {
  x <- eval_data_col(data, mapping$x)
  y <- eval_data_col(data, mapping$y)
  
  ct <- cor.test(x, y)
  sig <- symnum(ct$p.value, corr = FALSE, na = FALSE, 
                cutpoints = c(0, 0.001, 0.01, 0.05, 0.1, 1),
                symbols = c("***", "**", "*", ".", " "))
  
  r <- unname(ct$estimate)
  rt <- format(r, digits = 2)[1]
  
  # Set color based on correlation strength
  cor_color <- ifelse(abs(r) > 0.7, "#E74C3C", 
                      ifelse(abs(r) > 0.5, "#F39C12", 
                             ifelse(abs(r) > 0.3, "#3498DB", "#95A5A6")))
  
  ggally_text(label = paste0(rt, "\n", sig), 
              mapping = aes(), 
              color = cor_color, 
              size = 8, 
              fontface = "bold") +
    theme_void() +
    theme(panel.background = element_rect(fill = "white", color = "grey90", linewidth = 0.5))
}

# Scatter plot function with dynamic colors
my_scatter <- function(data, mapping, ...) {
  # Get column name from mapping
  x_var <- as.character(mapping$x)[2]
  
  # Choose color based on x-variable
  col_names <- names(data)
  if(x_var %in% col_names) {
    col_index <- which(col_names == x_var)
  } else {
    col_index <- 1
  }
  
  # Use the extended color palette
  point_color <- myColors[col_index]
  
  ggplot(data = data, mapping = mapping) +
    geom_point(alpha = 0.7, size = 1.5, color = point_color) +
    geom_smooth(method = "lm", se = TRUE, color = "#E74C3C", 
                fill = "#E74C3C", alpha = 0.2, linewidth = 1.2) +
    theme_minimal() +
    theme(
      panel.background = element_rect(fill = "white", color = "grey90", linewidth = 0.5),
      panel.grid.major = element_line(color = "grey95", linewidth = 0.3),
      panel.grid.minor = element_line(color = "grey98", linewidth = 0.2),
      axis.text = element_text(size = 8, color = "grey40"),
      axis.title = element_text(size = 9, color = "grey30")
    )
}

# Density plot function with dynamic colors
my_density <- function(data, mapping, ...) {
  # Get column name from mapping
  x_var <- as.character(mapping$x)[2]
  
  # Choose color based on variable
  col_names <- names(data)
  if(x_var %in% col_names) {
    col_index <- which(col_names == x_var)
  } else {
    col_index <- 1
  }
  
  # Use the extended color palette
  fill_color <- myColors[col_index]
  
  ggplot(data = data, mapping = mapping) +
    geom_histogram(aes(y = after_stat(density)), 
                   bins = 20, 
                   fill = fill_color, 
                   color = "white", 
                   alpha = 0.8) +
    geom_density(color = "#2C3E50", linewidth = 1.2, alpha = 0.8) +
    theme_minimal() +
    theme(
      panel.background = element_rect(fill = "white", color = "grey90", linewidth = 0.5),
      panel.grid.major = element_line(color = "grey95", linewidth = 0.3),
      panel.grid.minor = element_line(color = "grey98", linewidth = 0.2),
      axis.text = element_text(size = 8, color = "grey40"),
      axis.title = element_text(size = 9, color = "grey30")
    )
}

# Create enhanced correlation matrix plot
p1 <- ggpairs(data_t,
              upper = list(continuous = my_cor),
              lower = list(continuous = my_scatter),
              diag = list(continuous = my_density),
              title = "Gene Expression Correlation Matrix",
              columnLabels = colnames(data_t)) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 18, face = "bold", 
                              color = "#2C3E50", margin = margin(b = 20)),
    strip.text = element_text(size = 16, face = "bold", color = "#34495E"),
    strip.background = element_rect(fill = "grey95", color = "grey90"),
    panel.spacing = unit(0.3, "cm"),
    plot.background = element_rect(fill = "white", color = NA),
    plot.margin = margin(20, 20, 20, 20)
  )

print(p1)

# Close PDF device
dev.off()

# Print basic information
cat("Data dimensions:", dim(data), "\n")
cat("Transposed data dimensions:", dim(data_t), "\n")
cat("Number of colors used:", nColors, "\n")
cat("Enhanced correlation matrix plot saved to Gene_Correlation_Matrix_Enhanced.pdf\n")

# Optional: Display the color palette used
cat("Color palette used:\n")
print(myColors)
