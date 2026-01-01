# Load necessary packages
library(ggplot2)
library(ggpubr)
library(dplyr)
library(RColorBrewer)
library(viridis)
library(scales)

# Set working directory
setwd("E:\\BaiduNetdiskDownload\\207.Single Gene Expression in Pan-Cancer Analysis\\Plotting")

# Read data
data <- read.table("singleGeneExp.txt", sep="\t", header=T, check.names=F)
gene <- colnames(data)[2]
colnames(data)[2] <- "expression"

# Data preprocessing - Log transformation for better distribution
data$log2_expression <- log2(data$expression + 1)

# Check if there are normal and tumor samples for comparison
has_normal <- any(data$Type == "Normal")
has_tumor <- any(data$Type == "Tumor")

# Create p-value calculation function
calculate_pvalues <- function(data) {
  if(has_normal && has_tumor) {
    # Normal vs Tumor comparison
    cancer_types <- unique(data$CancerType)
    results <- data.frame()
    
    for(cancer in cancer_types) {
      # Extract data for the current cancer type
      cancer_data <- data[data$CancerType == cancer, ]
      
      # Check if both Normal and Tumor samples are present
      normal_data <- cancer_data[cancer_data$Type == "Normal", "log2_expression"]
      tumor_data <- cancer_data[cancer_data$Type == "Tumor", "log2_expression"]
      
      if(length(normal_data) > 0 && length(tumor_data) > 0) {
        # Perform Wilcoxon test
        test_result <- wilcox.test(normal_data, tumor_data)
        
        # Calculate statistics
        normal_median <- median(normal_data, na.rm = TRUE)
        tumor_median <- median(tumor_data, na.rm = TRUE)
        normal_mean <- mean(normal_data, na.rm = TRUE)
        tumor_mean <- mean(tumor_data, na.rm = TRUE)
        fold_change <- tumor_median / normal_median
        log2_fold_change <- log2(fold_change)
        
        # Determine significance
        significance <- ifelse(test_result$p.value < 0.001, "***",
                               ifelse(test_result$p.value < 0.01, "**",
                                      ifelse(test_result$p.value < 0.05, "*", "ns")))
        
        # Save the result
        results <- rbind(results, data.frame(
          Cancer_Type = cancer,
          Normal_Count = length(normal_data),
          Tumor_Count = length(tumor_data),
          Normal_Median = round(normal_median, 4),
          Tumor_Median = round(tumor_median, 4),
          Normal_Mean = round(normal_mean, 4),
          Tumor_Mean = round(tumor_mean, 4),
          Fold_Change = round(fold_change, 4),
          Log2_Fold_Change = round(log2_fold_change, 4),
          P_Value = format(test_result$p.value, scientific = TRUE, digits = 4),
          P_Value_Numeric = test_result$p.value,
          Significance = significance,
          Test_Method = "Wilcoxon"
        ))
      }
    }
    
    # Perform multiple testing correction
    if(nrow(results) > 1) {
      results$P_Adjusted_BH <- p.adjust(results$P_Value_Numeric, method = "BH")
      results$P_Adjusted_Bonferroni <- p.adjust(results$P_Value_Numeric, method = "bonferroni")
      results$Adj_Significance_BH <- ifelse(results$P_Adjusted_BH < 0.001, "***",
                                            ifelse(results$P_Adjusted_BH < 0.01, "**",
                                                   ifelse(results$P_Adjusted_BH < 0.05, "*", "ns")))
    }
    
  } else {
    # Only tumor samples - perform comparison between cancer types
    cancer_types <- unique(data$CancerType)
    n_types <- length(cancer_types)
    
    if(n_types > 2) {
      # Kruskal-Wallis test (non-parametric test for multiple group comparisons)
      kw_test <- kruskal.test(log2_expression ~ CancerType, data = data)
      
      # Pairwise comparisons
      pairwise_results <- data.frame()
      
      for(i in 1:(n_types-1)) {
        for(j in (i+1):n_types) {
          type1 <- cancer_types[i]
          type2 <- cancer_types[j]
          
          data1 <- data[data$CancerType == type1, "log2_expression"]
          data2 <- data[data$CancerType == type2, "log2_expression"]
          
          if(length(data1) > 0 && length(data2) > 0) {
            test_result <- wilcox.test(data1, data2)
            
            median1 <- median(data1, na.rm = TRUE)
            median2 <- median(data2, na.rm = TRUE)
            
            significance <- ifelse(test_result$p.value < 0.001, "***",
                                   ifelse(test_result$p.value < 0.01, "**",
                                          ifelse(test_result$p.value < 0.05, "*", "ns")))
            
            pairwise_results <- rbind(pairwise_results, data.frame(
              Comparison = paste(type1, "vs", type2),
              Type1 = type1,
              Type2 = type2,
              Type1_Count = length(data1),
              Type2_Count = length(data2),
              Type1_Median = round(median1, 4),
              Type2_Median = round(median2, 4),
              P_Value = format(test_result$p.value, scientific = TRUE, digits = 4),
              P_Value_Numeric = test_result$p.value,
              Significance = significance
            ))
          }
        }
      }
      
      # Multiple testing correction
      if(nrow(pairwise_results) > 1) {
        pairwise_results$P_Adjusted_BH <- p.adjust(pairwise_results$P_Value_Numeric, method = "BH")
        pairwise_results$Adj_Significance_BH <- ifelse(pairwise_results$P_Adjusted_BH < 0.001, "***",
                                                       ifelse(pairwise_results$P_Adjusted_BH < 0.01, "**",
                                                              ifelse(pairwise_results$P_Adjusted_BH < 0.05, "*", "ns")))
      }
      
      # Overall test result
      overall_result <- data.frame(
        Test = "Kruskal-Wallis",
        Groups = n_types,
        Chi_Square = round(kw_test$statistic, 4),
        DF = kw_test$parameter,
        P_Value = format(kw_test$p.value, scientific = TRUE, digits = 4),
        Significance = ifelse(kw_test$p.value < 0.001, "***",
                              ifelse(kw_test$p.value < 0.01, "**",
                                     ifelse(kw_test$p.value < 0.05, "*", "ns")))
      )
      
      results <- list(
        overall_test = overall_result,
        pairwise_comparisons = pairwise_results
      )
    }
  }
  
  return(results)
}

# Calculate p-values
pvalue_results <- calculate_pvalues(data)

# Output results
cat("=== Statistical Test Results ===\n")
cat("Gene:", gene, "\n\n")

if(has_normal && has_tumor) {
  cat("Normal vs Tumor Comparison Results:\n")
  print(pvalue_results)
  
  # Save as CSV file
  write.csv(pvalue_results, "pvalue_table_normal_vs_tumor.csv", row.names = FALSE)
  
  # Create a formatted table for display - corrected error
  formatted_table <- pvalue_results %>%
    arrange(P_Value_Numeric) %>%  # Sort by p-value
    select(Cancer_Type, Normal_Count, Tumor_Count, 
           Normal_Median, Tumor_Median, Log2_Fold_Change,
           P_Value, Significance)  # Select columns to display
  
  cat("\nSimplified p-value table (sorted by p-value ascending):\n")
  print(formatted_table)
  
  # Create significance summary table
  significance_summary <- pvalue_results %>%
    count(Significance) %>%
    arrange(desc(n))
  
  cat("\nSignificance Summary:\n")
  print(significance_summary)
  
  # Create upregulated and downregulated gene summary
  regulation_summary <- pvalue_results %>%
    mutate(Regulation = ifelse(Log2_Fold_Change > 0, "Up-regulated", "Down-regulated")) %>%
    filter(Significance != "ns") %>%
    count(Regulation, Significance)
  
  cat("\nExpression Change Summary (only significant differences):\n")
  print(regulation_summary)
  
} else {
  cat("Overall Test Results:\n")
  print(pvalue_results$overall_test)
  
  cat("\nPairwise Comparison Results:\n")
  print(pvalue_results$pairwise_comparisons)
  
  # Save results
  write.csv(pvalue_results$overall_test, "overall_test_results.csv", row.names = FALSE)
  write.csv(pvalue_results$pairwise_comparisons, "pairwise_comparison_results.csv", row.names = FALSE)
  
  # Create significance summary
  if(!is.null(pvalue_results$pairwise_comparisons)) {
    significance_summary <- pvalue_results$pairwise_comparisons %>%
      count(Significance) %>%
      arrange(desc(n))
    
    cat("\nSignificance Summary:\n")
    print(significance_summary)
  }
}

# Original plotting code
sci_colors <- list(
  # Classic contrast colors - suitable for Normal vs Tumor
  classic = c("Normal" = "#2E86AB", "Tumor" = "#F24236"),
  
  # Elegant gradient colors
  gradient = c("Normal" = "#264653", "Tumor" = "#E76F51"),
  
  # Nature style
  nature = c("Normal" = "#1f77b4", "Tumor" = "#ff7f0e"),
  
  # Commonly used in scientific journals
  science = c("Normal" = "#0C4B99", "Tumor" = "#D32F2F")
)

# Select color scheme
color_palette <- sci_colors$gradient

if(has_normal && has_tumor) {
  # When there is a control group - use boxplot + violin plot combination
  
  # Create SCI-style plot
  p <- ggplot(data, aes(x = CancerType, y = log2_expression, fill = Type)) +
    
    # Add violin plot as background
    geom_violin(alpha = 0.6, 
                position = position_dodge(width = 0.8),
                trim = FALSE,
                kernel = "gaussian",
                adjust = 1.1) +
    
    # Add boxplot
    geom_boxplot(position = position_dodge(width = 0.8),
                 width = 0.25,
                 alpha = 0.9,
                 outlier.shape = 21,
                 outlier.fill = "white",
                 outlier.color = "black",
                 outlier.size = 1.2,
                 outlier.stroke = 0.8) +
    
    # Use selected colors
    scale_fill_manual(values = color_palette,
                      name = "Sample Type") +
    
    # Set axes
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.1)),
                       breaks = pretty_breaks(n = 6)) +
    
    # Labels
    labs(title = bquote(bold(.(gene)~"Expression Profile Across Cancer Types")),
         subtitle = "Comparative analysis between normal and tumor tissues",
         x = "Cancer Type",
         y = bquote(bold("Log"[2]*"(Expression + 1)")),
         caption = "Statistical significance: *** P < 0.001, ** P < 0.01, * P < 0.05") +
    
    # Theme settings
    theme_minimal(base_size = 12, base_family = "") +
    theme(
      # Title settings
      plot.title = element_text(size = 16, face = "bold", 
                                hjust = 0.5, color = "black",
                                margin = margin(b = 5)),
      plot.subtitle = element_text(size = 12, color = "grey30",
                                   hjust = 0.5, face = "italic",
                                   margin = margin(b = 20)),
      plot.caption = element_text(size = 9, color = "grey50",
                                  hjust = 1, margin = margin(t = 10)),
      
      # Axis settings
      axis.title.x = element_text(size = 14, face = "bold", color = "black",
                                  margin = margin(t = 15)),
      axis.title.y = element_text(size = 14, face = "bold", color = "black",
                                  margin = margin(r = 15)),
      axis.text.x = element_text(size = 11, angle = 45, hjust = 1, 
                                 color = "black", face = "bold"),
      axis.text.y = element_text(size = 11, color = "black"),
      
      # Legend settings
      legend.position = "top",
      legend.title = element_text(size = 12, face = "bold"),
      legend.text = element_text(size = 11),
      legend.key.size = unit(1, "cm"),
      legend.margin = margin(b = 20),
      
      # Grid line settings
      panel.grid.major.y = element_line(color = "grey90", linewidth = 0.5, linetype = "solid"),
      panel.grid.minor.y = element_line(color = "grey95", linewidth = 0.3, linetype = "dashed"),
      panel.grid.major.x = element_blank(),
      panel.grid.minor.x = element_blank(),
      
      # Background settings
      panel.background = element_rect(fill = "white", color = NA),
      plot.background = element_rect(fill = "white", color = NA),
      
      # Margins
      plot.margin = margin(30, 30, 30, 30),
      
      # Axis lines
      axis.line = element_line(color = "black", linewidth = 0.5),
      axis.ticks = element_line(color = "black", linewidth = 0.5),
      axis.ticks.length = unit(0.2, "cm")
    )
  
  # Add statistical significance test
  p <- p + stat_compare_means(aes(group = Type),
                              method = "wilcox.test",
                              label = "p.signif",
                              hide.ns = FALSE,
                              size = 4,
                              tip.length = 0.02,
                              step.increase = 0.05,
                              vjust = 0.5)
  
} else {
  # Only tumor samples - create a colorful rainbow plot
  
  # Create gradient colors for each cancer type
  n_types <- length(unique(data$CancerType))
  rainbow_colors <- rainbow(n_types, s = 0.8, v = 0.9, start = 0, end = 0.85)
  names(rainbow_colors) <- unique(data$CancerType)
  
  p <- ggplot(data, aes(x = CancerType, y = log2_expression, fill = CancerType)) +
    
    # Violin plot
    geom_violin(alpha = 0.8,
                trim = FALSE,
                kernel = "gaussian",
                adjust = 1.2) +
    
    # Boxplot
    geom_boxplot(width = 0.2,
                 alpha = 0.9,
                 outlier.shape = 21,
                 outlier.fill = "white",
                 outlier.color = "black",
                 outlier.size = 1.5) +
    
    # Use rainbow gradient colors
    scale_fill_manual(values = rainbow_colors) +
    
    # Set axes
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.1)),
                       breaks = pretty_breaks(n = 6)) +
    
    # Labels
    labs(title = bquote(bold(.(gene)~"Expression in Tumor Samples")),
         subtitle = "Distribution across multiple cancer types",
         x = "Cancer Type",
         y = bquote(bold("Log"[2]*"(Expression + 1)"))) +
    
    # Theme settings
    theme_minimal(base_size = 12, base_family = "") +
    theme(
      plot.title = element_text(size = 16, face = "bold", hjust = 0.5, color = "black"),
      plot.subtitle = element_text(size = 12, color = "grey30", hjust = 0.5, face = "italic"),
      axis.title = element_text(size = 14, face = "bold", color = "black"),
      axis.text.x = element_text(size = 11, angle = 45, hjust = 1, color = "black", face = "bold"),
      axis.text.y = element_text(size = 11, color = "black"),
      legend.position = "none",
      panel.grid.major.y = element_line(color = "grey90", linewidth = 0.5),
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      panel.background = element_rect(fill = "white"),
      plot.background = element_rect(fill = "white"),
      axis.line = element_line(color = "black", linewidth = 0.5),
      axis.ticks = element_line(color = "black", linewidth = 0.5),
      plot.margin = margin(30, 30, 30, 30)
    )
}

# Save as PDF
pdf(file = "SCI_style_expression_plot.pdf", width = 16, height = 8, 
    bg = "white", colormodel = "cmyk")
print(p)
dev.off()
