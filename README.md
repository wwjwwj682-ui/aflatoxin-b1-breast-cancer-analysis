Overview

This repository contains the scripts used for analyzing gene expression data and immune cell infiltration in breast cancer. The analysis employs a variety of bioinformatics techniques, including differential gene expression analysis, WGCNA (Weighted Gene Co-expression Network Analysis), KEGG enrichment analysis, and machine learning approaches to identify key diagnostic genes.

The scripts are organized into different sections based on their purpose, including data preprocessing, statistical analysis, visualization, and machine learning model construction.

Table of Contents

Data Preprocessing

Data loading

Quality control

Data transformation (Log normalization)

Differential Expression Analysis

Identification of differentially expressed genes

Gene set intersection for compound-disease-related genes

WGCNA (Weighted Gene Co-expression Network Analysis)

Construction of co-expression networks

Identification of modules

Module-trait relationships

Immune Infiltration Analysis

Visualization of immune cell infiltration with box plots and lollipop plots

Correlation between TFs and feature gene expression

Enrichment and Pathway Analysis

KEGG pathway enrichment analysis

Machine Learning Analysis

Model training and evaluation (Random Forest, SVM, XGBoost)

SHAP analysis for feature importance

Model performance evaluation

Visualization

Heatmaps, UMAP, PCA, and other visualizations

Single-cell and spatial transcriptomic visualizations

Required R Packages

The following R packages are used in the analysis:

ggplot2 for plotting

limma for differential analysis

Seurat for single-cell RNA-seq analysis

WGCNA for network construction

randomForest, xgboost, SVM, caret for machine learning

pheatmap, RColorBrewer, ggpubr for data visualization

shap for SHAP analysis

corrplot for correlation plots

Make sure to install the required packages by running:

install.packages(c("ggplot2", "limma", "randomForest", "xgboost", "Seurat", "WGCNA"))

Data Files

singleGeneExp.txt: Gene expression data for a single gene across multiple samples.

GSE15852.csv: Gene expression matrix for various samples.

Ensure that the input files are properly formatted before running the analysis.

Analysis Steps
1. Data Preprocessing

The singleGeneExp.txt file is read into R and transformed using log2 normalization. Group information is extracted, and the dataset is filtered for low-variance genes before proceeding with downstream analysis.

2. Differential Expression Analysis

Differential analysis is performed using the limma package to identify significantly differentially expressed genes between control and treatment groups. A Wilcoxon test is applied for statistical significance, and multiple testing correction is performed using the Benjamini-Hochberg method.

3. WGCNA

The WGCNA package is used to identify modules of co-expressed genes. A scale-free topology is computed to determine the appropriate soft-thresholding power for network construction. Modules are correlated with clinical traits, and a module-trait heatmap is generated.

4. Immune Infiltration Analysis

Immune cell infiltration levels are analyzed and visualized using box plots and lollipop plots. Correlation between transcription factors and feature genes is calculated, and a heatmap of these correlations is generated.

5. Pathway Enrichment Analysis

KEGG pathway enrichment analysis is performed to identify biological pathways significantly associated with the genes identified through differential expression.

6. Machine Learning

Various machine learning models (e.g., Random Forest, SVM, XGBoost) are trained to predict treatment outcomes based on gene expression. Model performance is evaluated using ROC curves and AUC scores. SHAP analysis is performed to identify important features (genes) contributing to model predictions.

7. Visualization

Multiple visualization techniques are employed, including:

Heatmaps to visualize gene expression and correlations

UMAP and PCA for dimensionality reduction

SHAP values and importance plots

How to Run

Set Up Environment: Ensure R is installed, and all required packages are loaded.

Input Data: Place the input files (e.g., singleGeneExp.txt, GSE15852.csv) in the working directory.

Run Scripts: Execute the R scripts sequentially based on the analysis steps.

Each script has detailed comments on what the code is doing and how to interpret the results.

Output: Results will be saved in the output directory. Visualizations will be saved as PDF files.

Output Files

Gene Expression Data: barplot_data_long.csv, boxplot_summary_table.csv

Plots: Box plots, UMAP, PCA, heatmaps

Statistical Results: P-values for differential expression analysis, enrichment results

Machine Learning Results: Model ROC curves, AUC scores, SHAP importance plots

Citation

If you use this repository in your work, please cite the relevant papers related to the methods and tools used, such as WGCNA.

This README should help users understand the structure of the analysis and guide them in replicating or building upon the results. Let me know if you need further clarifications or adjustments!
