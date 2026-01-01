# ==== Gene Analysis Pipeline Integrated Complete R Script ====

# Step 0: Set up the main analysis directory
working_directory <- "D:\\BaiduNetdiskDownload\\网毒+机器学习+分子对接\\资料\\33.诊断模型基因的ROC曲线"
if (!dir.exists(working_directory)) {
  stop(paste("The specified working directory does not exist: ", working_directory))
}
setwd(working_directory)


library(rms)
library(regplot)
library(rmda)
library(pROC)
library(tools)
library(ggplot2)


# Step 1: Progress bar and analysis steps
cat("==== Gene Analysis Pipeline started ====\n")
steps <- c(
  "Create output directory", "Read expression data", "Read important genes table", "Filter genes",
  "Sample structuring", "Feature preparation", "Modeling/nomogram", "Calibration curve", "Decision curve"
)
pb <- txtProgressBar(min=0, max=length(steps), width=40, style=3)

# Step 2: Create output folder
result_dir <- "Analysis_Result"
if (!dir.exists(result_dir)) dir.create(result_dir)
setwd(result_dir)
setTxtProgressBar(pb, 1)

# Step 3: Read data
input_expr <- file.path("..", "geneexp.csv")
gene_file  <- file.path("..", "gene.csv")
if (!file.exists(input_expr)) stop(sprintf("File not found: %s", input_expr))
if (!file.exists(gene_file)) stop(sprintf("File not found: %s", gene_file))
dat_expr <- tryCatch(
  read.table(input_expr, sep = ",", header = TRUE, row.names = 1, check.names = FALSE), 
  error = function(e) stop("Failed to read expression file")
)
setTxtProgressBar(pb, 2)
gene_tbl <- tryCatch(
  read.table(gene_file, sep = ",", header = TRUE, check.names = FALSE),
  error = function(e) stop("Failed to read gene list file")
)
if (ncol(gene_tbl) < 1) stop("Gene file has no valid columns")
feature_genes <- as.character(gene_tbl[, 1])
if (length(feature_genes) < 2) stop("Too few feature genes")
setTxtProgressBar(pb, 3)

# Step 4: Filter expression matrix
dat_expr <- dat_expr[gsub("-", "_", rownames(dat_expr)), , drop=FALSE] # Standardize the format
found_genes <- feature_genes %in% rownames(dat_expr)
if (sum(found_genes) == 0) stop("Genes in IntersectionGenes.csv cannot be found in the expression data")
if (any(!found_genes)) warning(paste0("The following genes are not in the expression matrix: ", paste(feature_genes[!found_genes], collapse=",")))
dat_expr_filt <- dat_expr[feature_genes[found_genes], , drop=FALSE]
setTxtProgressBar(pb, 4)

# Step 5: Transpose and assign group variables
df_expr <- as.data.frame(t(dat_expr_filt))
sample_names <- rownames(df_expr)
groups <- gsub("(.*)_([A-Za-z0-9]+)$", "\\2", sample_names)
df_expr$GroupType <- groups
if (length(unique(groups)) < 2) warning("Not enough groups, analysis may be problematic")
setTxtProgressBar(pb, 5)

# Step 6: Prepare modeling environment
ddinfo <- datadist(df_expr)
options(datadist="ddinfo")
setTxtProgressBar(pb, 6)

# Step 7: Assemble regression formula
model_vars <- setdiff(colnames(df_expr), "GroupType")
reg_formula <- as.formula(paste("GroupType ~", paste(model_vars, collapse=" + ")))
setTxtProgressBar(pb, 7)

# Step 8: Model fitting and nomogram plotting
lrm_fit <- lrm(reg_formula, data=df_expr, x=TRUE, y=TRUE)
nomo_obj <- nomogram(
  lrm_fit, fun = plogis,
  fun.at = c(0.001,0.1,0.3,0.5,0.7,0.9,0.99), lp=FALSE, funlabel="Disease Risk"
)
pdf("Nomogram_Plot.pdf", width=11, height=6)
plot(nomo_obj)
dev.off()
cat(">> Nomogram plot saved to: Nomogram_Plot.pdf\n")
setTxtProgressBar(pb, 8)

# Step 9: Calibration curve
calibrate_obj <- calibrate(lrm_fit, method="boot", B=1000)
pdf("Calibration_Curve.pdf", width=5.5, height=5.5)
plot(calibrate_obj, xlab="Predicted", ylab="Observed", sub=FALSE)
dev.off()
cat(">> Calibration curve saved to: Calibration_Curve.pdf\n")

# ==== Step 10: Decision Curve Analysis (DCA) ====
df_expr$GroupType <- as.numeric(factor(df_expr$GroupType)) - 1
if(!all(df_expr$GroupType %in% c(0, 1))) stop("GroupType is not strictly 0/1!")
set.seed(123)
dca_obj <- decision_curve(
  formula = reg_formula,
  data = df_expr,
  thresholds = seq(0, 1, by = 0.01),
  family = binomial(link = "logit"),
  bootstraps = 100
)
if(is.null(dca_obj$derived.data)) stop("dca_obj creation failed, please check the data!")
plot_decision_curve(
  dca_obj,
  xlab = "Threshold Probability",
  col = "orange",
  confidence.intervals = TRUE,    # TRUE shows confidence intervals
  standardize = TRUE,
  cost.benefit.axis = TRUE
)
dev.off()

cat(">> DCA decision curve saved to DCA.pdf\n")




# Step 11: Output major analysis tables
write.csv(df_expr, file="Filtered_Expression_Matrix.csv", quote=F)
write.csv(as.data.frame(dca_obj$derived.data), file="Decision_Curve_Data.csv")
pred_probs <- predict(lrm_fit, newdata=df_expr, type="fitted")
df_out <- data.frame(Sample=rownames(df_expr), GroupType=df_expr$GroupType, Predicted_Prob=pred_probs)
write.csv(df_out, file="Sample_Predicted_Probabilities.csv")

# Step 12: Model coefficients/OR/CI result table
coef_df <- as.data.frame(summary(lrm_fit))
if("Effect" %in% names(coef_df) & "S.E." %in% names(coef_df)) {
  coef_df$Effect <- as.numeric(as.character(coef_df$Effect))
  coef_df$`S.E.` <- as.numeric(as.character(coef_df$`S.E.`))
  coef_df$OR <- exp(coef_df$Effect)
  coef_df$OR_low <- exp(coef_df$Effect - 1.96 * coef_df$`S.E.`)
  coef_df$OR_high <- exp(coef_df$Effect + 1.96 * coef_df$`S.E.`)
  write.csv(coef_df, file="Model_Coefficients.csv", row.names=FALSE)
  if ("Lower 0.95" %in% names(coef_df) & "Upper 0.95" %in% names(coef_df)) {
    write.csv(coef_df, file="Model_Coefficients_With_CI.csv", row.names=FALSE)
  }
  or_selected <- coef_df[!is.na(coef_df$OR) & coef_df$OR > 1, ]
  write.csv(or_selected, file="Model_OR_GT1.csv", row.names=FALSE)
  if("P" %in% names(coef_df)) {
    sig_coef <- coef_df[!is.na(coef_df$P) & coef_df$P < 0.05, ]
    write.csv(sig_coef, file="Model_Significant_Coefficients.csv", row.names=FALSE)
  }
}

# Step 13: Enhance nomogram (highlight median virtual patient)
median_point <- sapply(df_expr[,model_vars,drop=FALSE], median)
median_df <- as.data.frame(t(median_point)); median_df$GroupType <- 1
rownames(median_df) <- "AllMedian"
regplot(
  lrm_fit, showP=TRUE, rank="sd", distribution=TRUE,
  observation=median_df, title="Prediction Nomogram"
)
# ==== Combine ROC for model (red for main model, style unified with single gene) ====


roc_y <- as.numeric(df_expr$GroupType)
roc_pred <- pred_probs
roc_obj <- roc(roc_y, roc_pred, levels = c(0,1), direction = "<")

# Unified color palette for main model/single gene (the first few colors are consistent with later single genes)
my_cols <- c("red", "deepskyblue", "forestgreen", "orange", 
             "purple", "gray40", "black", "magenta", "gold", "brown")
while(length(my_cols) < length(model_vars) + 1) { 
  my_cols <- c(my_cols, rainbow(length(model_vars) + 1 - length(my_cols)))
}

# Assuming roc_obj is your calculated ROC curve object
roc_obj <- roc(roc_y, roc_pred, levels = c(0,1), direction = "<")

# Calculate AUC
auc_val <- as.numeric(auc(roc_obj))

# Calculate the 95% CI for AUC
auc_ci <- ci(roc_obj)

# Open PDF for output
pdf("CombinedGenes_ROC_SCI.pdf", width = 8, height = 8)
par(mar = c(5,6,4,2)+0.1, cex = 1.3)

# Plot ROC curve
plot(1 - roc_obj$specificities, roc_obj$sensitivities, type = "l",
     col = my_cols[1], lwd = 4, lty = 1,
     xlab = expression("1 - Specificity"), ylab = "Sensitivity",
     main = "Model ROC Curve", 
     cex.lab = 1.4, cex.axis = 1.15, cex.main = 1.45,
     xlim = c(0, 1), ylim = c(0, 1))

# Add diagonal line
abline(0, 1, lty = 2, col = "gray70", lwd = 2)

# Show AUC value and confidence interval in the legend
legend("bottomright", legend = sprintf("AUC = %.3f (95%% CI: %.3f, %.3f)", auc_val, auc_ci[1], auc_ci[2]), 
       col = my_cols[1], lwd = 4, lty = 1, bty = "n", cex = 1.2)

# Save and close graphic device
dev.off()

cat(">> Combined ROC curve (red) saved to CombinedGenes_ROC_SCI.pdf\n")


## ====== Single Gene Multi-Color ROC ======
roc_list <- list()
auc_list <- c()
leglab <- c()

# Open PDF file output
pdf("IndividualGenes_ROC_SCI.pdf", width = 9, height = 9)
par(mar = c(5, 6, 4, 2) + 0.1, cex = 1.3)

# Set empty plot area
plot(0, 0, type = "n", xlim = c(0, 1), ylim = c(0, 1), 
     xlab = expression("1 - Specificity"), ylab = "Sensitivity",
     main = " Gene ROC Curves", 
     cex.lab = 1.4, cex.axis = 1.15, cex.main = 1.45
)
abline(0, 1, lty = 2, col = "gray70", lwd = 2)

# Loop through all genes, plot ROC for each gene
for (i in seq_along(model_vars)) {
  g <- model_vars[i]
  gene_exp <- df_expr[[g]]
  
  # Determine if the gene's average expression is above the median, to classify it as suppressive or promoting gene
  expression_threshold <- median(as.numeric(unlist(df_expr[, model_vars])))
  if (mean(gene_exp) > expression_threshold) {
    # If gene expression > median, assume it's a suppressive gene, reverse the label
    roc_y <- 1 - as.numeric(df_expr$GroupType)
  } else {
    # Otherwise assume it's a promoting gene, no label reversal
    roc_y <- as.numeric(df_expr$GroupType)
  }
  
  # Calculate ROC for current gene
  cur_roc <- roc(roc_y, gene_exp, levels = c(0, 1), direction = "<")
  
  # Reverse AUC and direction if AUC < 0.5
  cur_auc <- as.numeric(auc(cur_roc))
  if (cur_auc < 0.5) {
    cur_auc <- 1 - cur_auc
    cur_roc <- roc(roc_y, gene_exp, direction = ifelse(cur_roc$direction == ">", "<", ">"))
  }
  
  # Plot ROC curve
  lines(1 - cur_roc$specificities, cur_roc$sensitivities, col = my_cols[i + 1], lwd = 3)
  
  # Save ROC object
  roc_list[[g]] <- cur_roc
  
  # Add AUC to AUC list
  auc_list <- c(auc_list, cur_auc)
  
  # Add AUC to legend labels
  leglab <- c(leglab, sprintf("%s   AUC=%.3f", g, cur_auc))
}

# Add legend
legend("bottomright", legend = leglab, col = my_cols[2:(length(model_vars) + 1)], 
       lwd = 3, lty = 1, bty = "n", cex = 1.15, y.intersp = 1.18)

# Save graph to file
dev.off()

# Output AUC data to CSV file
gene_auc_df <- data.frame(Gene = model_vars, AUC = auc_list)
write.csv(gene_auc_df, file = "IndividualGenes_AUC.csv", row.names = FALSE)

# Print message
cat(">> Single Gene ROC curves and AUC saved to IndividualGenes_ROC_SCI.pdf / IndividualGenes_AUC.csv\n")



# Assuming we already have a logic regression model named lrm_fit and df_expr data prepared

# Step 3: Get decision curve data and ensure consistency
dca_data <- dca_obj$derived.data

# Assuming there are 1000 samples, calculate the number of high-risk cases at each threshold
num_samples <- 1000

# Calculate high-risk cases using prob.high.risk
high_risk_counts <- round(dca_data$prob.high.risk * num_samples)

# Calculate cost-benefit ratio (assumed to be inversely proportional to threshold)
cost_benefit_ratio <- 1 / (dca_data$threshold + 0.01)  # Added 0.01 to avoid division by zero

# Step 4: Format data for ggplot2 plotting
plot_data <- data.frame(
  Threshold = dca_data$threshold,
  Model1 = high_risk_counts,
  Sensitivity = dca_data$TPR,
  CostBenefitRatio = cost_benefit_ratio
)


ggplot(plot_data, aes(x = Threshold)) +
  # Plot stacked bar chart for Model 1
  geom_tile(aes(y = Model1, fill = "Model 1"), width = 0.01, height = 1) +
  # Plot stacked bar chart for Sensitivity
  geom_tile(aes(y = Sensitivity * num_samples, fill = "Sensitivity"), width = 0.01, height = 1) +
  scale_fill_manual(values = c("red", "blue")) +  # Use red for Model 1, blue for Sensitivity
  labs(
    title = "Cost-Benefit Ratio vs Number of High Risk Cases (Model 1)",
    x = "High Risk Threshold",
    y = "Number High Risk (out of 1000)",
    fill = "Legend"
  ) +
  # Add second x-axis showing cost-benefit ratio
  scale_x_continuous(
    sec.axis = sec_axis(
      ~ . * (max(plot_data$CostBenefitRatio) / max(dca_data$threshold)),
      name = "Cost-Benefit Ratio",
      breaks = c(0.01,  10, 20, 50, 100),  # Manually set scale values
      labels = c("1:100", "10:1", "20:1", "50:1", "100:1")  # Custom scale labels
    ),
    expand = c(0.05, 0.05),  # Adjust axis boundaries for more space
    breaks = seq(0, 1, by = 0.2), # Set major ticks on x-axis
    labels = scales::number_format(scale = 1)  # Format labels
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1), # Adjust x-axis text angle
    axis.title.x = element_text(margin = margin(t = 10)) # Adjust x-axis title position
  )

dev.off()

# Output file path
cat(">> Stacked plot with sensitivity and cost-benefit ratio saved to: SingleModel_CostBenefit_HighRisk_Threshold_with_Sensitivity_and_CostBenefit_ggplot.pdf\n")
# Assuming roc_obj is your calculated ROC curve object
roc_obj <- roc(roc_y, roc_pred, levels = c(0,1), direction = "<")

# Calculate AUC
auc_val <- as.numeric(auc(roc_obj))

# Calculate the 95% CI for AUC
auc_ci <- ci(roc_obj)



cat(">> Combined main model ROC curve (red) saved to CombinedGenes_ROC_SCI.pdf\n")

# Final wrap-up
cat("==== Entire pipeline execution completed! ====\n")
