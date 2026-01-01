# Install necessary R packages, including sequence analysis, data processing, Excel file handling, etc.
#install.packages(c("seqinr", "plyr", "openxlsx", "randomForestSRC", "glmnet", "RColorBrewer"))

# Install R packages related to statistical analysis and machine learning
#install.packages(c("ade4", "plsRcox", "superpc", "gbm", "plsRglm", "BART", "snowfall"))

# Install R packages related to machine learning model evaluation and optimization
#install.packages(c("caret", "mboost", "e1071", "BART", "MASS", "pROC", "xgboost"))

# Check and install BiocManager, used for managing bioinformatics-related packages
#if (!require("BiocManager", quietly = TRUE))
#    install.packages("BiocManager")

# Install bioinformatics data analysis-related packages
#BiocManager::install("mixOmics")
#BiocManager::install("survcomp")
#BiocManager::install("ComplexHeatmap")

# Set the working directory, where the code and data are stored
setwd("D:\\BaiduNetdiskDownload\\Virus+Machine_Learning+Molecular_Docking\\Data\\31.Machine_Learning_Algorithm_for_Diagnosis_Model")
min.selected.var = 2     # Set the minimum number of variables for selection

# Load necessary libraries
library(tgp)
library(openxlsx)        # For Excel file operations
library(seqinr)          # For sequence analysis
library(plyr)            # Data processing tools
library(randomForestSRC) # Random Forest
library(glmnet)          # Generalized linear models
library(plsRglm)         # Partial least squares regression
library(gbm)             # Gradient boosting machine
library(caret)           # Machine learning algorithm training and testing
library(mboost)          # Boosted models
library(e1071)           # SVM and other algorithms
library(BART)            # Bayesian additive regression trees
library(MASS)            # Widely used statistical methods
library(snowfall)        # Parallel computing support
library(xgboost)         # Extreme gradient boosting model
library(ComplexHeatmap)  # Complex heatmap plotting
library(RColorBrewer)    # Color selection
library(pROC)            # ROC curve tools
library(circlize)

# Define a function RunML to run machine learning algorithms
RunML <- function(method, Train_set, Train_label, mode = "Model", classVar){
  # Clean and prepare algorithm name and parameters
  method = gsub(" ", "", method) # Remove spaces from method name, e.g., 'Enet [alpha=0.4]' becomes 'Enet[alpha=0.4]'
  method_name = gsub("(\\w+)\\[(.+)\\]", "\\1", method)  # Extract algorithm name from the method name, e.g., from 'Enet[alpha=0.4]' get 'Enet'
  method_param = gsub("(\\w+)\\[(.+)\\]", "\\2", method) # Extract parameters from the method name, e.g., from 'Enet[alpha=0.4]' get 'alpha=0.4'
  
  # Prepare corresponding parameters based on the extracted algorithm name
  method_param = switch(
    EXPR = method_name,
    "Enet" = list("alpha" = as.numeric(gsub("alpha=", "", method_param))),
    "Stepglm" = list("direction" = method_param),
    NULL  # Return NULL if no matching name is found
  )
  
  # Output the algorithm being run and the number of variables used
  message("Run ", method_name, " algorithm for ", mode, "; ",
          method_param, ";",
          " using ", ncol(Train_set), " Variables")
  
  # Combine the passed parameters and the extracted parameters into a new parameter list
  args = list("Train_set" = Train_set,
              "Train_label" = Train_label,
              "mode" = mode,
              "classVar" = classVar)
  args = c(args, method_param)
  
  # Dynamically call the corresponding algorithm implementation function
  obj <- do.call(what = paste0("Run", method_name),
                 args = args) 
  
  # Output different information depending on the mode
  if(mode == "Variable"){
    message(length(obj), " Variables retained;\n")
  }else{message("\n")}
  return(obj)
}

# Define a function to run Elastic Net regularized linear model
RunEnet <- function(Train_set, Train_label, mode, classVar, alpha){
  # Use cross-validation to find the optimal regularization parameter
  cv.fit = cv.glmnet(x = Train_set,
                     y = Train_label[[classVar]],
                     family = "binomial", alpha = alpha, nfolds = 10)
  # Build the final model
  fit = glmnet(x = Train_set,
               y = Train_label[[classVar]],
               family = "binomial", alpha = alpha, lambda = cv.fit$lambda.min)
  fit$subFeature = colnames(Train_set)
  if (mode == "Model") return(fit)
  if (mode == "Variable") return(ExtractVar(fit))
}

# Define a function to run Lasso regularized linear model
RunLasso <- function(Train_set, Train_label, mode, classVar){
  RunEnet(Train_set, Train_label, mode, classVar, alpha = 1)
}

# Define a function to run Ridge regularized linear model
RunRidge <- function(Train_set, Train_label, mode, classVar){
  RunEnet(Train_set, Train_label, mode, classVar, alpha = 0)
}

# Define a function to run stepwise generalized linear model
RunStepglm <- function(Train_set, Train_label, mode, classVar, direction){
  # Use glm function and step function for stepwise model selection
  fit <- step(glm(formula = Train_label[[classVar]] ~ .,
                  family = "binomial", 
                  data = as.data.frame(Train_set)),
              direction = direction, trace = 0)
  fit$subFeature = colnames(Train_set)
  if (mode == "Model") return(fit)
  if (mode == "Variable") return(ExtractVar(fit))
}

# Define a function to run Support Vector Machine (SVM)
RunSVM <- function(Train_set, Train_label, mode, classVar){
  # Convert the data frame to a factor type suitable for SVM model input
  data <- as.data.frame(Train_set)
  data[[classVar]] <- as.factor(Train_label[[classVar]])
  # Build the SVM model
  fit = svm(formula = eval(parse(text = paste(classVar, "~."))),
            data= data, probability = T)
  fit$subFeature = colnames(Train_set)
  if (mode == "Model") return(fit)
  if (mode == "Variable") return(ExtractVar(fit))
}

# Define a function to run Linear Discriminant Analysis (LDA)
RunLDA <- function(Train_set, Train_label, mode, classVar){
  # Prepare the data by converting the class variable to factor type
  data <- as.data.frame(Train_set)
  data[[classVar]] <- as.factor(Train_label[[classVar]])
  # Use the train function to build the LDA model
  fit = train(eval(parse(text = paste(classVar, "~."))), 
              data = data, 
              method="lda",
              trControl = trainControl(method = "cv"))
  fit$subFeature = colnames(Train_set)
  if (mode == "Model") return(fit)
  if (mode == "Variable") return(ExtractVar(fit))
}

# Define a function to run Gradient Boosting Machine (GBM)
RunglmBoost <- function(Train_set, Train_label, mode, classVar){
  # Prepare the data by binding class variables and training set
  data <- cbind(Train_set, Train_label[classVar])
  data[[classVar]] <- as.factor(data[[classVar]])
  # Build the initial GLMBoost model
  fit <- glmboost(eval(parse(text = paste(classVar, "~."))),
                  data = data,
                  family = Binomial())
  # Use cross-validation to adjust the stopping iteration count
  cvm <- cvrisk(fit, papply = lapply,
                folds = cv(model.weights(fit), type = "kfold"))
  fit <- glmboost(eval(parse(text = paste(classVar, "~."))),
                  data = data,
                  family = Binomial(), 
                  control = boost_control(mstop = max(mstop(cvm), 40)))
  fit$subFeature = colnames(Train_set)
  if (mode == "Model") return(fit)
  if (mode == "Variable") return(ExtractVar(fit))
}

# Define a function to run Partial Least Squares Regression with Generalized Linear Model
RunplsRglm <- function(Train_set, Train_label, mode, classVar){
  # Use cross-validation to evaluate model parameters
  cv.plsRglm.res = cv.plsRglm(formula = Train_label[[classVar]] ~ ., 
                              data = as.data.frame(Train_set),
                              nt=10, verbose = FALSE)
  # Build the PLSRGLM model
  fit <- plsRglm(Train_label[[classVar]], 
                 as.data.frame(Train_set), 
                 modele = "pls-glm-logistic",
                 verbose = F, sparse = T)
  fit$subFeature = colnames(Train_set)
  if (mode == "Model") return(fit)
  if (mode == "Variable") return(ExtractVar(fit))
}

# Define a function to run Random Forest
RunRF <- function(Train_set, Train_label, mode, classVar){
  # Set Random Forest parameters, such as minimum node size
  rf_nodesize = 5 # Can be adjusted as needed
  # Prepare the data by converting the class variable to factor
  Train_label[[classVar]] <- as.factor(Train_label[[classVar]])
  # Build the Random Forest model
  fit <- rfsrc(formula = formula(paste0(classVar, "~.")),
               data = cbind(Train_set, Train_label[classVar]),
               ntree = 1000, nodesize = rf_nodesize,
               importance = T,
               proximity = T,
               forest = T)
  fit$subFeature = colnames(Train_set)
  if (mode == "Model") return(fit)
  if (mode == "Variable") return(ExtractVar(fit))
}

# Define a function to run GBM (Gradient Boosting Machine)
RunGBM <- function(Train_set, Train_label, mode, classVar){
  # Build the initial GBM model
  fit <- gbm(formula = Train_label[[classVar]] ~ .,
             data = as.data.frame(Train_set),
             distribution = 'bernoulli',
             n.trees = 10000,
             interaction.depth = 3,
             n.minobsinnode = 10,
             shrinkage = 0.001,
             cv.folds = 10, n.cores = 6)
  # Select the optimal iteration count
  best <- which.min(fit$cv.error)
  fit <- gbm(formula = Train_label[[classVar]] ~ .,
             data = as.data.frame(Train_set),
             distribution = 'bernoulli',
             n.trees = best,
             interaction.depth = 3,
             n.minobsinnode = 10,
             shrinkage = 0.001, n.cores = 8)
  fit$subFeature = colnames(Train_set)
  if (mode == "Model") return(fit)
  if (mode == "Variable") return(ExtractVar(fit))
}

# Define a function to run XGBoost
RunXGBoost <- function(Train_set, Train_label, mode, classVar){
  # Create cross-validation folds
  indexes = createFolds(Train_label[[classVar]], k = 5, list=T)
  # Calculate the optimal model parameters for each fold
  CV <- unlist(lapply(indexes, function(pt){
    dtrain = xgb.DMatrix(data = Train_set[-pt, ], 
                         label = Train_label[-pt, ])
    dtest = xgb.DMatrix(data = Train_set[pt, ], 
                        label = Train_label[pt, ])
    watchlist <- list(train=dtrain, test=dtest)
    
    bst <- xgb.train(data=dtrain, 
                     max.depth=2, eta=1, nthread = 2, nrounds=10, 
                     watchlist=watchlist, 
                     objective = "binary:logistic", verbose = F)
    which.min(bst$evaluation_log$test_logloss)
  }))
  
  # Build the final model with the most common iteration count
  nround <- as.numeric(names(which.max(table(CV))))
  fit <- xgboost(data = Train_set, 
                 label = Train_label[[classVar]], 
                 max.depth = 2, eta = 1, nthread = 2, nrounds = nround, 
                 objective = "binary:logistic", verbose = F)
  fit$subFeature = colnames(Train_set)
  
  if (mode == "Model") return(fit)
  if (mode == "Variable") return(ExtractVar(fit))
}

# Define a function to run Naive Bayes
RunNaiveBayes <- function(Train_set, Train_label, mode, classVar){
  # Prepare data
  data <- cbind(Train_set, Train_label[classVar])
  data[[classVar]] <- as.factor(data[[classVar]])
  # Build Naive Bayes model
  fit <- naiveBayes(eval(parse(text = paste(classVar, "~."))), 
                    data = data)
  fit$subFeature = colnames(Train_set)
  if (mode == "Model") return(fit)
  if (mode == "Variable") return(ExtractVar(fit))
}

# Define a function to suppress output during execution
quiet <- function(..., messages=FALSE, cat=FALSE){
  if(!cat){
    sink(tempfile())  # Redirect output to a temporary file
    on.exit(sink())  # Ensure normal output is restored when the function exits
  }
  out <- if(messages) eval(...) else suppressMessages(eval(...))
  out
}

# Define a function for data standardization
standarize.fun <- function(indata, centerFlag, scaleFlag) {  
  scale(indata, center=centerFlag, scale=scaleFlag)
}

# Define a function for batch data standardization
scaleData <- function(data, cohort = NULL, centerFlags = NULL, scaleFlags = NULL){
  samplename = rownames(data)  # Save original sample names
  if (is.null(cohort)){
    data <- list(data); names(data) = "training"
  }else{
    data <- split(as.data.frame(data), cohort)  # Split data by cohort
  }
  
  if (is.null(centerFlags)){
    centerFlags = F; message("No centerFlags found, set as FALSE")
  }
  if (length(centerFlags)==1){
    centerFlags = rep(centerFlags, length(data)); message("set centerFlags for all cohort as ", unique(centerFlags))
  }
  if (is.null(names(centerFlags))){
    names(centerFlags) <- names(data); message("match centerFlags with cohort by order\n")
  }
  
  if (is.null(scaleFlags)){
    scaleFlags = F; message("No scaleFlags found, set as FALSE")
  }
  if (length(scaleFlags)==1){
    scaleFlags = rep(scaleFlags, length(data)); message("set scaleFlags for all cohort as ", unique(scaleFlags))
  }
  if (is.null(names(scaleFlags))){
    names(scaleFlags) <- names(data); message("match scaleFlags with cohort by order\n")
  }
  
  centerFlags <- centerFlags[names(data)]; scaleFlags <- scaleFlags[names(data)]
  outdata <- mapply(standarize.fun, indata = data, centerFlag = centerFlags, scaleFlag = scaleFlags, SIMPLIFY = F)
  outdata <- do.call(rbind, outdata)
  outdata <- outdata[samplename, ]
  return(outdata)
}

# Define a function to extract important variables from the model
ExtractVar <- function(fit){
  Feature <- quiet(switch(
    EXPR = class(fit)[1],
    "lognet" = rownames(coef(fit))[which(coef(fit)[, 1]!=0)], # Extract non-zero coefficient variables from Elastic Net
    "glm" = names(coef(fit)), # Extract variables from GLM
    "svm.formula" = fit$subFeature, # SVM model does not perform variable selection, uses all variables
    "train" = fit$coefnames, # Variables used in train set
    "glmboost" = names(coef(fit)[abs(coef(fit))>0]), # Extract non-zero coefficients from GLMBoost
    "plsRglmmodel" = rownames(fit$Coeffs)[fit$Coeffs!=0], # Extract non-zero coefficients from PLSRGLM
    "rfsrc" = names(which(fit$importance[,1] > 0.01)), 
    
    "gbm" = rownames(summary.gbm(fit, plotit = F))[summary.gbm(fit, plotit = F)$rel.inf>0], # Extract important variables from GBM
    "xgb.Booster" = fit$subFeature, # All variables used in XGBoost
    "naiveBayes" = fit$subFeature # All variables used in Naive Bayes
  ))
  
  Feature <- setdiff(Feature, c("(Intercept)", "Intercept"))
  return(Feature)
}

# Define a function to calculate predicted scores
CalPredictScore <- function(fit, new_data, type = "lp"){
  new_data <- new_data[, fit$subFeature]
  RS <- quiet(switch(
    EXPR = class(fit)[1],
    "lognet"      = predict(fit, type = 'response', as.matrix(new_data)),
    "glm"         = predict(fit, type = 'response', as.data.frame(new_data)),
    "svm.formula" = predict(fit, as.data.frame(new_data), probability = T),
    "train"       = predict(fit, new_data, type = "prob")[[2]],
    "glmboost"    = predict(fit, type = "response", as.data.frame(new_data)),
    "plsRglmmodel" = predict(fit, type = "response", as.data.frame(new_data)),
    "rfsrc"        = predict(fit, as.data.frame(new_data))$predicted[, "1"],
    "gbm"          = predict(fit, type = 'response', as.data.frame(new_data)),
    "xgb.Booster" = predict(fit, as.matrix(new_data)),
    "naiveBayes" = predict(object = fit, type = "raw", newdata = new_data)[, "1"]
  ))
  RS = as.numeric(as.vector(RS))
  names(RS) = rownames(new_data)
  return(RS)
}

# Define a function to predict the class
PredictClass <- function(fit, new_data){
  new_data <- new_data[, fit$subFeature]
  label <- quiet(switch(
    EXPR = class(fit)[1],
    "lognet"      = predict(fit, type = 'class', as.matrix(new_data)),
    "glm"         = ifelse(test = predict(fit, type = 'response', as.data.frame(new_data))>0.5, 
                           yes = "1", no = "0"),
    "svm.formula" = predict(fit, as.data.frame(new_data), decision.values = T),
    "train"       = predict(fit, new_data, type = "raw"),
    "glmboost"    = predict(fit, type = "class", as.data.frame(new_data)),
    "plsRglmmodel" = ifelse(test = predict(fit, type = 'response', as.data.frame(new_data))>0.5, 
                            yes = "1", no = "0"),
    "rfsrc"        = predict(fit, as.data.frame(new_data))$class,
    "gbm"          = ifelse(test = predict(fit, type = 'response', as.data.frame(new_data))>0.5,
                            yes = "1", no = "0"),
    "xgb.Booster" = ifelse(test = predict(fit, as.matrix(new_data))>0.5,
                           yes = "1", no = "0"),
    "naiveBayes" = predict(object = fit, type = "class", newdata = new_data)
  ))
  label = as.character(as.vector(label))
  names(label) = rownames(new_data)
  return(label)
}

# Define a function to evaluate model performance
RunEval <- function(fit, 
                    Test_set = NULL, 
                    Test_label = NULL, 
                    Train_set = NULL, 
                    Train_label = NULL, 
                    Train_name = NULL,
                    cohortVar = "Cohort",
                    classVar){
  if(!is.element(cohortVar, colnames(Test_label))) {
    stop(paste0("There is no [", cohortVar, "] indicator, please fill in one more column!"))
  } 
  
  if((!is.null(Train_set)) & (!is.null(Train_label))) {
    new_data <- rbind.data.frame(Train_set[, fit$subFeature],
                                 Test_set[, fit$subFeature])
    
    if(!is.null(Train_name)) {
      Train_label$Cohort <- Train_name
    } else {
      Train_label$Cohort <- "Training"
    }
    colnames(Train_label)[ncol(Train_label)] <- cohortVar
    Test_label <- rbind.data.frame(Train_label[,c(cohortVar, classVar)],
                                   Test_label[,c(cohortVar, classVar)])
    Test_label[,1] <- factor(Test_label[,1], 
                             levels = c(unique(Train_label[,cohortVar]), setdiff(unique(Test_label[,cohortVar]),unique(Train_label[,cohortVar]))))
  } else {
    new_data <- Test_set[, fit$subFeature]
  }
  
  RS <- suppressWarnings(CalPredictScore(fit = fit, new_data = new_data))
  
  Predict.out <- Test_label
  Predict.out$RS <- as.vector(RS)
  Predict.out <- split(x = Predict.out, f = Predict.out[,cohortVar])
  unlist(lapply(Predict.out, function(data){
    as.numeric(auc(suppressMessages(roc(data[[classVar]], data$RS))))
  }))
}

# Define a simple heatmap plotting function
SimpleHeatmap <- function(Cindex_mat, avg_Cindex, 
                          CohortCol, barCol,
                          cellwidth = 1, cellheight = 0.5, 
                          cluster_columns, cluster_rows){
  col_ha = columnAnnotation("Cohort" = colnames(Cindex_mat),
                            col = list("Cohort" = CohortCol),
                            show_annotation_name = F)
  
  row_ha = rowAnnotation(bar = anno_barplot(avg_Cindex, bar_width = 0.8, border = FALSE,
                                            gp = gpar(fill = barCol, col = NA),
                                            add_numbers = T, numbers_offset = unit(-10, "mm"),
                                            axis_param = list("labels_rot" = 0),
                                            numbers_gp = gpar(fontsize = 9, col = "white"),
                                            width = unit(3, "cm")),
                         show_annotation_name = F)
  
  Heatmap(as.matrix(Cindex_mat), name = "AUC",
          right_annotation = row_ha, 
          top_annotation = col_ha,
          col = c("#4195C1", "#FFFFFF", "#FFBC90"),
          rect_gp = gpar(col = "black", lwd = 1),
          cluster_columns = cluster_columns, cluster_rows = cluster_rows,
          show_column_names = FALSE, 
          show_row_names = TRUE,
          row_names_side = "left",
          width = unit(cellwidth * ncol(Cindex_mat) + 2, "cm"),
          height = unit(cellheight * nrow(Cindex_mat), "cm"),
          column_split = factor(colnames(Cindex_mat), levels = colnames(Cindex_mat)), 
          column_title = NULL,
          cell_fun = function(j, i, x, y, w, h, col) {
            grid.text(label = format(Cindex_mat[i, j], digits = 3, nsmall = 3),
                      x, y, gp = gpar(fontsize = 10))
          }
  )
}

# Read training data file
Train_data <- read.table("train.csv", header = T, sep = ",", check.names=F, row.names=1, stringsAsFactors=F)
Train_expr = Train_data[,1:(ncol(Train_data)-1),drop=F]
Train_class = Train_data[,ncol(Train_data),drop=F]

# Read test data file
Test_data <- read.table("test.csv", header=T, sep=",", check.names=F, row.names=1, stringsAsFactors = F)
Test_expr = Test_data[,1:(ncol(Test_data)-1),drop=F]
Test_class = Test_data[,ncol(Test_data),drop=F]
Test_class$Cohort = gsub("(.*)\\_(.*)\\_(.*)", "\\1", row.names(Test_class))
Test_class = Test_class[,c("Cohort", "Type")]

# Cross-validation to find common genes between training and test sets
comgene <- intersect(colnames(Train_expr), colnames(Test_expr))
Train_expr <- as.matrix(Train_expr[,comgene])
Test_expr <- as.matrix(Test_expr[,comgene])

# Standardize data
Train_set = scaleData(data=Train_expr, centerFlags=T, scaleFlags=T)

# Add noise to the standardized training set
set.seed(123)  # For reproducibility, set random seed
noise <- matrix(rnorm(n = nrow(Train_set) * ncol(Train_set), mean = 0, sd = 0.01), 
                nrow = nrow(Train_set), ncol = ncol(Train_set))
Train_set <- Train_set + noise

# Test set can also have noise added if you want to see the effect on the model
Test_set = scaleData(data = Test_expr, cohort = Test_class$Cohort, centerFlags = T, scaleFlags = T)
noise_test <- matrix(rnorm(n = nrow(Test_set) * ncol(Test_set), mean = 0, sd = 0.01), 
                     nrow = nrow(Test_set), ncol = ncol(Test_set))
Test_set <- Test_set + noise_test

# Read machine learning method list
methodRT <- read.table("refer.txt", header=T, sep="\t", check.names=F)
methods = methodRT$Model
methods <- gsub("-| ", "", methods)

# Prepare parameters to run machine learning models
classVar = "Type"
Variable = colnames(Train_set)
preTrain.method = strsplit(methods, "\\+")
preTrain.method = lapply(preTrain.method, function(x) rev(x)[-1])
preTrain.method = unique(unlist(preTrain.method))

###################### Run machine learning models based on training data ######################
# Stage 1: Use machine learning methods to select variables
preTrain.var <- list()       
set.seed(seed = 123)         
for (method in preTrain.method){
  preTrain.var[[method]] = RunML(method = method,
                                 Train_set = Train_set,
                                 Train_label = Train_class,
                                 mode = "Variable",
                                 classVar = classVar)
}
preTrain.var[["simple"]] <- colnames(Train_set) 

# Stage 2: Build machine learning models using the selected variables
model <- list()            
set.seed(seed = 123)       
Train_set_bk <- Train_set  

for (method in methods) {
  cat(match(method, methods), ":", method, "\n")
  
  parts <- strsplit(method, "\\+")[[1]]
  if (length(parts) == 1) parts <- c("simple", parts)
  
  vars <- preTrain.var[[parts[1]]]
  
  if (length(vars) <= min.selected.var) {
    message("  SKIP ", parts[1], " → only ", length(vars), " variables\n")
    next
  }
  
  ts <- Train_set_bk[, vars, drop = FALSE]
  fit <- RunML(method = parts[2],
               Train_set = ts,
               Train_label = Train_class,
               mode = "Model",
               classVar = classVar)
  
  if (length(ExtractVar(fit)) <= min.selected.var) {
    message("  DROP ", method, " → only ", length(ExtractVar(fit)), " vars after modelling\n")
  } else {
    model[[method]] <- fit
  }
}

Train_set <- Train_set_bk
rm(Train_set_bk)

# Save the trained machine learning models
saveRDS(model, "model.MLmodel.rds")

# Stage 3: Use logistic regression as the final model
FinalModel <- c("panML", "multiLogistic")[2]
if (FinalModel == "multiLogistic"){
  logisticmodel <- lapply(model, function(fit){
    tmp <- glm(formula = Train_class[[classVar]] ~ .,
               family = "binomial", 
               data = as.data.frame(Train_set[, ExtractVar(fit)]))
    tmp$subFeature <- ExtractVar(fit)
    return(tmp)
  })
}

# Save the logistic regression model
saveRDS(logisticmodel, "model.logisticmodel.rds")

# Compute the risk score for each sample using the saved model
model <- readRDS("model.MLmodel.rds")
methodsValid <- names(model)                     
RS_list <- list()
for (method in methodsValid){
  RS_list[[method]] <- CalPredictScore(fit = model[[method]], new_data = rbind.data.frame(Train_set,Test_set))
}
riskTab = as.data.frame(t(do.call(rbind, RS_list)))
riskTab = cbind(id=row.names(riskTab), riskTab)
write.table(riskTab, "model.riskMatrix.txt", sep="\t", row.names=F, quote=F)

# Predict the class for each sample using the saved model
Class_list <- list()
for (method in methodsValid){
  Class_list[[method]] <- PredictClass(fit = model[[method]], new_data = rbind.data.frame(Train_set,Test_set))
}
Class_mat <- as.data.frame(t(do.call(rbind, Class_list)))
classTab = cbind(id=row.names(Class_mat), Class_mat)
write.table(classTab, "model.classMatrix.txt", sep="\t", row.names=F, quote=F)

# Extract the variables selected by each valid model
fea_list <- list()
for (method in methodsValid) {
  fea_list[[method]] <- ExtractVar(model[[method]])
}
fea_df <- lapply(model, function(fit){
  data.frame(ExtractVar(fit))
})
fea_df <- do.call(rbind, fea_df)
fea_df$algorithm <- gsub("(.+)\\.(.+$)", "\\1", rownames(fea_df))
colnames(fea_df)[1] <- "features"
write.table(fea_df, file="model.genes.txt", sep = "\t", row.names = F, col.names = T, quote = F)

# Compute the AUC value for each model
AUC_list <- list()
for (method in methodsValid){
  AUC_list[[method]] <- RunEval(fit = model[[method]],
                                Test_set = Test_set,
                                Test_label = Test_class,
                                Train_set = Train_set,
                                Train_label = Train_class,
                                Train_name = "Train",
                                cohortVar = "Cohort",
                                classVar = classVar)
}
AUC_mat <- do.call(rbind, AUC_list)
aucTab = cbind(Method=row.names(AUC_mat), AUC_mat)
write.table(aucTab, "model.AUCmatrix.txt", sep="\t", row.names=F, quote=F)

############################## Plot AUC Heatmap ##############################
AUC_mat <- read.table("model.AUCmatrix.txt", header=T, sep="\t", check.names=F, row.names=1, stringsAsFactors=F)

avg_AUC <- apply(AUC_mat, 1, mean)
avg_AUC <- sort(avg_AUC, decreasing = T)
AUC_mat <- AUC_mat[names(avg_AUC),]

fea_sel <- fea_list[[rownames(AUC_mat)[1]]]
avg_AUC <- as.numeric(format(avg_AUC, digits = 3, nsmall = 3))

CohortCol <- brewer.pal(n = ncol(AUC_mat), name = "Paired")
names(CohortCol) <- colnames(AUC_mat)

cellwidth = 1; cellheight = 0.5
hm <- SimpleHeatmap(Cindex_mat = AUC_mat,
                    avg_Cindex = avg_AUC,
                    CohortCol = CohortCol,
                    barCol = "steelblue",
                    cellwidth = cellwidth, cellheight = cellheight,
                    cluster_columns = F, cluster_rows = F)

pdf(file="model.AUCheatmap.pdf", width=cellwidth * ncol(AUC_mat) + 6, height=cellheight * nrow(AUC_mat) * 0.45)
draw(hm, heatmap_legend_side="right", annotation_legend_side="right")
dev.off()


# ==================== Key Top 10 Genes and Model Importance Heatmap ====================

all_features <- unlist(fea_list, use.names = FALSE)
top_genes_tab <- sort(table(all_features), decreasing = TRUE)
top_genes <- names(top_genes_tab)[1:10]   # Select the top 10 genes with the most occurrences
importance_mat <- matrix(0, nrow = length(methodsValid), ncol = length(top_genes))
rownames(importance_mat) <- methodsValid
colnames(importance_mat) <- top_genes

for (m in methodsValid) {
  fit <- model[[m]]
  cls <- class(fit)[1]
  imp <- rep(0, length(top_genes)); names(imp) <- top_genes
  if (cls == "lognet") {
    coefs <- coef(fit)
    coef_val <- as.numeric(coefs)
    names(coef_val) <- rownames(coefs)
    imp_val <- coef_val[top_genes]
    imp[!is.na(imp_val)] <- imp_val[!is.na(imp_val)]
  } else if (cls == "glm") {
    coefs <- coef(fit)
    coef_val <- as.numeric(coefs)
    names(coef_val) <- names(coefs)
    imp_val <- coef_val[top_genes]
    imp[!is.na(imp_val)] <- imp_val[!is.na(imp_val)]
  } else if (cls == "glmboost") {
    coefs <- coef(fit)
    imp_val <- as.numeric(coefs[top_genes])
    imp[!is.na(imp_val)] <- imp_val[!is.na(imp_val)]
  } else if (cls == "rfsrc") {
    if (!is.null(fit$importance)) {
      use_genes <- intersect(top_genes, rownames(fit$importance))
      if (length(use_genes) > 0) {
        imp_val <- fit$importance[use_genes, 1]
        imp[use_genes] <- imp_val
      }
    }
  } else if (cls == "gbm") {
    gbm_imp <- summary.gbm(fit, plotit = FALSE)
    vals <- gbm_imp$rel.inf
    names(vals) <- gbm_imp$var
    imp_val <- vals[top_genes]
    imp[!is.na(imp_val)] <- imp_val[!is.na(imp_val)]
  } else if (cls == "xgb.Booster") {
    imp_tab <- xgb.importance(feature_names = fit$subFeature, model = fit)
    vals <- imp_tab$Gain
    names(vals) <- imp_tab$Feature
    imp_val <- vals[top_genes]
    imp[!is.na(imp_val)] <- imp_val[!is.na(imp_val)]
  }
  importance_mat[m, ] <- imp
}

importance_mat[is.na(importance_mat)] <- 0

pdf("model.keyGeneModelHeatmap.pdf", width = 16, height = 20)
Heatmap(importance_mat,
        name = "Importance",
        col = colorRamp2(c(min(importance_mat), 0, max(importance_mat)), c("blue", "white", "red")),
        cluster_rows = TRUE,
        cluster_columns = TRUE,
        column_title = "Top 10 Key Genes",
        row_title = "Model",
        heatmap_legend_param = list(title = "Importance"),
        cell_fun = function(j, i, x, y, w, h, col) {
          grid.text(sprintf("%.2f", importance_mat[i, j]), x, y, gp = gpar(fontsize = 8))
        }
)
dev.off()
