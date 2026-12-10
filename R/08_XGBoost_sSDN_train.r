#================================================================
#train a model on CODEX data to predict sSDNs based on 4-hop neighbor cell type composition
#================================================================

suppressPackageStartupMessages(library(Seurat))      
suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(future))
suppressPackageStartupMessages(library(Hmisc))
suppressPackageStartupMessages(library(deldir))
suppressPackageStartupMessages(library(igraph))
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(ggforce))
library(openxlsx)
options(scipen = 999,digits = 4)
options(future.globals.maxSize= 38912896000)
library(purrr)


my_dir='3.XGboost_forsSDNprediction'
dir.create(my_dir)

#================================================================
message('Load data...')
#================================================================

###load cellType_4hopNeighbor_CODEX
cellType_4hop_list=qs::qread(file.path(my_dir,'cellType_4hopNeighbor_CODEX.qs'))
cellType_4hop_filtered=cellType_4hop_list[['cellProportion']]
dim(cellType_4hop_filtered) #533788      7
cellType_4hop_filtered_raw=cellType_4hop_list[['cellNumber']]
dim(cellType_4hop_filtered_raw) #533788      7


#####load meta data from CODEX
sc_spatial_codex_sSDN=readRDS('seurat_obj_sSDN.rds')
sc_spatial_codex_sSDN #51 features across 534696 samples within 1 assay

table(sc_spatial_codex_sSDN$patient_id)
length(unique(sc_spatial_codex_sSDN$patient_id)) ##116
table(sc_spatial_codex_sSDN$superSDN)

#================================================================
#make clean data for XGBoost
#================================================================
cellType_list=c("Malignant" , "Neutrophil", "Macrophage", "Stromal"  ,  "Epithelial", "Lymphocyte")

sSDN_list=c("sSDN1:Tumor-Stromal" , "sSDN2:Tumor-Myeloid" ,"sSDN3:Lymphocyte Enriched", "sSDN4:Neutrophil-CD68+TAM", "sSDN5:Bulk Tumor",           
            "sSDN7:Tumor-Stromal-Myeloid", "sSDN8:Tumor-HLADR+Leu-NK")

mtable_clean=sc_spatial_codex_sSDN@meta.data %>%
  filter(superSDN !='sSDN6:Unlabeled') ##remove unkown sSDNs
table(mtable_clean$superSDN)

##use only selected cells
cell_list=intersect(rownames(cellType_4hop_filtered),rownames(mtable_clean))
length(cell_list) #501949

cellType_4hop_filtered=cellType_4hop_filtered[cell_list,]
dim(cellType_4hop_filtered) #501949      7

mtable_clean=mtable_clean[cell_list,]
dim(mtable_clean) #501949     20

##make sure the order of cells match
all.equal(rownames(cellType_4hop_filtered),rownames(mtable_clean)) #True

# X is a matrix 
X=cellType_4hop_filtered[,cellType_list]
# group is a factor variable with class labels
group=factor(mtable_clean$superSDN)
save(X,group,file=file.path(my_dir,'sourceData_for_XGBoost.rdata'))


#================================================================
#make training data ,testing data, and validating data
#================================================================
library(caret)
set.seed(123)

#Split into train and final test  
##use partition instead of random sampling to account for small number of sSDN7 and sSDN8
# Stratified 80/20 split
trainIndex <- createDataPartition(group, p = 0.8, list = FALSE)

X_train_full <- X[trainIndex, ]
X_test       <- X[-trainIndex, ]

y_train_full <- group[trainIndex]
y_test       <- group[-trainIndex]

table(y_train_full)


# Create validation split from training data
set.seed(123)
val_idx <- createDataPartition(y_train_full, p = 0.2, list = FALSE)

X_val   <- X_train_full[val_idx, ]
X_train <- X_train_full[-val_idx, ]

y_val   <- y_train_full[val_idx]
y_train <- y_train_full[-val_idx]


#================================================================
#make training data and testing data
#================================================================

library(xgboost)

##convert groups to numbers
# XGBoost needs numeric predictors
levels_group <- levels(group)  # fixed global mapping
levels_group

y_train_num <- as.integer(factor(y_train, levels = levels_group)) - 1
y_val_num   <- as.integer(factor(y_val,   levels = levels_group)) - 1
y_test_num  <- as.integer(factor(y_test,  levels = levels_group)) - 1

#Create DMatrix objects
#boost rare class performance, apply class weights (due to unbalanced number of sSDNs)
class_counts  <- table(y_train)
raw_weights   <- 1 / class_counts
alpha         <- 0.1  # 0 = no weighting, 1 = full inverse freq
class_weights <- raw_weights ^ alpha
class_weights <- class_weights / mean(class_weights)

train_weights <- class_weights[as.character(y_train)]
dtrain <- xgb.DMatrix(as.matrix(X_train), label = y_train_num, weight = train_weights)
#dtrain <- xgb.DMatrix(as.matrix(X_train), label = y_train_num)

dval   <- xgb.DMatrix(as.matrix(X_val),   label = y_val_num)
dtest  <- xgb.DMatrix(as.matrix(X_test),  label = y_test_num)

#Train with validation set
num_class <- length(levels_group)
num_class #7

params <- list(
  objective = "multi:softprob", #Multi-class classification, Model outputs probabilities for each class, Predict returns a probability vector of length num_class for each row.
  eval_metric = "mlogloss", #Metric used during training to monitor performance
  num_class = num_class, #Number of distinct classes
  eta = 0.1, #learning rate
  max_depth = 6, #Higher → more complex trees (can capture interactions but overfit), With only 7 features, max_depth often works well in the 3–7 range
  subsample = 0.8, #Regularization via subsampling, Each tree uses a random 80% of rows, Reduces overfitting and can speed up training
  colsample_bytree = 0.8, #Regularization via subsampling,Each tree uses a random 80% of columns (features)
  gamma = 1, #forces XGBoost to split only when necessary, improving generalization and reduce overfitting
  min_child_weight = 3 #make model more conservative
)

watchlist <- list(train = dtrain, val = dval)

set.seed(123)
model <- xgb.train(
  params = params,
  data = dtrain,
  nrounds = 800, #Maximum number of trees (boosting iterations).
  watchlist = watchlist,
  early_stopping_rounds = 20, #If the eval metric (mlogloss) does not improve for 20 rounds, stop training and keep the best iteration
  print_every_n = 50
)

#================================================================
#save the model
#================================================================

xgb_bundle <- list(
  model        = model,
  levels_group = levels_group,
  feature_names = colnames(X_train)
)
qs::qsave(xgb_bundle, file = file.path(my_dir, 'XGBoost.model_bundle.qs'))
#================================================================
#Evaluate model performance
#================================================================

#ensures use the best iteration, not all rounds.
pred_prob <- predict(model, as.matrix(X_test), iteration_range = model$best_ntreelimit)
pred_matrix <- matrix(pred_prob, ncol = num_class, byrow = TRUE)
pred_class <- max.col(pred_matrix) - 1
pred_label <- levels_group[pred_class + 1]


mean(pred_label == y_test)   #0.7871

#confusion matrix 
cm <- table(Predicted = pred_label, Actual = y_test)
cm_df <- as.data.frame(cm)
colnames(cm_df) <- c("Predicted", "Actual", "Freq")

ggplot(cm_df, aes(x = Actual, y = Predicted, fill = Freq)) +
  geom_tile() +
  geom_text(aes(label = Freq)) +
  scale_fill_gradient(low = "white", high = "steelblue") +
  theme_minimal() +
  labs(title = "Confusion Matrix", x = "Actual", y = "Predicted")+
  theme_custom_function()+
  theme(axis.text.x = element_text(hjust = 1,vjust = 0.5,angle = 90))
ggsave(file.path(my_dir,'Confusion_matrix.jpg'),
       height = 8,width = 9)

cm_caret <- confusionMatrix(
  factor(pred_label, levels = levels(group)),
  factor(y_test,     levels = levels(group))
)
cm_caret

qs::qsave(cm_caret,file=file.path(my_dir,'confusionMatrix.qs'))
