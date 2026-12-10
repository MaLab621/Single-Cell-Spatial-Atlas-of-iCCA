#================================================================
#Inference sSDN from trained model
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
library(patchwork)
options(scipen = 999,digits = 4)
options(future.globals.maxSize= 38912896000)
library(purrr)


my_dir='3.sSDN_map'
dir.create(my_dir)

#===============================================================
#####load data
#===============================================================
###load cellType_4hopNeighbor_CosMx
cellType_4hop_list=qs::qread(file.path('cellType_4hopNeighbor_CosMx.qs'))
cellType_4hop_filtered=cellType_4hop_list[['cellProportion']]
dim(cellType_4hop_filtered) #267374      6

###load XGBoost model
xgb_bundle=qs::qread('XGBoost.model_bundle.qs')
model         <- xgb_bundle$model
levels_group  <- xgb_bundle$levels_group
feature_names <- xgb_bundle$feature_names
num_class     <- length(levels_group)


#===============
####load meta datafrom CosMx

mtable_all=qs::qread('mtable_final.qs')
dim(mtable_all) #272823     75
table(mtable_all$cellType)
#Endothelial  Epithelial  Fibroblast  Lymphocyte  Macrophage   Malignant  Neutrophil 
#2070         12771       31140       18309       21418      120488       66627

#===============================================================
#####infer sSDN using XGBoost
#===============================================================

X_query=cellType_4hop_filtered[,feature_names]
dim(X_query) 

#ensures use the best iteration, not all 500 rounds.
pred_prob <- predict(model, as.matrix(X_query), iteration_range = model$best_ntreelimit)
pred_matrix <- matrix(pred_prob, ncol = num_class, byrow = TRUE)
max_prob    <- apply(pred_matrix, 1, max)
pred_class <- max.col(pred_matrix) - 1
pred_label <- levels_group[pred_class + 1]


sSDN_4hop_final=as.data.frame(X_query)
sSDN_4hop_final$sSDN=pred_label
sSDN_4hop_final$max_prob_xgboost=max_prob


table(sSDN_4hop_final$sSDN)


sSDN_4hop_final$cell_id=rownames(sSDN_4hop_final)

#===============================================================
#map sSDN annotation to original meta data
#================================================================

tmp=mtable_all %>%
  left_join(sSDN_4hop_final,
            by=c('cell_id'))
dim(tmp) #272823     84
table(tmp$sSDN)

rownames(tmp)<-tmp$cell_id
mtable_all=tmp

mtable_all=mtable_all%>%
  mutate(sSDN=ifelse(is.na(sSDN),'Unknown',sSDN))

table(mtable_all$sSDN)

qs::qsave(mtable_all,file=file.path(my_dir,'mtable_all_w_sSDN.qs'))


