# SDN / sSDN framework: code release

This folder holds the code for the spatial dynamic network (SDN) and super-SDN
(sSDN) analysis in *Single-cell spatial analysis of intrahepatic
cholangiocarcinoma* (TIGER-LC CODEX cohort). It covers three parts:

1. **GAT input construction:** the Delaunay cell-cell graph and node features.
2. **The graph attention network (GAT):** learns a 32-dimensional embedding of
   each cell's neighbourhood.
3. **Embedding clustering and annotation:** cell type-centric SDNs, then
   higher-order sSDNs.
4. **Optional XGBoost label transfer:** train a classifier on prepared CODEX
   four-hop neighbourhood cell-type proportions and infer sSDN labels for
   prepared CosMx features.
   
Downstream analyses (survival, permutation enrichment, MaxFuse, CosMx mapping,
bulk RNA scoring) are not included here.

## Pipeline

```
cells_tumor.csv (cell, patient_id, x, y, Level0, Level1, Level2)
   │
   ├─ R/01_build_spatial_graph.R     Delaunay graph per sample, edges ≤ 40 µm ──► adj_list.csv
   ├─ R/02_build_SDN_GAT_inputs.R    one-hot cell type + subtype (44 features) ──► features_celltype.csv
   │
   ├─ gat/gatconv.py config/params_SDN.json      3-layer GATv2, 2 heads ──► 32-d embedding / cell
   │
   ├─ R/03_cluster_SDN_embeddings.R  per lineage: PCA (31 PCs) + Louvain (res 0.2)
   ├─ R/04_annotate_SDNs.R           1-hop neighbour composition → 42 SDN labels
   ├─ R/05_build_sSDN_GAT_inputs.R   one-hot SDN label (42 SDNs + NA) ──► features_SDN.csv
   │
   ├─ gat/gatconv.py config/params_sSDN.json     4-layer GATv2, 1 head ──► 32-d embedding / cell
   │
   └─ R/06_cluster_sSDN_embeddings.R PCA (31 PCs) + Louvain (res 0.1) → 10 clusters → 7 sSDNs
```

Run every step from this folder (the repository root):

```bash
Rscript R/01_build_spatial_graph.R
Rscript R/02_build_SDN_GAT_inputs.R
python gat/gatconv.py config/params_SDN.json      # GPU recommended (see gat/run_gat_slurm.sh)
Rscript R/03_cluster_SDN_embeddings.R
Rscript R/04_annotate_SDNs.R
Rscript R/05_build_sSDN_GAT_inputs.R
python gat/gatconv.py config/params_sSDN.json
Rscript R/06_cluster_sSDN_embeddings.R
```

GAT workflow paths and parameters are set in `R/config.R` and `config/*.json`. The
environment variables `SDN_CELL_TABLE` and `SDN_OUT_DIR` override the input
table and output folder.

## Input data

`data/cells_tumor.csv` has one row per segmented cell from the tumor TMA cores,
with these columns:

| column | description |
|---|---|
| `cell` | cell ID, unique across all samples |
| `patient_id` | sample (TMA core) ID |
| `x`, `y` | centroid in image pixels (2.5 px = 1 µm, so 40 µm = 100 px) |
| `Level0` | main cell type (Tumor cells, Epithelial cells, TECs, Fibroblasts, Lymphocytes, Myeloids, Other Immune cells, Unknown) |
| `Level1` | cell type (16 categories) |
| `Level2` | cell subtype (41 categories; tumor subtypes are merged to one in the GAT features) |

`R/00_export_cell_table.R` shows how the table was exported from the annotated
Seurat object. Sample `LCS-588 T` was excluded from the SDN/sSDN analysis, which
leaves 534,885 cells from 116 samples.

## Published settings

| | SDN GAT | sSDN GAT |
|---|---|---|
| Node features | one-hot Level1 + Level2 (44) | one-hot SDN label (42 SDNs + "no SDN" = 43) |
| Nodes / directed edges | 534,885 / 3,146,076 | 534,696 / 3,145,868 |
| GATv2 layers (hops) | 3 | 4 |
| Attention heads | 2 | 1 |
| Hidden / output dims | 128 per head / 32 | 128 / 32 |
| Neighbours sampled per layer (training) | 2 | 2 |
| Self-loops | none | none |
| Dropout (features and attention) | 0.25 | 0.25 |
| Optimiser | Adam, lr 5e-3, ×0.1 at epoch 75 | same |
| Epochs / batch size | 150 / 3,096 | 150 / 3,096 |
| Training time (1× K80 GPU) | 5.8 h | 8.0 h |
| Clustering | per lineage, 31 PCs, Louvain res 0.2 | all cells, 31 PCs, Louvain res 0.1 |

## Optional XGBoost workflow: CODEX training and CosMx inference

**run `07` (training) before `08` (inference)**. 
If you already have a compatible trained model
bundle, you can run inference alone. These scripts are a separate workflow;
they do not run automatically after step 06 and do not require the Python GAT
environment or a GPU.

### Run from the repository root

```bash
# Requires the prepared CODEX inputs above; writes the model and test evaluation.
Rscript R/07_XGBoost_sSDN_train.r

# Requires the model plus prepared CosMx inputs above.
Rscript R/08_XGBoost_sSDN_inference.r
```

The scripts accept environment-variable path overrides; edit these variables
or the defaults near the top of each script to use other locations:

| Variable | Default | Purpose |
|---|---|---|
| `XGB_TRAIN_DIR` | `3.XGboost_forsSDNprediction` | Training output directory; also the default directory for CODEX features and the inference model bundle. |
| `XGB_CODEX_NEIGHBORS` | `$XGB_TRAIN_DIR/cellType_4hopNeighbor_CODEX.qs` | CODEX composition input. |
| `XGB_CODEX_SEURAT` | `seurat_obj_sSDN.rds` | Annotated CODEX Seurat input. |
| `XGB_COSMX_NEIGHBORS` | `cellType_4hopNeighbor_CosMx.qs` | CosMx composition input. |
| `XGB_COSMX_METADATA` | `mtable_final.qs` | CosMx metadata input. |
| `XGB_MODEL_BUNDLE` | `$XGB_TRAIN_DIR/XGBoost.model_bundle.qs` | Model read by inference; does not change the training output filename. |
| `XGB_INFERENCE_DIR` | `3.sSDN_map` | Inference output directory. |

For example, to use a separately supplied model:

```bash
XGB_MODEL_BUNDLE=/path/to/XGBoost.model_bundle.qs \
  Rscript R/08_XGBoost_sSDN_inference.r
```

### Outputs and interpretation

| Script | Output | Contents |
|---|---|---|
| Training | `3.XGboost_forsSDNprediction/sourceData_for_XGBoost.rdata` | Aligned predictors `X` and factor labels `group`. |
| Training | `3.XGboost_forsSDNprediction/XGBoost.model_bundle.qs` | Classifier, label mapping and ordered feature names. |
| Training | `3.XGboost_forsSDNprediction/Confusion_matrix.jpg` | Test-set confusion matrix plot. |
| Training | `3.XGboost_forsSDNprediction/confusionMatrix.qs` | `caret::confusionMatrix` evaluation object. |
| Training | `3.XGboost_forsSDNprediction/sessionInfo.txt` | R session and package versions. |
| Inference | `3.sSDN_map/mtable_all_w_sSDN.qs` | Input metadata joined with six predictors, predicted `sSDN` and `max_prob_xgboost`. |
| Inference | `3.sSDN_map/sessionInfo.txt` | R session and package versions. |

Training uses stratified **cell-level** splits: approximately 64% training,
16% validation and 20% final testing. Patients are not held out as groups, so
this evaluation does not measure generalization to unseen patients. The
classifier uses `multi:softprob`, inverse-frequency training weights raised
to 0.1, up to 800 boosting rounds, and early stopping after 20 rounds without
validation-log-loss improvement. The seed is 123. The accuracy comment in the
script is a historical example, not a result reproduced by this code release.

Every query feature row receives its maximum-probability class.
`max_prob_xgboost` stores that maximum probability; **no confidence cutoff is
applied**. Metadata cells without query features receive `sSDN = "Unknown"`
and missing predictor/probability values. `Unknown` is not a trained class.

## Software

* R 4.x: data.table, dplyr, tidyr, ggplot2, Matrix, Seurat v4, and Giotto v1.1.2 (Delaunay
  graph, `deldir` backend).
* Python 3.10: PyTorch with CUDA 11.3 / cuDNN 8.2.1, PyTorch Geometric
  (`GATv2Conv`, `NeighborSampler`), torch_cluster, torch_sparse, pandas and
  numpy. The script was also tested with torch 2.14.1, PyG 2.8.1,
  torch_cluster 1.6.3 and torch_sparse 0.6.18 on CPU.

