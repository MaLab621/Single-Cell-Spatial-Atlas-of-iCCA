# SDN / sSDN framework: code release

This folder holds the code for the spatial dynamic network (SDN) and super-SDN
(sSDN) analysis in *Single-cell spatial analysis of intrahepatic
cholangiocarcinoma* (TIGER-LC CODEX cohort). It covers three parts:

1. **GAT input construction:** the Delaunay cell-cell graph and node features.
2. **The graph attention network (GAT):** learns a 32-dimensional embedding of
   each cell's neighbourhood.
3. **Embedding clustering and annotation:** cell type-centric SDNs, then
   higher-order sSDNs.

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

All paths and parameters are set in `R/config.R` and `config/*.json`. The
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

## Reproducibility

* **Inputs.** Steps 01 and 02, run on the annotated cell table, reproduce the
  published GAT inputs exactly: the same 3,146,076 directed edges and the same
  534,885 × 44 feature matrix.
* **Clustering.** Seurat builds its shared-nearest-neighbour (SNN) graph with an
  approximate nearest-neighbour search (Annoy). That search is deterministic on
  one machine, but its graph differs slightly between library versions and
  platforms. Run on the deposited embeddings with current software, steps 03
  and 06 agree with the published SDNs at ARI 0.73–0.92, depending on lineage.
  To reproduce the published clusters exactly, set `SDN_SNN_DIR` to the
  deposited SNN graphs (exported with `R/00b_export_published_snn.R`). Louvain
  clustering on those graphs is exact (see *Validation* below).
* **Retraining the GAT.** The published runs seeded only Python's `random`
  module. PyTorch was not seeded, and the final embedding pass ran with dropout
  active (one Monte-Carlo dropout pass, `n_inference_iters = 1`). A retrain
  therefore gives different embeddings and cluster numbers. This release seeds
  Python, NumPy and PyTorch (`seed` in the JSON files), which makes CPU runs
  bit-for-bit repeatable; GPU kernels can still be non-deterministic. The
  manuscript's revision analyses (Reviewer 3, Comments 1 and 3) show how much
  SDNs and sSDNs vary between seeds. To reproduce the published labels, cluster
  the deposited embeddings. `config/*_annotation.csv` maps the published cluster
  numbers to names. After a retrain, annotate the new clusters from the
  neighbour-composition tables written by steps 04 and 06.

### Validation against the published results

Run on 14 Nov 2026 with R 4.5.1, Seurat 5.5.1, Giotto 1.1.2 and data.table
1.18.6.1:

| Step | Compared with | Result |
|---|---|---|
| 01 graph | published `adj_list_all.csv` | identical edge set (3,146,076 directed edges); distances equal to 1e-13 |
| 02 SDN features | published `features_mtx_all_combTumor2.csv` | identical 534,885 × 44 matrix |
| 03 SDN clusters, deposited SNN graphs | published per-lineage Seurat objects | identical cluster IDs in all 5 lineages (ARI = 1) |
| 03 SDN clusters, SNN rebuilt (Annoy) | same | ARI: tumor 0.90, TEC 0.92, CAF 0.89, lymphocyte 0.73, myeloid 0.73 |
| 04 SDN labels | published `seurat_combined_sdn` | identical for all 516,317 labelled cells; 42 SDNs |
| 05 sSDN features | published `features_mtx_SDN.csv` | identical 534,696 × 43 one-hot; same 3,145,868 edges |
| 06 sSDN clusters and names | published `seurat_obj_sSDN` | identical for all 534,696 cells |
| `gat/gatconv.py` | 2-sample test input, 4 epochs, CPU | runs; two runs with the same seed give bit-identical loss and embeddings |

Step 06 was validated before a later fix to how missing SDN labels are read.
That fix changes only the "NA" label in the step 06 composition tables, and
step 06 was not re-run after it.

## Files to deposit with the code (Zenodo)

The public CODEX deposit (doi:10.5281/zenodo.15419271) has renamed cell
subtypes, no `Level1` column, and two fewer patients (LCS-594 and LCS-595). It
therefore cannot rebuild the exact published GAT inputs by itself. To make the
release fully reproducible, also deposit:

* `cells_tumor.csv`: the input table above, with the original labels;
* `adj_list.csv`, `features_celltype.csv` and `features_SDN.csv`: the GAT inputs;
* the SDN and sSDN GAT outputs (`-embedding-bayes1.csv`, `-barcodes.csv`,
  `-loss.csv`, and the sSDN `-model.pt`);
* `published_snn/`: the six SNN graphs used for clustering, from
  `R/00b_export_published_snn.R` (about 200 MB as .rds);
* `cell_SDN_labels.csv` and `cell_sSDN_labels.csv`: the final labels.

## Software

* R 4.x: data.table, dplyr, tidyr, ggplot2, Matrix, Seurat (published analysis
  used Seurat v4; clustering validated with v5.5.1), and Giotto v1.1.2 (Delaunay
  graph, `deldir` backend).
* Python 3.10: PyTorch with CUDA 11.3 / cuDNN 8.2.1, PyTorch Geometric
  (`GATv2Conv`, `NeighborSampler`), torch_cluster, torch_sparse, pandas and
  numpy. The script was also tested with torch 2.14.1, PyG 2.8.1,
  torch_cluster 1.6.3 and torch_sparse 0.6.18 on CPU.

## Changes from the analysis scripts

The scripts are a cleaned and parameterised version of the analysis code in
`03.CCA_cleaned_updated/scripts/02a.GAT_input`, `02b.Spatial_dynamic_network`
and `03.SuperSDN`, and of `GAT_code/gatconv.py`. Two changes alter what the
code can do, without changing results:

* `gatconv.py`: removed a duplicated input-parsing block that made the cleaned
  copy crash. Barcodes are now always cell IDs.
* The step that built the sSDN feature matrix was missing from the cleaned
  scripts. It is now `R/05_build_sSDN_GAT_inputs.R`, validated against the
  published `features_mtx_SDN.csv`.
