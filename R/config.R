################################################################################
# SDN / sSDN framework - shared configuration
#
# Every R script in this folder starts with `source("R/config.R")` and must be
# run from the repository root (the folder that contains R/, gat/, config/).
# Edit the paths below; all other parameters are the published settings.
################################################################################

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
})

#-------------------------------------------------------------------------------
# Paths
#-------------------------------------------------------------------------------
# Input cell table (one row per segmented cell). Required columns:
#   cell        unique cell ID (unique across ALL samples)
#   patient_id  sample / TMA core ID
#   x, y        cell centroid coordinates in image pixels
#   Level0      main cell type  (e.g. "Tumor cells", "Myeloids", ...)
#   Level1      cell type       (e.g. "TAMs", "Neutrophils", ...)
#   Level2      cell subtype    (e.g. "CD68+CD163+ TAMs", ...)
# See R/00_export_cell_table.R for how this table was exported from the
# annotated CODEX Seurat object.
CELL_TABLE <- Sys.getenv("SDN_CELL_TABLE", "data/cells_tumor.csv")

OUT_DIR <- Sys.getenv("SDN_OUT_DIR", "outputs")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

#-------------------------------------------------------------------------------
# Spatial graph (step 01)
#-------------------------------------------------------------------------------
MAX_DIST_UM  <- 40     # maximum length of a Delaunay edge (micrometres)
PX_PER_UM    <- 2.5    # pixels per micrometre of the x/y coordinates (40 um = 100 px)
MIN_K        <- 0      # Giotto minimum_k (0 = do not force-keep long edges)
EXCLUDE_SAMPLES <- c("LCS-588 T")  # sample excluded before graph construction

#-------------------------------------------------------------------------------
# SDN step (steps 02-04)
#-------------------------------------------------------------------------------
# Tumor-cell subtypes are merged into a single "Tumor cells" category in the
# GAT node features (both Level1 and Level2) and in neighbour compositions.
MERGE_TUMOR_SUBTYPES <- TRUE

# Root-cell lineages: SDNs are identified separately for each lineage by
# clustering the GAT embeddings of cells whose Level0 is in the given set.
# Cells whose Level0 is not listed ("Other Immune cells", "Unknown") receive
# no SDN label.
SDN_LINEAGES <- list(
  tumor       = c("Tumor cells", "Epithelial cells"),
  endothelial = c("TECs"),
  fibroblasts = c("Fibroblasts"),
  lymphocytes = c("Lymphocytes"),
  myeloids    = c("Myeloids")
)
SDN_RESOLUTION <- 0.2  # Louvain resolution for every lineage
N_PCS          <- 31   # 32-dim embeddings -> at most 31 principal components

#-------------------------------------------------------------------------------
# sSDN step (steps 05-06)
#-------------------------------------------------------------------------------
SSDN_RESOLUTION <- 0.1

# Folder with the deposited shared-nearest-neighbour graphs
# (<lineage>_snn.rds, sSDN_snn.rds). When set, Louvain clustering runs on these
# graphs and reproduces the published cluster numbers exactly. Leave empty ("")
# to rebuild the graphs from the embeddings (approximate-NN differences between
# library versions then shift cluster boundaries; see README).
SNN_DIR <- Sys.getenv("SDN_SNN_DIR", "")

# Cluster -> name tables. They give the published labels only for the
# published clusters (deposited embeddings + deposited SNN graphs); after
# re-clustering or retraining, re-annotate from the neighbour-composition
# tables written by steps 04 and 06.
SDN_ANNOTATION  <- "config/SDN_annotation.csv"
SSDN_ANNOTATION <- "config/sSDN_annotation.csv"

#-------------------------------------------------------------------------------
# Output locations (written by the scripts; also read by later steps)
#-------------------------------------------------------------------------------
PATHS <- list(
  adj_list         = file.path(OUT_DIR, "01_graph", "adj_list.csv"),
  sdn_features     = file.path(OUT_DIR, "02_SDN_GAT_input", "features_celltype.csv"),
  sdn_gat_prefix   = file.path(OUT_DIR, "GAT_SDN_output",
                               "GAT_SDN-128hidden-32output-2head-3layer-2sample-150epoch"),
  sdn_clusters_dir = file.path(OUT_DIR, "03_SDN_clusters"),
  sdn_labels       = file.path(OUT_DIR, "04_SDN_annotation", "cell_SDN_labels.csv"),
  ssdn_features    = file.path(OUT_DIR, "05_sSDN_GAT_input", "features_SDN.csv"),
  ssdn_gat_prefix  = file.path(OUT_DIR, "GAT_sSDN_output",
                               "GAT_sSDN-128hidden-32output-1head-4layer-2sample-150epoch"),
  ssdn_labels      = file.path(OUT_DIR, "06_sSDN", "cell_sSDN_labels.csv")
)

source("R/utils.R")
