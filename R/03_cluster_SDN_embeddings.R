################################################################################
# Step 03 - Cluster the SDN GAT embeddings separately for each root-cell lineage
#
# Run after:  python gat/gatconv.py config/params_SDN.json
#
# For each lineage in SDN_LINEAGES (tumor/epithelial cells, TECs, fibroblasts,
# lymphocytes, myeloid cells), the 32-dimensional GAT embeddings of the cells
# of that lineage are z-scored per dimension, reduced by PCA (31 PCs), and
# clustered with Louvain community detection on a shared-nearest-neighbour
# graph (Seurat FindNeighbors k = 20, FindClusters resolution 0.2).
# If SNN_DIR is set (R/config.R), Louvain runs on the deposited SNN graphs,
# which reproduces the published clusters exactly.
#
# Output: outputs/03_SDN_clusters/<lineage>_clusters.csv (cell, lineage,
#         cluster, UMAP_1, UMAP_2) and <lineage>_seurat.rds
################################################################################
source("R/config.R")
suppressPackageStartupMessages(library(Seurat))

cells <- read_cell_table()
gat   <- read_gat_outputs(PATHS$sdn_gat_prefix)
emb   <- gat$embedding
cat("Embedding:", nrow(emb), "cells x", ncol(emb), "dims\n")

dir.create(PATHS$sdn_clusters_dir, showWarnings = FALSE, recursive = TRUE)
pdf(file.path(PATHS$sdn_clusters_dir, "SDN_GAT_training_loss.pdf"), 5, 4)
plot(gat$loss, type = "l", xlab = "epoch", ylab = "loss", main = "SDN GAT")
dev.off()

meta_all <- as.data.frame(cells)
rownames(meta_all) <- meta_all$cell

for (lin in names(SDN_LINEAGES)) {
  ids <- meta_all$cell[meta_all$Level0 %in% SDN_LINEAGES[[lin]]]
  ids <- intersect(rownames(emb), ids)          # keep embedding order
  message(sprintf("%s: %d cells", lin, length(ids)))

  obj <- cluster_embeddings(emb[ids, , drop = FALSE], meta_all[ids, ],
                            resolution = SDN_RESOLUTION, snn = read_snn(lin))
  umap <- Embeddings(obj, "umap")
  out <- data.table(cell = ids, lineage = lin,
                    cluster = as.character(obj$seurat_clusters[ids]),
                    UMAP_1 = umap[ids, 1], UMAP_2 = umap[ids, 2])
  fwrite(out, file.path(PATHS$sdn_clusters_dir, paste0(lin, "_clusters.csv")))
  saveRDS(obj, file.path(PATHS$sdn_clusters_dir, paste0(lin, "_seurat.rds")))
  print(table(out$cluster))
}
