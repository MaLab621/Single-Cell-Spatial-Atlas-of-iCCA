################################################################################
# (Authors only) Export the SNN graphs of the published clustering runs so that
# steps 03 and 06 can reproduce the published cluster numbers exactly.
#
# Output: <SNN_OUT>/<lineage>_snn.rds and sSDN_snn.rds (sparse dgCMatrix,
#         dimnames = cell IDs). Deposit this folder with the GAT embeddings.
################################################################################
suppressPackageStartupMessages(library(Seurat))

RES <- "path/to/03.CCA_cleaned_updated/results"   # edit
SNN_OUT <- "published_snn"
dir.create(SNN_OUT, showWarnings = FALSE)

export <- function(rds, name) {
  o <- readRDS(rds)
  g <- o@graphs[[grep("_snn$", names(o@graphs), value = TRUE)[1]]]
  g <- as(g, "dgCMatrix")
  dimnames(g) <- lapply(dimnames(g), function(x) sub("^cell", "", x))
  saveRDS(g, file.path(SNN_OUT, paste0(name, "_snn.rds")))
  cat(name, ":", nrow(g), "cells,", length(g@x), "non-zero entries\n")
}

sdn_dir <- file.path(RES, "02b.Spatial_dynamic_network/02.Clustering_results/tumor_allCombTumor2_40um/res0.2")
for (lin in c("tumor", "endothelial", "fibroblasts", "lymphocytes", "myeloids"))
  export(file.path(sdn_dir, paste0("clustering_", lin), "seurat_obj.rds"), lin)

export(file.path(RES, "03.SuperSDN/02.Clustering_results/tumorSampsSDNfeatures/res0.1/seurat_obj.rds"), "sSDN")
