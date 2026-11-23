################################################################################
# Step 06 - Cluster the sSDN GAT embeddings into super-SDNs (sSDNs)
#
# Run after:  python gat/gatconv.py config/params_sSDN.json
#
# The 32-dimensional embeddings of all cells are z-scored, reduced by PCA
# (31 PCs) and clustered with Louvain (resolution 0.1; on the deposited SNN
# graph if SNN_DIR is set). Each cluster is
# characterised by (i) the SDN composition of its cells, (ii) its cell-type
# composition and (iii) its distribution across samples; clusters are named
# from config/sSDN_annotation.csv. Clusters with an empty name (HNF4a+
# epithelial cluster, single-sample cluster, very small cluster) are labelled
# "Unlabeled" and excluded from downstream analyses.
#
# Outputs (outputs/06_sSDN/):
#   cell_sSDN_labels.csv, sSDN_SDN_composition.csv,
#   sSDN_celltype_composition.csv, sSDN_sample_distribution.csv,
#   sSDN_seurat.rds, sSDN_GAT_training_loss.pdf
################################################################################
source("R/config.R")
suppressPackageStartupMessages(library(Seurat))

out_dir <- dirname(PATHS$ssdn_labels)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

cells  <- read_cell_table()
labels <- fread(PATHS$sdn_labels, colClasses = list(character = c("cell", "cluster")),
                na.strings = c("", "NA"))
gat    <- read_gat_outputs(PATHS$ssdn_gat_prefix)
emb    <- gat$embedding
cat("Embedding:", nrow(emb), "cells x", ncol(emb), "dims\n")

pdf(file.path(out_dir, "sSDN_GAT_training_loss.pdf"), 5, 4)
plot(gat$loss, type = "l", xlab = "epoch", ylab = "loss", main = "sSDN GAT")
dev.off()

meta <- merge(cells, labels[, .(cell, SDN)], by = "cell", all.x = TRUE)
meta <- as.data.frame(meta)
rownames(meta) <- meta$cell
meta <- meta[rownames(emb), ]

obj <- cluster_embeddings(emb, meta, resolution = SSDN_RESOLUTION, snn = read_snn("sSDN"))
saveRDS(obj, file.path(out_dir, "sSDN_seurat.rds"))

annot <- fread(SSDN_ANNOTATION, colClasses = list(character = "cluster"), na.strings = c("", "NA"))
res <- data.table(cell = rownames(emb), cluster = as.character(obj$seurat_clusters),
                  patient_id = meta$patient_id, SDN = meta$SDN, Level1 = meta$Level1)
res[, sSDN := annot$sSDN[match(cluster, annot$cluster)]]
res[is.na(sSDN) | sSDN == "", sSDN := "Unlabeled"]
fwrite(res[, .(cell, cluster, sSDN)], PATHS$ssdn_labels)

# cluster characterisation used for annotation
comp <- function(dt, col) {
  x <- dt[, .N, by = c("cluster", col)][, proportion := N / sum(N), by = cluster]
  x[order(as.numeric(cluster), -proportion)]
}
res[is.na(SDN), SDN := "NA"]
res[, Level1 := if (MERGE_TUMOR_SUBTYPES) merge_tumor(Level1) else Level1]
fwrite(comp(res, "SDN"),        file.path(out_dir, "sSDN_SDN_composition.csv"))
fwrite(comp(res, "Level1"),     file.path(out_dir, "sSDN_celltype_composition.csv"))
fwrite(comp(res, "patient_id"), file.path(out_dir, "sSDN_sample_distribution.csv"))

print(res[, .N, by = .(cluster, sSDN)][order(as.numeric(cluster))])
