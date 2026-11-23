################################################################################
# Step 04 - Characterise and name SDN clusters by their 1-hop neighbourhoods
#
# For every cluster from step 03, all edges from its root cells to their
# immediate (1-hop) neighbours in the spatial graph are collected, and the
# neighbours are tallied by cell subtype (Level2; tumor subtypes merged). Root
# cells are not counted, only their neighbours. Proportions are normalised
# within each cluster and z-scored per neighbour subtype across the clusters
# of a lineage. Clusters are named from this table (config/SDN_annotation.csv
# holds the published names; clusters with an empty name were removed).
#
# Outputs (outputs/04_SDN_annotation/):
#   <lineage>_neighbor_composition.csv   cluster x neighbour subtype table
#   <lineage>_neighbor_composition.pdf   dot heatmap (size = proportion,
#                                        colour = z-score)
#   cell_SDN_labels.csv                  cell, lineage, cluster, SDN, status
#     status: "labeled"          cell has an SDN
#             "removed_cluster"  cell is in a removed cluster (excluded from
#                                the sSDN graph, as in the published analysis)
#             "no_lineage"       Level0 not in SDN_LINEAGES (Other immune /
#                                Unknown); kept in the sSDN graph with SDN = NA
################################################################################
source("R/config.R")
suppressPackageStartupMessages(library(ggplot2))

out_dir <- dirname(PATHS$sdn_labels)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

cells <- read_cell_table()
cells <- cells[!patient_id %in% EXCLUDE_SAMPLES]
adj   <- fread(PATHS$adj_list, colClasses = list(character = c("from", "to")))
nbr_type <- setNames(cells$Level2, cells$cell)
if (MERGE_TUMOR_SUBTYPES) nbr_type[] <- merge_tumor(nbr_type)

annot <- fread(SDN_ANNOTATION, colClasses = list(character = "cluster"), na.strings = c("", "NA"))

labels <- list()
for (lin in names(SDN_LINEAGES)) {
  cl <- fread(file.path(PATHS$sdn_clusters_dir, paste0(lin, "_clusters.csv")),
              colClasses = list(character = c("cell", "cluster")))
  cluster_of <- setNames(cl$cluster, cl$cell)

  comp <- neighbor_composition(adj, cluster_of, nbr_type)
  fwrite(comp, file.path(out_dir, paste0(lin, "_neighbor_composition.csv")))

  p <- ggplot(comp, aes(nbr_type, factor(cluster, levels = rev(sort(as.numeric(unique(cluster))))),
                        size = proportion, fill = z_proportion)) +
    geom_point(shape = 21, stroke = 0.2) +
    scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0,
                         name = "Column z-score") +
    scale_size(range = c(0.1, 5), name = "Proportion") +
    labs(x = "Neighbour cell subtype (1-hop)", y = "Cluster", title = paste("SDN -", lin)) +
    theme_minimal() + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.3))
  ggsave(file.path(out_dir, paste0(lin, "_neighbor_composition.pdf")), p, width = 12, height = 6)

  a <- annot[lineage == lin]
  cl[, SDN := a$SDN[match(cluster, a$cluster)]]
  cl[, status := ifelse(is.na(SDN) | SDN == "", "removed_cluster", "labeled")]
  cl[status != "labeled", SDN := NA_character_]
  labels[[lin]] <- cl[, .(cell, lineage, cluster, SDN, status)]
}
labels <- rbindlist(labels)

other <- cells[!cell %in% labels$cell, .(cell, lineage = NA_character_, cluster = NA_character_,
                                         SDN = NA_character_, status = "no_lineage")]
labels <- rbind(labels, other)
fwrite(labels, PATHS$sdn_labels)

cat("SDNs:", uniqueN(na.omit(labels$SDN)), "\n")
print(labels[, .N, by = status])
