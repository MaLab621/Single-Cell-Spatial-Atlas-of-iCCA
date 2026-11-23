################################################################################
# Step 05 - Node features for the sSDN graph attention network
#
# The sSDN GAT uses the same spatial graph as the SDN step, but each cell is
# now described by a one-hot encoding of its SDN label instead of its cell
# type. Cells without an SDN (Other immune cells / Unknown) get a separate
# "SDN_NA" indicator. Cells from removed SDN clusters are excluded from the
# graph, and so are cells left without any edge.
# Published run: 42 SDNs + SDN_NA = 43 features, 534,696 cells.
#
# Output: outputs/05_sSDN_GAT_input/features_SDN.csv
################################################################################
source("R/config.R")

labels <- fread(PATHS$sdn_labels, colClasses = list(character = c("cell", "cluster")),
                na.strings = c("", "NA"))
adj    <- fread(PATHS$adj_list, colClasses = list(character = c("from", "to")))

keep  <- labels[status != "removed_cluster"]
adj_k <- adj[from %in% keep$cell & to %in% keep$cell]
keep  <- keep[cell %in% adj_k$from]                 # drop cells without edges

sdn  <- ifelse(is.na(keep$SDN), "NA", keep$SDN)
feat <- data.table(cell = keep$cell, one_hot(sdn, prefix = "SDN_"))

dir.create(dirname(PATHS$ssdn_features), showWarnings = FALSE, recursive = TRUE)
fwrite(feat, PATHS$ssdn_features)
cat(sprintf("sSDN feature matrix: %d cells x %d features | edges among kept cells: %d\n",
            nrow(feat), ncol(feat) - 1, nrow(adj_k)))
