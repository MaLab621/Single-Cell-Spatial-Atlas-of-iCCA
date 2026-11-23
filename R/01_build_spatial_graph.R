################################################################################
# Step 01 - Build the cell-cell spatial graph (shared by the SDN and sSDN steps)
#
# For each sample, a Delaunay triangulation of cell centroids is computed with
# Giotto::createSpatialNetwork (Delaunay method, deldir backend). Edges longer
# than MAX_DIST_UM (40 um = 100 px) are removed. Each edge is written in both
# directions so the graph is undirected. Graphs are built per sample, so no
# edge connects cells from different samples; cell IDs are unique across
# samples, so the per-sample edge lists are simply concatenated.
#
# Note: Giotto's `k` argument only applies to kNN networks and has no effect on
# Delaunay networks, so it is omitted here. With a 40 um limit no cell had
# more than 17 neighbours (median 6).
#
# Output: outputs/01_graph/adj_list.csv  (from, to, distance [px], weight)
################################################################################
source("R/config.R")
suppressPackageStartupMessages(library(Giotto))   # published run: Giotto v1.1.2

cells <- read_cell_table()
cells <- cells[!patient_id %in% EXCLUDE_SAMPLES]
max_dist_px <- MAX_DIST_UM * PX_PER_UM

# Giotto stores the network in different slots depending on its version
get_network <- function(g) {
  net <- tryCatch(g@spatial_network$Delaunay_network$networkDT, error = function(e) NULL)
  if (is.null(net)) net <- g@spatial_network$cell$Delaunay_network@networkDT
  net
}

build_one <- function(pid) {
  cs <- cells[patient_id == pid]
  if (nrow(cs) < 3) return(NULL)
  # Giotto requires an expression matrix; only coordinates are used here
  expr <- Matrix::Matrix(matrix(1, nrow = 1, ncol = nrow(cs), dimnames = list("dummy", cs$cell)),
                         sparse = TRUE)
  locs <- data.frame(sdimx = cs$x, sdimy = cs$y)
  g <- createGiottoObject(raw_exprs = expr, spatial_locs = locs,
                          cell_metadata = data.frame(cell_ID = cs$cell))
  g <- createSpatialNetwork(gobject = g, method = "Delaunay",
                            delaunay_method = "deldir",
                            minimum_k = MIN_K,
                            maximum_distance_delaunay = max_dist_px)
  net <- as.data.table(get_network(g))[, .(from, to, distance, weight)]
  # undirected graph: add the reverse of every edge
  rbind(net, net[, .(from = to, to = from, distance, weight)])
}

pids <- unique(cells$patient_id)
adj  <- rbindlist(lapply(pids, function(p) { message(p); build_one(p) }))

dir.create(dirname(PATHS$adj_list), showWarnings = FALSE, recursive = TRUE)
fwrite(adj, PATHS$adj_list)

deg <- adj[, .N, by = from]$N
cat(sprintf("Samples: %d | cells: %d | cells with >=1 edge: %d | directed edges: %d\n",
            length(pids), nrow(cells), uniqueN(adj$from), nrow(adj)))
cat(sprintf("Degree: median %g, max %g | edge length (um): median %.1f, 95th pct %.1f\n",
            median(deg), max(deg), median(adj$distance) / PX_PER_UM,
            quantile(adj$distance, 0.95) / PX_PER_UM))
