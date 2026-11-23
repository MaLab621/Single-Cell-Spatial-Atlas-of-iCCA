################################################################################
# Helper functions shared by the SDN / sSDN scripts
################################################################################

#' Read the cell table and check required columns
read_cell_table <- function(path = CELL_TABLE) {
  cells <- fread(path)
  need <- c("cell", "patient_id", "x", "y", "Level0", "Level1", "Level2")
  miss <- setdiff(need, colnames(cells))
  if (length(miss)) stop("Cell table is missing columns: ", paste(miss, collapse = ", "))
  cells[, cell := as.character(cell)]
  if (anyDuplicated(cells$cell)) stop("Cell IDs must be unique across samples")
  cells
}

#' Merge all tumor-cell subtypes into "Tumor cells"
merge_tumor <- function(x) {
  x[grepl("Tumor cells", x)] <- "Tumor cells"
  x
}

#' One-hot encode a character vector; column names are "<prefix><level>"
one_hot <- function(x, prefix = "", levels = sort(unique(x))) {
  m <- matrix(0L, nrow = length(x), ncol = length(levels),
              dimnames = list(NULL, paste0(prefix, levels)))
  m[cbind(seq_along(x), match(x, levels))] <- 1L
  m
}

#' Read GAT outputs written by gat/gatconv.py
#' Returns a cells x 32 embedding matrix with cell IDs as row names, and the loss
read_gat_outputs <- function(prefix) {
  emb <- as.matrix(fread(paste0(prefix, "-embedding-bayes1.csv"), header = FALSE))
  ids <- fread(paste0(prefix, "-barcodes.csv"), header = FALSE, colClasses = "character")$V1
  # older runs wrote numeric IDs in scientific notation
  ids <- format(as.numeric(ids), scientific = FALSE, trim = TRUE)
  stopifnot(nrow(emb) == length(ids))
  rownames(emb) <- ids
  colnames(emb) <- paste0("GAT_", seq_len(ncol(emb)))
  loss <- fread(paste0(prefix, "-loss.csv"), header = FALSE)$V1
  list(embedding = emb, loss = loss)
}

#' Cluster GAT embeddings as in the publication (Seurat 5.0.1 defaults):
#' ScaleData (z-score each embedding dimension, clip at 10) -> PCA (irlba,
#' seed 42) -> k = 20 shared-nearest-neighbour graph on the first `n_pcs` PCs
#' (approximate nearest neighbours with Annoy, 50 trees, prune 1/15) ->
#' Louvain clustering (resolution, 10 random starts, seed 0) -> UMAP.
#'
#' The Annoy neighbour search is deterministic on a given machine, but the
#' graph it builds can differ slightly between RcppAnnoy versions and
#' platforms, which shifts cluster boundaries. To reproduce the published
#' labels exactly, pass the deposited SNN graph as `snn` (a sparse cells x
#' cells matrix with cell IDs as dimnames): Louvain is then run on that graph.
cluster_embeddings <- function(emb, meta, resolution, n_pcs = N_PCS, run_umap = TRUE,
                               snn = NULL, nn_method = "annoy") {
  suppressPackageStartupMessages(library(Seurat))
  obj <- CreateSeuratObject(counts = t(emb), meta.data = meta, assay = "GAT")
  obj <- SetAssayData(obj, layer = "data", new.data = GetAssayData(obj, layer = "counts"))
  VariableFeatures(obj) <- rownames(obj)
  obj <- ScaleData(obj, verbose = FALSE)
  # 32 embedding dimensions -> Seurat/irlba returns at most 31 PCs
  obj <- RunPCA(obj, npcs = min(50, ncol(emb) - 1), verbose = FALSE)
  if (is.null(snn)) {
    obj <- FindNeighbors(obj, reduction = "pca", dims = 1:n_pcs, k.param = 20,
                         nn.method = nn_method, n.trees = 50, verbose = FALSE)
    graph <- "GAT_snn"
  } else {
    snn <- snn[colnames(obj), colnames(obj)]
    obj[["published_snn"]] <- as.Graph(snn)
    graph <- "published_snn"
  }
  obj <- FindClusters(obj, graph.name = graph, resolution = resolution,
                      algorithm = 1, n.start = 10, random.seed = 0, verbose = FALSE)
  if (run_umap) obj <- RunUMAP(obj, dims = 1:n_pcs, verbose = FALSE)
  obj
}

#' Read a deposited SNN graph if SNN_DIR is set and the file exists
read_snn <- function(name) {
  if (!exists("SNN_DIR") || is.na(SNN_DIR) || SNN_DIR == "") return(NULL)
  f <- file.path(SNN_DIR, paste0(name, "_snn.rds"))
  if (!file.exists(f)) { message("No deposited SNN graph for ", name); return(NULL) }
  message("Using deposited SNN graph: ", f)
  readRDS(f)
}

#' Neighbour cell-type composition of each cluster, from the 1-hop graph.
#' For every root cell in a cluster, its immediate (1-hop) neighbours are
#' counted by cell type (root cells themselves are not counted). Proportions
#' are normalised within cluster; z-scores are computed per neighbour cell type
#' across clusters (the "column z-score" used for annotation).
neighbor_composition <- function(adj, cluster_of, celltype_of) {
  e <- adj[from %in% names(cluster_of)]
  e[, cluster := cluster_of[from]]
  e[, nbr_type := celltype_of[to]]
  comp <- e[, .(count = .N), by = .(cluster, nbr_type)]
  comp <- tidyr::complete(comp, cluster, nbr_type, fill = list(count = 0)) %>% as.data.table()
  comp[, proportion := count / sum(count), by = cluster]
  comp[, z_proportion := (proportion - mean(proportion)) / sd(proportion), by = nbr_type]
  comp[order(cluster, nbr_type)]
}

#' Adjusted Rand index (used only for the reproducibility checks)
ari <- function(a, b) {
  tab <- table(a, b); n <- sum(tab)
  c2 <- function(x) sum(choose(x, 2))
  s_ij <- c2(tab); s_a <- c2(rowSums(tab)); s_b <- c2(colSums(tab))
  exp_ <- s_a * s_b / choose(n, 2)
  (s_ij - exp_) / ((s_a + s_b) / 2 - exp_)
}
