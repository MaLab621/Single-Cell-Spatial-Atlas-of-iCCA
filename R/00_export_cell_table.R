################################################################################
# Step 00 - Export the annotated cell table used as input to the framework
#
# Input : annotated CODEX Seurat object (cell phenotyping; see manuscript
#         Methods "CODEX data quality control and cell clustering")
# Output: data/cells_tumor.csv  (cell, patient_id, x, y, Level0, Level1, Level2)
#
# Only needed by the authors to regenerate data/cells_tumor.csv; external users
# start from the deposited cell table.
################################################################################
source("R/config.R")
suppressPackageStartupMessages(library(Seurat))

SEURAT_RDS <- "path/to/tumor_all_annotated_cleaned.rds"   # edit

obj <- readRDS(SEURAT_RDS)
md  <- obj@meta.data
cells <- data.table(cell = as.character(md$cell), patient_id = md$patient_id,
                    x = md$x, y = md$y,
                    Level0 = md$Level0, Level1 = md$Level1, Level2 = md$Level2)
dir.create(dirname(CELL_TABLE), showWarnings = FALSE, recursive = TRUE)
fwrite(cells, CELL_TABLE)
cat("Exported", nrow(cells), "cells from", uniqueN(cells$patient_id), "samples\n")
