################################################################################
# Step 02 - Node features for the SDN graph attention network
#
# Each cell is described by the concatenation of two one-hot vectors: its
# cell type (Level1, suffix "(1)") and its cell subtype (Level2, suffix "(2)").
# All tumor-cell subtypes are merged into "Tumor cells" so that the learned
# spatial structure is not driven by tumor-subtype differences.
# Published tumor run: 13 Level1 + 31 Level2 = 44 binary features.
#
# Output: outputs/02_SDN_GAT_input/features_celltype.csv
#         (first column = cell ID, then one column per feature)
################################################################################
source("R/config.R")

cells <- read_cell_table()
cells <- cells[!patient_id %in% EXCLUDE_SAMPLES]

lvl1 <- cells$Level1
lvl2 <- cells$Level2
if (MERGE_TUMOR_SUBTYPES) {
  lvl1 <- merge_tumor(lvl1)
  lvl2 <- merge_tumor(lvl2)
}

feat <- cbind(one_hot(lvl1, prefix = "(1)"), one_hot(lvl2, prefix = "(2)"))
feat <- data.table(cell = cells$cell, feat)

dir.create(dirname(PATHS$sdn_features), showWarnings = FALSE, recursive = TRUE)
fwrite(feat, PATHS$sdn_features)
cat(sprintf("Feature matrix: %d cells x %d features (%d Level1 + %d Level2)\n",
            nrow(feat), ncol(feat) - 1, uniqueN(lvl1), uniqueN(lvl2)))
