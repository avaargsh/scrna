# =============================================================================
# Export inputs for CellChat (Seurat v5 compatible)
# - Writes sparse expression matrices + metadata for lean/obese so CellChat can run
#   in a separate R process without loading Seurat/SeuratObject together with CellChat.
# =============================================================================

suppressPackageStartupMessages({
  library(SeuratObject)
})

out_data <- "results/data"
dir.create(out_data, recursive = TRUE, showWarnings = FALSE)

cat("=== Loading annotated Seurat object ===\n")
seu_all <- readRDS(file.path(out_data, "GSE155960_seurat_annotated.rds"))

if (!all(c("group", "cell_type") %in% colnames(seu_all@meta.data))) {
  stop("Missing required metadata columns: group/cell_type")
}

# Ensure layers are joined (safe no-op if already joined)
if ("JoinLayers" %in% getNamespaceExports("SeuratObject")) {
  seu_all <- JoinLayers(seu_all)
}

meta_all <- seu_all@meta.data
cells_lean <- rownames(meta_all)[meta_all$group == "lean"]
cells_obese <- rownames(meta_all)[meta_all$group == "obese"]

cat("Cells total:", ncol(seu_all), "\n")
cat("Lean cells:", length(cells_lean), "Obese cells:", length(cells_obese), "\n")

cat("=== Extracting RNA data layer ===\n")
data_all <- GetAssayData(seu_all, assay = "RNA", layer = "data")

# Subset to groups
input_lean <- list(
  data = data_all[, cells_lean, drop = FALSE],
  meta = meta_all[cells_lean, , drop = FALSE]
)
input_obese <- list(
  data = data_all[, cells_obese, drop = FALSE],
  meta = meta_all[cells_obese, , drop = FALSE]
)

# Ensure meta rownames align to cell barcodes
rownames(input_lean$meta) <- colnames(input_lean$data)
rownames(input_obese$meta) <- colnames(input_obese$data)

saveRDS(input_lean, file.path(out_data, "CellChat_input_lean.rds"))
saveRDS(input_obese, file.path(out_data, "CellChat_input_obese.rds"))

cat("\nDone! Wrote:\n")
cat("- ", file.path(out_data, "CellChat_input_lean.rds"), "\n", sep = "")
cat("- ", file.path(out_data, "CellChat_input_obese.rds"), "\n", sep = "")
