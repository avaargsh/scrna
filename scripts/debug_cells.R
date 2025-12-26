library(Seurat)

out_data <- file.path("results", "data")
seurat <- readRDS(file.path(out_data, "GSE155960_seurat_processed.rds"))

cat("Original cell names (first 5):\n")
print(head(colnames(seurat), 5))

cat("\nCluster Idents (first 5):\n")
print(head(Idents(seurat), 5))

cat("\nIdents levels:\n")
print(levels(Idents(seurat)))

cat("\nMeta.data columns:\n")
print(colnames(seurat@meta.data))

cat("\nMeta.data row names (first 5):\n")
print(head(rownames(seurat@meta.data), 5))
