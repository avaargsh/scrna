# =============================================================================
# Single-cell RNA-seq: PCA, Clustering and UMAP (Part 2)
# Generates: Fig.1c (PCA+Elbow), Fig.1d (UMAP)
# =============================================================================

library(Seurat)
library(ggplot2)
library(patchwork)
library(dplyr)

# Set paths (project-relative)
data_dir <- file.path("data", "GSE155960", "raw")
out_fig <- file.path("results", "figures")
out_data <- file.path("results", "data")

# Sample metadata
sample_info <- data.frame(
    file = c("GSM4717152_CD45N-L1.csv.gz", "GSM4717153_CD45N-L2.csv.gz", 
             "GSM4717154_CD45N-L3.csv.gz", "GSM4717155_CD45N-O1.csv.gz",
             "GSM4717156_CD45N-O2.csv.gz", "GSM4717157_CD45N-O3.csv.gz"),
    sample = c("L1", "L2", "L3", "O1", "O2", "O3"),
    group = c("lean", "lean", "lean", "obese", "obese", "obese"),
    stringsAsFactors = FALSE
)

cat("=== Loading and merging single-cell data ===\n")

# Load each sample
seurat_list <- list()
for (i in 1:nrow(sample_info)) {
    cat("Loading sample:", sample_info$sample[i], "\n")
    mat <- read.csv(gzfile(file.path(data_dir, sample_info$file[i])), 
                    row.names = 1, check.names = FALSE)
    mat <- as.matrix(mat)
    
    obj <- CreateSeuratObject(counts = mat, 
                               project = sample_info$sample[i],
                               min.cells = 3,
                               min.features = 200)
    obj$sample <- sample_info$sample[i]
    obj$group <- sample_info$group[i]
    
    seurat_list[[sample_info$sample[i]]] <- obj
    cat("  Cells:", ncol(obj), "Genes:", nrow(obj), "\n")
}

# Merge
cat("\nMerging samples...\n")
seurat <- merge(seurat_list[[1]], y = seurat_list[2:length(seurat_list)],
                add.cell.ids = sample_info$sample,
                project = "GSE155960")

# Clean up
rm(seurat_list, mat, obj)
gc()

# QC
cat("\n=== QC filtering ===\n")
seurat[["percent.mt"]] <- PercentageFeatureSet(seurat, pattern = "^MT-")
pre_qc <- ncol(seurat)

seurat <- subset(seurat, 
                 nFeature_RNA >= 200 & nFeature_RNA <= 4000 &
                 percent.mt < 15 &
                 nCount_RNA < 10000)
cat("Cells after QC:", ncol(seurat), "(removed", pre_qc - ncol(seurat), ")\n")

# Normalize
cat("\n=== Normalization ===\n")
seurat <- NormalizeData(seurat)
seurat <- FindVariableFeatures(seurat, selection.method = "vst", nfeatures = 3000)

# Scale only HVGs to save memory
cat("\n=== Scaling (HVG only) ===\n")
seurat <- ScaleData(seurat, features = VariableFeatures(seurat))

# PCA
cat("\n=== Running PCA ===\n")
seurat <- RunPCA(seurat, features = VariableFeatures(seurat), npcs = 50, verbose = FALSE)

# -----------------------------------------------------------------------------
# Fig.1c: PCA + Elbow plot
# -----------------------------------------------------------------------------
cat("\n=== Generating Fig.1c ===\n")

p_pca <- DimPlot(seurat, reduction = "pca", group.by = "sample", pt.size = 0.3) +
    ggtitle("PCA") +
    theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"))

p_elbow <- ElbowPlot(seurat, ndims = 50) +
    ggtitle("Elbow Plot") +
    theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold")) +
    geom_vline(xintercept = 20, linetype = "dashed", color = "red")

fig1c <- p_pca + p_elbow + plot_layout(widths = c(1.2, 1))
ggsave(file.path(out_fig, "Fig1c_PCA_Elbow.png"), fig1c, width = 14, height = 6, dpi = 300)
ggsave(file.path(out_fig, "Fig1c_PCA_Elbow.pdf"), fig1c, width = 14, height = 6)
cat("Saved Fig1c\n")

# Clustering and UMAP
cat("\n=== Clustering and UMAP ===\n")
n_pcs <- 20
seurat <- FindNeighbors(seurat, dims = 1:n_pcs, verbose = FALSE)
seurat <- FindClusters(seurat, resolution = 1, verbose = FALSE)
seurat <- RunUMAP(seurat, dims = 1:n_pcs, verbose = FALSE)

n_clusters <- length(unique(Idents(seurat)))
cat("Number of clusters:", n_clusters, "\n")

# -----------------------------------------------------------------------------
# Fig.1d: UMAP clustering
# -----------------------------------------------------------------------------
cat("\n=== Generating Fig.1d ===\n")

p_umap_cluster <- DimPlot(seurat, reduction = "umap", label = TRUE, label.size = 4, 
                           pt.size = 0.2) +
    ggtitle("UMAP Clustering") +
    theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"))

p_umap_group <- DimPlot(seurat, reduction = "umap", group.by = "group", pt.size = 0.2,
                        cols = c("lean" = "#2166AC", "obese" = "#B2182B")) +
    ggtitle("UMAP by Group") +
    theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"))

p_umap_sample <- DimPlot(seurat, reduction = "umap", group.by = "sample", pt.size = 0.2) +
    ggtitle("UMAP by Sample") +
    theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"))

fig1d <- (p_umap_cluster | p_umap_group) / p_umap_sample +
    plot_layout(heights = c(1, 1))

ggsave(file.path(out_fig, "Fig1d_UMAP_clustering.png"), fig1d, 
       width = 14, height = 12, dpi = 300)
ggsave(file.path(out_fig, "Fig1d_UMAP_clustering.pdf"), fig1d, 
       width = 14, height = 12)
cat("Saved Fig1d\n")

# Save Seurat object
cat("\n=== Saving Seurat object ===\n")
saveRDS(seurat, file.path(out_data, "GSE155960_seurat_processed.rds"))
cat("Saved to:", file.path(out_data, "GSE155960_seurat_processed.rds"), "\n")

# Summary
cat("\n=== Summary ===\n")
cat("Total cells:", ncol(seurat), "\n")
cat("Total genes:", nrow(seurat), "\n")
cat("Clusters:", n_clusters, "\n")
cat("PCs used:", n_pcs, "\n")
cat("\nFigures saved to:", out_fig, "\n")
cat("Done!\n")
