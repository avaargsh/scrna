# =============================================================================
# Single-cell RNA-seq Data Processing for GSE155960
# Generates: Fig.1a (QC before/after), Fig.1b (HVG), Fig.1c (PCA+Elbow), Fig.1d (UMAP)
# =============================================================================

library(Seurat)
library(ggplot2)
library(patchwork)
library(dplyr)
library(cowplot)

# Set paths (project-relative for portability)
data_dir <- "data/GSE155960/raw"
out_fig <- "results/figures"
out_data <- "results/data"

# Create output dirs if needed
dir.create(out_fig, recursive = TRUE, showWarnings = FALSE)
dir.create(out_data, recursive = TRUE, showWarnings = FALSE)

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
    
    # Create Seurat object
    obj <- CreateSeuratObject(counts = mat, 
                               project = sample_info$sample[i],
                               min.cells = 3,    # genes in >3 cells
                               min.features = 200)
    obj$sample <- sample_info$sample[i]
    obj$group <- sample_info$group[i]
    
    seurat_list[[sample_info$sample[i]]] <- obj
    cat("  Cells:", ncol(obj), "Genes:", nrow(obj), "\n")
}

# Merge all samples
cat("\nMerging samples...\n")
seurat <- merge(seurat_list[[1]], y = seurat_list[2:length(seurat_list)],
                add.cell.ids = sample_info$sample,
                project = "GSE155960")

cat("Total cells after merge:", ncol(seurat), "\n")
cat("Total genes:", nrow(seurat), "\n")

# Calculate QC metrics
cat("\n=== QC metrics ===\n")
seurat[["percent.mt"]] <- PercentageFeatureSet(seurat, pattern = "^MT-")

# Store pre-QC stats
pre_qc_cells <- ncol(seurat)
pre_qc_stats <- data.frame(
    nFeature = seurat$nFeature_RNA,
    nCount = seurat$nCount_RNA,
    percent_mt = seurat$percent.mt
)

# -----------------------------------------------------------------------------
# Fig.1a: QC visualization (before and after filtering)
# -----------------------------------------------------------------------------
cat("\n=== Generating Fig.1a: QC plots ===\n")

# Before QC plots
p1_pre <- VlnPlot(seurat, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), 
                  group.by = "sample", pt.size = 0, ncol = 3) +
    plot_annotation(title = "Before QC")

# Apply QC filters as per requirements:
# - nFeature: 200-4000
# - percent.mt: <15%
# - nCount: <10000
seurat_qc <- subset(seurat, 
                    nFeature_RNA >= 200 & nFeature_RNA <= 4000 &
                    percent.mt < 15 &
                    nCount_RNA < 10000)

post_qc_cells <- ncol(seurat_qc)
cat("Cells after QC:", post_qc_cells, "(removed", pre_qc_cells - post_qc_cells, ")\n")

# After QC plots
p1_post <- VlnPlot(seurat_qc, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), 
                   group.by = "sample", pt.size = 0, ncol = 3) +
    plot_annotation(title = "After QC")

# Combine before/after
fig1a <- p1_pre / p1_post
ggsave(file.path(out_fig, "Fig1a_QC_before_after.png"), fig1a, 
       width = 14, height = 10, dpi = 300)
ggsave(file.path(out_fig, "Fig1a_QC_before_after.pdf"), fig1a, 
       width = 14, height = 10)
cat("Saved Fig1a\n")

# Continue with QC-filtered data
seurat <- seurat_qc
rm(seurat_qc)

# -----------------------------------------------------------------------------
# Normalization and HVG detection
# -----------------------------------------------------------------------------
cat("\n=== Normalization and HVG detection ===\n")
seurat <- NormalizeData(seurat, normalization.method = "LogNormalize", scale.factor = 10000)
seurat <- FindVariableFeatures(seurat, selection.method = "vst", nfeatures = 3000)

top10_hvg <- head(VariableFeatures(seurat), 10)
cat("Top 10 variable genes:", paste(top10_hvg, collapse = ", "), "\n")

# -----------------------------------------------------------------------------
# Fig.1b: Variable features plot
# -----------------------------------------------------------------------------
cat("\n=== Generating Fig.1b: HVG plot ===\n")
p_hvg1 <- VariableFeaturePlot(seurat)
p_hvg2 <- LabelPoints(plot = p_hvg1, points = top10_hvg, repel = TRUE, xnudge = 0, ynudge = 0)

fig1b <- p_hvg2 + 
    ggtitle("Top 3000 Highly Variable Genes") +
    theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"))

ggsave(file.path(out_fig, "Fig1b_HVG.png"), fig1b, width = 10, height = 7, dpi = 300)
ggsave(file.path(out_fig, "Fig1b_HVG.pdf"), fig1b, width = 10, height = 7)
cat("Saved Fig1b\n")

# -----------------------------------------------------------------------------
# Scaling and PCA
# -----------------------------------------------------------------------------
cat("\n=== Scaling and PCA ===\n")
seurat <- ScaleData(seurat, features = rownames(seurat))
seurat <- RunPCA(seurat, features = VariableFeatures(seurat), npcs = 50)

# -----------------------------------------------------------------------------
# Fig.1c: PCA + Elbow plot
# -----------------------------------------------------------------------------
cat("\n=== Generating Fig.1c: PCA + Elbow plot ===\n")

# PCA plot colored by sample
p_pca <- DimPlot(seurat, reduction = "pca", group.by = "sample", pt.size = 0.5) +
    ggtitle("PCA") +
    theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"))

# Elbow plot
p_elbow <- ElbowPlot(seurat, ndims = 50) +
    ggtitle("Elbow Plot") +
    theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold")) +
    geom_vline(xintercept = 20, linetype = "dashed", color = "red")

fig1c <- p_pca + p_elbow + plot_layout(widths = c(1.2, 1))
ggsave(file.path(out_fig, "Fig1c_PCA_Elbow.png"), fig1c, width = 14, height = 6, dpi = 300)
ggsave(file.path(out_fig, "Fig1c_PCA_Elbow.pdf"), fig1c, width = 14, height = 6)
cat("Saved Fig1c\n")

# -----------------------------------------------------------------------------
# Clustering and UMAP
# -----------------------------------------------------------------------------
cat("\n=== Clustering and UMAP ===\n")

# Use top 20 PCs based on elbow plot
n_pcs <- 20
seurat <- FindNeighbors(seurat, dims = 1:n_pcs)
seurat <- FindClusters(seurat, resolution = 1)
seurat <- RunUMAP(seurat, dims = 1:n_pcs)

n_clusters <- length(unique(Idents(seurat)))
cat("Number of clusters (resolution=1):", n_clusters, "\n")

# -----------------------------------------------------------------------------
# Fig.1d: UMAP clustering
# -----------------------------------------------------------------------------
cat("\n=== Generating Fig.1d: UMAP clustering ===\n")

# UMAP by cluster
p_umap_cluster <- DimPlot(seurat, reduction = "umap", label = TRUE, label.size = 4, 
                           pt.size = 0.3) +
    ggtitle("UMAP Clustering") +
    theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"))

# UMAP by group (obese vs lean)
p_umap_group <- DimPlot(seurat, reduction = "umap", group.by = "group", pt.size = 0.3,
                        cols = c("lean" = "#2166AC", "obese" = "#B2182B")) +
    ggtitle("UMAP by Group") +
    theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"))

# UMAP by sample
p_umap_sample <- DimPlot(seurat, reduction = "umap", group.by = "sample", pt.size = 0.3) +
    ggtitle("UMAP by Sample") +
    theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"))

fig1d <- (p_umap_cluster | p_umap_group) / p_umap_sample +
    plot_layout(heights = c(1, 1))

ggsave(file.path(out_fig, "Fig1d_UMAP_clustering.png"), fig1d, 
       width = 14, height = 12, dpi = 300)
ggsave(file.path(out_fig, "Fig1d_UMAP_clustering.pdf"), fig1d, 
       width = 14, height = 12)
cat("Saved Fig1d\n")

# -----------------------------------------------------------------------------
# Save processed Seurat object
# -----------------------------------------------------------------------------
cat("\n=== Saving Seurat object ===\n")
saveRDS(seurat, file.path(out_data, "GSE155960_seurat_processed.rds"))
cat("Saved Seurat object to:", file.path(out_data, "GSE155960_seurat_processed.rds"), "\n")

# Summary
cat("\n=== Summary ===\n")
cat("Pre-QC cells:", pre_qc_cells, "\n")
cat("Post-QC cells:", ncol(seurat), "\n")
cat("Genes:", nrow(seurat), "\n")
cat("HVGs:", length(VariableFeatures(seurat)), "\n")
cat("PCs used:", n_pcs, "\n")
cat("Clusters:", n_clusters, "\n")
cat("\nFigures saved to:", out_fig, "\n")
cat("Done!\n")
