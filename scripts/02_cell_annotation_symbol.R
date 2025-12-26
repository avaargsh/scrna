# =============================================================================
# Cell Type Annotation for GSE155960
# Step 1: Convert ENSG IDs to Gene Symbols
# Step 2: Annotate cells based on known markers
# Generates: Fig.2 (Cell type UMAP + marker expression)
# =============================================================================

library(Seurat)
library(ggplot2)
library(patchwork)
library(dplyr)
library(AnnotationDbi)
library(org.Hs.eg.db)

# Set paths (project-relative)
out_fig <- file.path("results", "figures")
out_data <- file.path("results", "data")

# =============================================================================
# Load and convert gene IDs
# =============================================================================
cat("=== Loading Seurat object ===\n")
seurat <- readRDS(file.path(out_data, "GSE155960_seurat_processed.rds"))
cat("Cells:", ncol(seurat), "Genes:", nrow(seurat), "\n")

# Join layers for Seurat v5
cat("\nJoining layers...\n")
seurat <- JoinLayers(seurat)

# =============================================================================
# Create ENSG to Symbol mapping
# Using biomaRt or a pre-defined mapping
# =============================================================================
cat("\n=== Converting ENSG IDs to Gene Symbols ===\n")

# Convert ENSG feature names (optionally with version suffix like ENSG...\.1) -> Gene Symbols
# This converts ALL ENSG IDs in the Seurat object's RNA assay, not just a small marker list.
convert_features_ensg_to_symbol <- function(obj, assay = "RNA") {
    DefaultAssay(obj) <- assay

    features <- rownames(obj[[assay]])
    if (is.null(features) || length(features) == 0) {
        stop("No features found in assay: ", assay)
    }

    is_ensg <- grepl("^ENSG\\d{11}(\\.\\d+)?$", features)
    n_ensg <- sum(is_ensg)
    cat("Total genes in Seurat:", length(features), "\n")
    cat("ENSG-like features:", n_ensg, "\n")

    if (n_ensg == 0) {
        cat("No ENSG IDs detected; skipping conversion.\n")
        return(obj)
    }

    # Strip version suffix for mapping
    ensg_ids <- unique(sub("\\..*$", "", features[is_ensg]))

    # Map ENSG -> SYMBOL (human)
    symbol_map <- AnnotationDbi::mapIds(
        org.Hs.eg.db,
        keys = ensg_ids,
        keytype = "ENSEMBL",
        column = "SYMBOL",
        multiVals = "first"
    )

    new_names <- features
    base_ids <- sub("\\..*$", "", features[is_ensg])
    mapped <- unname(symbol_map[base_ids])

    # Use SYMBOL when available; otherwise keep ENSG base id
    new_names[is_ensg] <- ifelse(!is.na(mapped) & nzchar(mapped), mapped, base_ids)

    # Ensure unique feature names for Seurat (Seurat does not allow underscores in feature names)
    new_names_unique <- make.unique(new_names, sep = "-")

    # old->new mapping (for updating VariableFeatures)
    name_map <- setNames(new_names_unique, features)

    cat("Converted", sum(!is.na(mapped) & nzchar(mapped)), "/", n_ensg, "ENSG IDs to symbols (mapped)\n")
    cat("Renaming genes in Seurat object...\n")

    # Rebuild RNA assay while preserving layers (Seurat v5 Assay5)
    assay_obj <- obj[[assay]]
    layer_names <- Layers(assay_obj)

    if (!("counts" %in% layer_names)) {
        stop("No 'counts' layer found in assay ", assay, ". Found layers: ", paste(layer_names, collapse = ", "))
    }

    counts_mat <- GetAssayData(obj, assay = assay, layer = "counts")
    rownames(counts_mat) <- new_names_unique

    data_mat <- NULL
    if ("data" %in% layer_names) {
        data_mat <- GetAssayData(obj, assay = assay, layer = "data")
        rownames(data_mat) <- new_names_unique
    }

    new_assay <- CreateAssay5Object(counts = counts_mat, data = data_mat)

    other_layers <- setdiff(layer_names, c("counts", "data"))
    if (length(other_layers) > 0) {
        for (ly in other_layers) {
            m <- GetAssayData(obj, assay = assay, layer = ly)
            old_layer_features <- rownames(m)
            if (is.null(old_layer_features) || length(old_layer_features) == 0) {
                next
            }

            # Some layers may contain a subset of features (e.g., scale.data)
            new_layer_features <- unname(name_map[old_layer_features])
            na_idx <- is.na(new_layer_features)
            if (any(na_idx)) {
                new_layer_features[na_idx] <- old_layer_features[na_idx]
            }
            rownames(m) <- new_layer_features

            new_assay <- SetAssayData(new_assay, layer = ly, new.data = m)
        }
    }

    obj[[assay]] <- new_assay

    # Update variable features if they were set
    old_var_features <- VariableFeatures(obj)
    if (length(old_var_features) > 0) {
        new_var_features <- unname(name_map[old_var_features])
        new_var_features <- new_var_features[!is.na(new_var_features)]
        VariableFeatures(obj) <- new_var_features
    }

    gc()
    cat("Gene renaming complete\n")
    cat("Sample gene names:", paste(head(rownames(obj), 10), collapse = ", "), "\n")

    return(obj)
}

seurat <- convert_features_ensg_to_symbol(seurat, assay = "RNA")

# =============================================================================
# Define cell type markers (now using symbols)
# =============================================================================
cat("\n=== Defining cell type markers ===\n")

cell_markers <- list(
    Adipocytes = c("ADIPOQ", "LEP", "FABP4", "PLIN1", "LPL", "PPARG"),
    Preadipocytes = c("PDGFRA", "CD34", "THY1", "DLK1", "PDGFRB"),
    Endothelial = c("PECAM1", "VWF", "CDH5", "KDR"),
    Macrophages = c("CD68", "CD163", "CD14", "CCL2", "IL1B"),
    T_cells = c("CD3D", "CD3E", "CD4", "CD8A"),
    B_cells = c("CD79A", "CD79B", "MS4A1"),
    NK_cells = c("NKG7", "GNLY", "KLRD1"),
    Fibroblasts = c("COL1A1", "COL1A2", "DCN", "LUM"),
    SMC_Pericytes = c("ACTA2", "MYH11", "TAGLN", "RGS5"),
    Mast_cells = c("KIT", "TPSAB1")
)

# Check which markers are available
cat("\nMarker availability:\n")
all_markers <- unlist(cell_markers)
available_markers <- all_markers[all_markers %in% rownames(seurat)]
cat("Available:", length(available_markers), "of", length(all_markers), "\n")

for (ct in names(cell_markers)) {
    avail <- sum(cell_markers[[ct]] %in% rownames(seurat))
    cat("  ", ct, ":", avail, "/", length(cell_markers[[ct]]), "\n")
}

# =============================================================================
# Find cluster markers
# =============================================================================
cat("\n=== Finding cluster markers ===\n")

markers <- FindAllMarkers(seurat, 
                          only.pos = TRUE,
                          min.pct = 0.25, 
                          logfc.threshold = 0.25,
                          verbose = TRUE)

cat("Total markers found:", nrow(markers), "\n")
write.csv(markers, file.path(out_data, "cluster_markers_symbols.csv"), row.names = FALSE)

# Show top markers
if (nrow(markers) > 0) {
    cat("\nTop 5 markers per cluster:\n")
    top5 <- markers %>%
        group_by(cluster) %>%
        slice_max(n = 5, order_by = avg_log2FC) %>%
        ungroup()
    
    for (cl in sort(unique(top5$cluster))) {
        genes <- top5 %>% filter(cluster == cl) %>% pull(gene)
        cat("Cluster", cl, ":", paste(genes, collapse = ", "), "\n")
    }
}

# =============================================================================
# Calculate cell type scores and annotate
# =============================================================================
cat("\n=== Annotating clusters ===\n")

# Get average expression
avg_exp <- AverageExpression(seurat, assays = "RNA", layer = "data")$RNA
avg_exp <- as.matrix(avg_exp)

# Calculate scores
cluster_names <- colnames(avg_exp)
celltypes <- names(cell_markers)

score_matrix <- matrix(0, nrow = length(cluster_names), ncol = length(celltypes),
                       dimnames = list(cluster_names, celltypes))

for (ct in celltypes) {
    ct_genes <- cell_markers[[ct]]
    ct_genes <- ct_genes[ct_genes %in% rownames(avg_exp)]
    if (length(ct_genes) > 0) {
        score_matrix[, ct] <- colMeans(avg_exp[ct_genes, , drop = FALSE])
    }
}

cat("\nCell type scores:\n")
print(round(score_matrix, 2))

# Assign cell types
cluster_annotation <- apply(score_matrix, 1, function(x) {
    if (max(x) > 0.2) {
        names(which.max(x))
    } else {
        "Unknown"
    }
})

# Map to Seurat cluster IDs
seurat_clusters <- levels(Idents(seurat))
if (is.null(seurat_clusters)) {
    seurat_clusters <- as.character(sort(unique(as.numeric(as.character(Idents(seurat))))))
}

final_annotation <- setNames(rep("Unknown", length(seurat_clusters)), seurat_clusters)
for (cl in names(cluster_annotation)) {
    cl_clean <- gsub("^g", "", cl)
    if (cl_clean %in% names(final_annotation)) {
        final_annotation[cl_clean] <- cluster_annotation[cl]
    }
}

cat("\n=== Cluster annotations ===\n")
for (cl in names(final_annotation)) {
    cat("Cluster", cl, "->", final_annotation[cl], "\n")
}

# Apply to Seurat (ensure vector has no cluster-name names; Seurat expects names=cell barcodes)
seurat$cell_type <- unname(final_annotation[as.character(Idents(seurat))])

# Fix any NAs
if (any(is.na(seurat$cell_type))) {
    seurat$cell_type[is.na(seurat$cell_type)] <- "Unknown"
}

cat("\n=== Cell type distribution ===\n")
print(table(seurat$cell_type))

# =============================================================================
# Generate Fig.2
# =============================================================================
cat("\n=== Generating Fig.2 ===\n")

# Fig.2a: UMAP by cell type
p_celltype <- DimPlot(seurat, reduction = "umap", group.by = "cell_type", 
                       label = TRUE, label.size = 4, pt.size = 0.3, repel = TRUE) +
    ggtitle("Cell Type Annotation") +
    theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"))

# Fig.2b: UMAP by cluster
p_cluster <- DimPlot(seurat, reduction = "umap", label = TRUE, 
                      label.size = 4, pt.size = 0.3) +
    ggtitle("Original Clusters") +
    theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"))

# Fig.2c: Dotplot of markers
plot_markers <- available_markers[1:min(20, length(available_markers))]
if (length(plot_markers) > 0) {
    p_dotplot <- DotPlot(seurat, features = plot_markers, group.by = "cell_type") +
        RotatedAxis() +
        ggtitle("Marker Gene Expression") +
        theme(plot.title = element_text(hjust = 0.5, size = 12, face = "bold"),
              axis.text.x = element_text(size = 8))
}

# Fig.2d: Feature plots
feature_markers <- c("ADIPOQ", "FABP4", "PECAM1", "CD68")
feature_markers <- feature_markers[feature_markers %in% rownames(seurat)]
if (length(feature_markers) >= 4) {
    p_features <- FeaturePlot(seurat, features = feature_markers[1:4], ncol = 2, pt.size = 0.2)
} else {
    p_features <- FeaturePlot(seurat, features = head(VariableFeatures(seurat), 4), 
                               ncol = 2, pt.size = 0.2)
}

# Combine
fig2 <- (p_celltype | p_cluster) / p_dotplot / p_features +
    plot_layout(heights = c(1, 0.8, 1))

ggsave(file.path(out_fig, "Fig2_cell_annotation.png"), fig2, 
       width = 16, height = 18, dpi = 300)
ggsave(file.path(out_fig, "Fig2_cell_annotation.pdf"), fig2, 
       width = 16, height = 18)

# Save individual panels
ggsave(file.path(out_fig, "Fig2a_UMAP_celltype.png"), p_celltype, 
       width = 10, height = 8, dpi = 300)
ggsave(file.path(out_fig, "Fig2a_UMAP_celltype.pdf"), p_celltype, 
       width = 10, height = 8)

cat("Saved Fig2\n")

# =============================================================================
# Save results
# =============================================================================
cat("\n=== Saving results ===\n")
saveRDS(seurat, file.path(out_data, "GSE155960_seurat_annotated.rds"))

annotation_df <- data.frame(
    cluster = names(final_annotation),
    cell_type = final_annotation,
    stringsAsFactors = FALSE
)
write.csv(annotation_df, file.path(out_data, "cluster_cell_type_annotation.csv"), row.names = FALSE)

cat("\n=== Summary ===\n")
cat("Total cells:", ncol(seurat), "\n")
cat("Cell types:\n")
print(sort(table(seurat$cell_type), decreasing = TRUE))
cat("\nDone!\n")
