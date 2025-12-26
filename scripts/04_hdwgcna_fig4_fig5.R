# =============================================================================
# hdWGCNA for key cells (Adipocytes) (Fig.4 & Fig.5)
# - Fig.4a: Soft-threshold selection (PlotSoftPowers)
# - Fig.4b: Dendrogram + modules (PlotDendrogram)
# - Fig.4c: Module eigengene UMAP (ModuleUMAPPlot)
# - Fig.4d: Hub gene expression heatmap (pheatmap)
# - Fig.4e: Module eigengene (hMEs) heatmap by group (lean vs obese)
# - Fig.4f: Module correlogram (ModuleCorrelogram)
# - Fig.5: GO/KEGG enrichment of hub genes (clusterProfiler)
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(pheatmap)
  library(hdWGCNA)
  library(WGCNA)
  library(clusterProfiler)
  library(org.Hs.eg.db)
})

# Avoid future globals export size errors (commonly triggered by ModuleUMAPPlot/Seurat helpers)
if (requireNamespace("future", quietly = TRUE)) {
  options(future.globals.maxSize = 2 * 1024^3) # 2 GiB
  future::plan("sequential")
}

# Windows HTTPS workaround (helps for KEGG REST calls)
if (.Platform$OS.type == "windows") {
  options(url.method = "wininet")
  options(download.file.method = "wininet")
}

# Set paths (project-relative)
out_fig <- file.path("results", "figures")
out_data <- file.path("results", "data")

dir.create(out_fig, recursive = TRUE, showWarnings = FALSE)
dir.create(out_data, recursive = TRUE, showWarnings = FALSE)

wgcna_name <- "Adipocytes"

cat("=== Loading annotated Seurat object ===\n")
seurat <- readRDS(file.path(out_data, "GSE155960_seurat_annotated.rds"))
cat("Cells:", ncol(seurat), "Genes:", nrow(seurat), "\n")

if (!all(c("cell_type", "group") %in% colnames(seurat@meta.data))) {
  stop("Missing required metadata columns: cell_type/group")
}

cat("\n=== Subsetting to Adipocytes ===\n")
seu <- subset(seurat, subset = cell_type == "Adipocytes")
cat("Adipocyte cells:", ncol(seu), "Genes:", nrow(seu), "\n")
if (ncol(seu) < 200) stop("Too few Adipocyte cells for hdWGCNA: ", ncol(seu))

# Ensure layers are joined (safe no-op if already joined)
if ("JoinLayers" %in% getNamespaceExports("SeuratObject")) {
  seu <- JoinLayers(seu)
}

# -----------------------------------------------------------------------------
# Setup and metacells
# -----------------------------------------------------------------------------
cat("\n=== SetupForWGCNA ===\n")
seu <- SetupForWGCNA(
  seurat_obj = seu,
  wgcna_name = wgcna_name,
  gene_select = "fraction",
  fraction = 0.05
)

# NOTE: In this environment (SeuratObject v5), hdWGCNA's metacell helpers may call
# GetAssayData(slot=...), which is defunct in Seurat v5.
# As a robust workaround, we run hdWGCNA directly on the single-cell expression matrix.

cat("\n=== SetDatExpr (no metacells) ===\n")
seu <- SetDatExpr(
  seurat_obj = seu,
  group.by = "cell_type",
  group_name = "Adipocytes",
  use_metacells = FALSE,
  assay = "RNA",
  layer = "data",
  wgcna_name = wgcna_name
)

# -----------------------------------------------------------------------------
# Soft-threshold selection
# -----------------------------------------------------------------------------
cat("\n=== TestSoftPowers ===\n")
seu <- TestSoftPowers(
  seurat_obj = seu,
  networkType = "signed",
  corFnc = "bicor",
  wgcna_name = wgcna_name
)

power_table <- GetPowerTable(seu, wgcna_name = wgcna_name)
write.csv(power_table, file.path(out_data, "Fig4a_softpower_table.csv"), row.names = FALSE)

# Choose soft power: first power with SFT.R.sq >= 0.8, otherwise max
selected_power <- NA
if (is.data.frame(power_table) && nrow(power_table) > 0) {
  col_r2 <- intersect(c("SFT.R.sq", "sft.R.sq", "SFT.R.sq.", "SFT_R_sq"), colnames(power_table))
  col_power <- intersect(c("Power", "power"), colnames(power_table))
  if (length(col_r2) == 1 && length(col_power) == 1) {
    r2 <- power_table[[col_r2]]
    pw <- power_table[[col_power]]
    ok <- which(!is.na(r2) & r2 >= 0.8)
    if (length(ok) > 0) {
      selected_power <- min(pw[ok])
    } else {
      selected_power <- pw[which.max(r2)]
    }
  }
}
if (is.na(selected_power)) {
  selected_power <- 6
  warning("Failed to infer selected_power from power table; defaulting to 6")
}
cat("Selected soft power:", selected_power, "\n")

p_soft <- PlotSoftPowers(seu, selected_power = selected_power, wgcna_name = wgcna_name)

ggsave(file.path(out_fig, "Fig4a_soft_threshold.png"), p_soft, width = 10, height = 6, dpi = 300)
ggsave(file.path(out_fig, "Fig4a_soft_threshold.pdf"), p_soft, width = 10, height = 6)

# -----------------------------------------------------------------------------
# Network construction
# -----------------------------------------------------------------------------
cat("\n=== ConstructNetwork ===\n")

# NOTE: hdWGCNA internally uses file.path(getwd(), tom_outdir, ...).
# On Windows, passing an absolute path like "C:/..." can result in duplicated paths.
# Use a project-relative path for tom_outdir.
tom_dir <- "results/data/TOM_Adipocytes"
dir.create(tom_dir, recursive = TRUE, showWarnings = FALSE)

# Always overwrite TOM to keep the run reproducible.
# (ConstructNetwork stops if a TOM file exists and overwrite_tom is FALSE.)
overwrite_tom <- TRUE

seu <- ConstructNetwork(
  seurat_obj = seu,
  soft_power = selected_power,
  tom_outdir = tom_dir,
  overwrite_tom = overwrite_tom,
  deepSplit = 4,
  minModuleSize = 50,
  mergeCutHeight = 0.2,
  wgcna_name = wgcna_name
)

# Fig.4b: dendrogram
pdf(file.path(out_fig, "Fig4b_dendrogram_modules.pdf"), width = 12, height = 6)
PlotDendrogram(seu, wgcna_name = wgcna_name, main = "hdWGCNA Dendrogram")
dev.off()

png(file.path(out_fig, "Fig4b_dendrogram_modules.png"), width = 3600, height = 1800, res = 300)
PlotDendrogram(seu, wgcna_name = wgcna_name, main = "hdWGCNA Dendrogram")
dev.off()

# -----------------------------------------------------------------------------
# Eigengenes, hubs, and module plots
# -----------------------------------------------------------------------------
cat("\n=== ModuleEigengenes ===\n")
seu <- ModuleEigengenes(seu, wgcna_name = wgcna_name)

cat("\n=== ModuleConnectivity ===\n")
seu <- ModuleConnectivity(seu, wgcna_name = wgcna_name)

cat("\n=== RunModuleUMAP ===\n")
seu <- RunModuleUMAP(seu, wgcna_name = wgcna_name)

cat("\n=== Fig4c: ModuleUMAPPlot ===\n")
p_umap <- ModuleUMAPPlot(seu, wgcna_name = wgcna_name)

ggsave(file.path(out_fig, "Fig4c_module_umap.png"), p_umap, width = 10, height = 8, dpi = 300)
ggsave(file.path(out_fig, "Fig4c_module_umap.pdf"), p_umap, width = 10, height = 8)

cat("\n=== Hub genes ===\n")
hubs <- GetHubGenes(seu, n_hubs = 25, wgcna_name = wgcna_name)
write.csv(hubs, file.path(out_data, "Fig4_hub_genes_top25_per_module.csv"), row.names = FALSE)

# Fig.4d: hub gene expression heatmap (average by cluster)
cat("\n=== Fig4d: Hub gene expression heatmap ===\n")

hub_gene_col <- intersect(c("gene", "gene_name", "Gene", "name"), colnames(hubs))
if (length(hub_gene_col) == 0) {
  warning("Could not find gene column in hub table; skipping Fig4d")
} else {
  hub_genes <- unique(as.character(hubs[[hub_gene_col[1]]]))
  hub_genes <- hub_genes[hub_genes %in% rownames(seu)]

  avg <- AverageExpression(seu, group.by = "seurat_clusters", assays = "RNA", layer = "data")$RNA
  avg <- as.matrix(avg)

  hub_genes <- hub_genes[hub_genes %in% rownames(avg)]
  mat <- avg[hub_genes, , drop = FALSE]

  png(file.path(out_fig, "Fig4d_hub_expression_heatmap.png"), width = 3000, height = 2400, res = 300)
  pheatmap(mat, scale = "row", show_rownames = FALSE, main = "Hub gene expression (avg by cluster)")
  dev.off()

  pdf(file.path(out_fig, "Fig4d_hub_expression_heatmap.pdf"), width = 10, height = 8)
  pheatmap(mat, scale = "row", show_rownames = FALSE, main = "Hub gene expression (avg by cluster)")
  dev.off()
}

# Fig.4e: module eigengene (hMEs) heatmap by group
cat("\n=== Fig4e: Module eigengene heatmap by group ===\n")

hme_cols <- grep("^hME", colnames(seu@meta.data), value = TRUE)
if (length(hme_cols) == 0) {
  warning("No hME columns found in metadata; skipping Fig4e")
} else {
  df_me <- seu@meta.data[, c("group", hme_cols), drop = FALSE]
  me_group <- df_me %>%
    group_by(group) %>%
    summarise(across(all_of(hme_cols), mean, na.rm = TRUE), .groups = "drop")

  rownames(me_group) <- me_group$group
  me_group$group <- NULL
  me_mat <- as.matrix(me_group)

  png(file.path(out_fig, "Fig4e_module_scores_by_group.png"), width = 2400, height = 1200, res = 300)
  pheatmap(me_mat, cluster_rows = FALSE, cluster_cols = TRUE, main = "Module eigengenes (mean by group)")
  dev.off()

  pdf(file.path(out_fig, "Fig4e_module_scores_by_group.pdf"), width = 10, height = 4)
  pheatmap(me_mat, cluster_rows = FALSE, cluster_cols = TRUE, main = "Module eigengenes (mean by group)")
  dev.off()
}

# Fig.4f: module correlogram
cat("\n=== Fig4f: Module correlogram ===\n")

pdf(file.path(out_fig, "Fig4f_module_correlogram.pdf"), width = 8, height = 8)
ModuleCorrelogram(seu, wgcna_name = wgcna_name)
dev.off()

png(file.path(out_fig, "Fig4f_module_correlogram.png"), width = 2400, height = 2400, res = 300)
ModuleCorrelogram(seu, wgcna_name = wgcna_name)
dev.off()

# Save hdWGCNA-enabled object
saveRDS(seu, file.path(out_data, "GSE155960_adipocytes_hdwgcna.rds"))

# -----------------------------------------------------------------------------
# Fig.5: Hub gene enrichment (GO/KEGG)
# -----------------------------------------------------------------------------
cat("\n=== Fig5: Hub gene enrichment (GO/KEGG) ===\n")

if (exists("hub_genes") && length(hub_genes) > 0) {
  genes_symbol <- hub_genes
  genes_symbol <- genes_symbol[!grepl("^ENSG", genes_symbol)]
  genes_symbol <- unique(genes_symbol)

  eg <- bitr(genes_symbol, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
  entrez <- unique(eg$ENTREZID)

  ego <- enrichGO(
    gene = entrez,
    OrgDb = org.Hs.eg.db,
    ont = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    qvalueCutoff = 0.05,
    readable = TRUE
  )

  ekegg <- tryCatch(
    enrichKEGG(
      gene = entrez,
      organism = "hsa",
      pvalueCutoff = 0.05
    ),
    error = function(e) {
      message("enrichKEGG (online) failed: ", conditionMessage(e))
      message("Retrying enrichKEGG with use_internal_data=TRUE...")
      tryCatch(
        enrichKEGG(
          gene = entrez,
          organism = "hsa",
          pvalueCutoff = 0.05,
          use_internal_data = TRUE
        ),
        error = function(e2) {
          warning("enrichKEGG failed: ", conditionMessage(e2))
          NULL
        }
      )
    }
  )

  saveRDS(ego, file.path(out_data, "Fig5_GO_enrichment.rds"))
  saveRDS(ekegg, file.path(out_data, "Fig5_KEGG_enrichment.rds"))

  p_go <- dotplot(ego, showCategory = 10) + ggtitle("GO BP enrichment (hub genes)")
  ggsave(file.path(out_fig, "Fig5_GO_dotplot.png"), p_go, width = 10, height = 6, dpi = 300)
  ggsave(file.path(out_fig, "Fig5_GO_dotplot.pdf"), p_go, width = 10, height = 6)

  if (!is.null(ekegg)) {
    p_kegg <- dotplot(ekegg, showCategory = 10) + ggtitle("KEGG enrichment (hub genes)")
    ggsave(file.path(out_fig, "Fig5_KEGG_dotplot.png"), p_kegg, width = 10, height = 6, dpi = 300)
    ggsave(file.path(out_fig, "Fig5_KEGG_dotplot.pdf"), p_kegg, width = 10, height = 6)
  } else {
    warning("KEGG enrichment returned NULL; skipping KEGG dotplot")
  }
} else {
  warning("No hub genes available for enrichment; skipping Fig5")
}

cat("\nDone!\n")
