# =============================================================================
# CellChat (GSE155960) (Fig.6 & Table 1)
# - Fig.6a: Communication network (lean vs obese) (circle/circos style)
# - Fig.6b: Differential interactions (obese - lean)
# - Fig.6c: Ligand–receptor bubble plot focusing on Adipocytes (lean & obese)
# - Table 1: Pairwise communication statistics (count/weight, lean vs obese)
# =============================================================================

suppressPackageStartupMessages({
  # NOTE: On Windows, loading Seurat together with igraph/CellChat can trigger
  # mingw pseudo-relocation runtime failures (DLL conflicts). We only need
  # SeuratObject here to read the Seurat object and extract assay data.
  library(SeuratObject)
  library(CellChat)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

# Avoid future globals export issues + keep execution deterministic
if (requireNamespace("future", quietly = TRUE)) {
  options(future.globals.maxSize = 2 * 1024^3) # 2 GiB
  future::plan("sequential")
}

# Windows HTTPS workaround (sometimes needed for KEGG/other HTTPS; safe here)
if (.Platform$OS.type == "windows") {
  options(url.method = "wininet")
  options(download.file.method = "wininet")
}

out_fig <- "results/figures"
out_data <- "results/data"
dir.create(out_fig, recursive = TRUE, showWarnings = FALSE)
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

cat("Cells:", ncol(seu_all), "Genes:", nrow(seu_all), "\n")

# -----------------------------------------------------------------------------
# Helper: run CellChat from matrix + metadata (Seurat v5 layer-compatible)
# -----------------------------------------------------------------------------
run_cellchat_from_inputs <- function(data.input, meta, label) {
  cat("\n=== CellChat for ", label, " ===\n", sep = "")

  meta$cell_type <- as.character(meta$cell_type)

  cellchat <- createCellChat(
    object = data.input,
    meta = meta,
    group.by = "cell_type",
    datatype = "RNA",
    do.sparse = TRUE
  )

  # Human database
  cellchat@DB <- CellChatDB.human

  # Subset signaling genes and identify overexpressed genes/interactions
  cellchat <- subsetData(cellchat)

  # NOTE: On Windows (and/or with sparse matrices), computeCommunProb can fail inside
  # aggregate() when operating on sparse matrices. Converting to a standard matrix
  # is usually fast at this size and avoids "no rows to aggregate" errors.
  cellchat@data.signaling <- as.matrix(cellchat@data.signaling)

  cellchat <- identifyOverExpressedGenes(cellchat)
  cellchat <- identifyOverExpressedInteractions(cellchat)

  # Compute communications
  cellchat <- computeCommunProb(cellchat)
  cellchat <- filterCommunication(cellchat, min.cells = 10)
  cellchat <- computeCommunProbPathway(cellchat)
  cellchat <- aggregateNet(cellchat)

  cellchat
}

# -----------------------------------------------------------------------------
# Run CellChat separately for lean vs obese
# -----------------------------------------------------------------------------
cat("\n=== Subsetting by group ===\n")
meta_all <- seu_all@meta.data
cells_lean <- rownames(meta_all)[meta_all$group == "lean"]
cells_obese <- rownames(meta_all)[meta_all$group == "obese"]
cat("Lean cells:", length(cells_lean), "Obese cells:", length(cells_obese), "\n")

data_all <- GetAssayData(seu_all, assay = "RNA", layer = "data")
data_lean <- data_all[, cells_lean, drop = FALSE]
data_obese <- data_all[, cells_obese, drop = FALSE]

meta_lean <- meta_all[cells_lean, , drop = FALSE]
meta_obese <- meta_all[cells_obese, , drop = FALSE]

cellchat_lean <- run_cellchat_from_inputs(data_lean, meta_lean, "lean")
cellchat_obese <- run_cellchat_from_inputs(data_obese, meta_obese, "obese")

saveRDS(cellchat_lean, file.path(out_data, "CellChat_lean.rds"))
saveRDS(cellchat_obese, file.path(out_data, "CellChat_obese.rds"))

# -----------------------------------------------------------------------------
# Table 1: Pairwise communication statistics
# -----------------------------------------------------------------------------
cat("\n=== Table 1: Pairwise communication stats ===\n")

mat_to_df <- function(mat, value_name) {
  df <- as.data.frame(as.table(mat))
  colnames(df) <- c("source", "target", value_name)
  df
}

tbl <- mat_to_df(cellchat_lean@net$count, "count_lean") %>%
  left_join(mat_to_df(cellchat_obese@net$count, "count_obese"), by = c("source", "target")) %>%
  left_join(mat_to_df(cellchat_lean@net$weight, "weight_lean"), by = c("source", "target")) %>%
  left_join(mat_to_df(cellchat_obese@net$weight, "weight_obese"), by = c("source", "target")) %>%
  mutate(
    count_lean = ifelse(is.na(count_lean), 0, count_lean),
    count_obese = ifelse(is.na(count_obese), 0, count_obese),
    weight_lean = ifelse(is.na(weight_lean), 0, weight_lean),
    weight_obese = ifelse(is.na(weight_obese), 0, weight_obese),
    delta_count = count_obese - count_lean,
    delta_weight = weight_obese - weight_lean
  )

write.csv(tbl, file.path(out_data, "Table1_CellChat_pairwise_stats.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# Fig.6a: Communication network (circle)
# -----------------------------------------------------------------------------
cat("\n=== Fig6a: network circle plots ===\n")

vertex_lean <- as.numeric(table(cellchat_lean@idents))
vertex_obese <- as.numeric(table(cellchat_obese@idents))

pdf(file.path(out_fig, "Fig6a_cellchat_network_circle.pdf"), width = 14, height = 7)
par(mfrow = c(1, 2))
netVisual_circle(
  cellchat_lean@net$count,
  vertex.weight = vertex_lean,
  weight.scale = TRUE,
  label.edge = FALSE,
  title.name = "Lean (interaction count)"
)
netVisual_circle(
  cellchat_obese@net$count,
  vertex.weight = vertex_obese,
  weight.scale = TRUE,
  label.edge = FALSE,
  title.name = "Obese (interaction count)"
)
dev.off()

png(file.path(out_fig, "Fig6a_cellchat_network_circle.png"), width = 4200, height = 2100, res = 300)
par(mfrow = c(1, 2))
netVisual_circle(
  cellchat_lean@net$count,
  vertex.weight = vertex_lean,
  weight.scale = TRUE,
  label.edge = FALSE,
  title.name = "Lean (interaction count)"
)
netVisual_circle(
  cellchat_obese@net$count,
  vertex.weight = vertex_obese,
  weight.scale = TRUE,
  label.edge = FALSE,
  title.name = "Obese (interaction count)"
)
dev.off()

# -----------------------------------------------------------------------------
# Fig.6b: Differential interactions (obese vs lean)
# -----------------------------------------------------------------------------
cat("\n=== Fig6b: differential interactions ===\n")

cellchat_merge <- mergeCellChat(
  list(lean = cellchat_lean, obese = cellchat_obese),
  add.names = c("lean", "obese")
)

pdf(file.path(out_fig, "Fig6b_cellchat_diff_interactions.pdf"), width = 14, height = 7)
par(mfrow = c(1, 2))
netVisual_diffInteraction(cellchat_merge, weight.scale = TRUE, measure = "count")
netVisual_diffInteraction(cellchat_merge, weight.scale = TRUE, measure = "weight")
dev.off()

png(file.path(out_fig, "Fig6b_cellchat_diff_interactions.png"), width = 4200, height = 2100, res = 300)
par(mfrow = c(1, 2))
netVisual_diffInteraction(cellchat_merge, weight.scale = TRUE, measure = "count")
netVisual_diffInteraction(cellchat_merge, weight.scale = TRUE, measure = "weight")
dev.off()

# -----------------------------------------------------------------------------
# Fig.6c: Ligand–receptor bubble plots (focus on Adipocytes)
# -----------------------------------------------------------------------------
cat("\n=== Fig6c: ligand–receptor bubble plots (to Adipocytes) ===\n")

all_groups <- sort(unique(c(levels(cellchat_lean@idents), levels(cellchat_obese@idents))))

p_bubble_lean <- netVisual_bubble(
  cellchat_lean,
  sources.use = all_groups,
  targets.use = "Adipocytes",
  thresh = 0.05,
  remove.isolate = FALSE,
  title.name = "Lean → Adipocytes"
)

p_bubble_obese <- netVisual_bubble(
  cellchat_obese,
  sources.use = all_groups,
  targets.use = "Adipocytes",
  thresh = 0.05,
  remove.isolate = FALSE,
  title.name = "Obese → Adipocytes"
)

p_bubble <- p_bubble_lean / p_bubble_obese

ggsave(file.path(out_fig, "Fig6c_cellchat_LR_bubble.png"), p_bubble, width = 12, height = 14, dpi = 300)
ggsave(file.path(out_fig, "Fig6c_cellchat_LR_bubble.pdf"), p_bubble, width = 12, height = 14)

cat("\nDone!\n")
