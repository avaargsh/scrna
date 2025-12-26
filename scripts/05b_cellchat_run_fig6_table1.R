# =============================================================================
# CellChat (GSE155960) (Fig.6 & Table 1)
# Inputs:
# - results/data/CellChat_input_lean.rds
# - results/data/CellChat_input_obese.rds
# Outputs:
# - results/figures/Fig6a_cellchat_network_circle.(png|pdf)
# - results/figures/Fig6b_cellchat_diff_interactions.(png|pdf)
# - results/figures/Fig6c_cellchat_LR_bubble.(png|pdf)
# - results/data/CellChat_(lean|obese).rds
# - results/data/Table1_CellChat_pairwise_stats.csv
# =============================================================================

suppressPackageStartupMessages({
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

# Windows HTTPS workaround (safe; helps if any online resources are accessed)
if (.Platform$OS.type == "windows") {
  options(url.method = "wininet")
  options(download.file.method = "wininet")
}

out_fig <- "results/figures"
out_data <- "results/data"
dir.create(out_fig, recursive = TRUE, showWarnings = FALSE)
dir.create(out_data, recursive = TRUE, showWarnings = FALSE)

in_lean_path <- file.path(out_data, "CellChat_input_lean.rds")
in_obese_path <- file.path(out_data, "CellChat_input_obese.rds")

if (!file.exists(in_lean_path) || !file.exists(in_obese_path)) {
  stop("Missing CellChat input RDS files. Run scripts/05a_cellchat_export_inputs.R first.")
}

cat("=== Loading CellChat inputs ===\n")
input_lean <- readRDS(in_lean_path)
input_obese <- readRDS(in_obese_path)

run_cellchat_from_inputs <- function(data.input, meta, label) {
  cat("\n=== CellChat for ", label, " ===\n", sep = "")

  if (!all(c("cell_type") %in% colnames(meta))) {
    stop("meta is missing required column: cell_type")
  }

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

  # Preprocess
  cellchat <- subsetData(cellchat)

  # NOTE: computeCommunProb uses aggregate() on transposed matrices. On Windows,
  # sparse matrices can sometimes fail inside aggregate(); convert to dense.
  cellchat@data.signaling <- as.matrix(cellchat@data.signaling)

  cellchat <- identifyOverExpressedGenes(cellchat)
  cellchat <- identifyOverExpressedInteractions(cellchat)

  cellchat <- computeCommunProb(cellchat)
  cellchat <- filterCommunication(cellchat, min.cells = 10)
  cellchat <- computeCommunProbPathway(cellchat)
  cellchat <- aggregateNet(cellchat)

  cellchat
}

lean_rds <- file.path(out_data, "CellChat_lean.rds")
obese_rds <- file.path(out_data, "CellChat_obese.rds")

if (file.exists(lean_rds) && file.exists(obese_rds)) {
  cat("\n=== Loading cached CellChat objects ===\n")
  cellchat_lean <- readRDS(lean_rds)
  cellchat_obese <- readRDS(obese_rds)
} else {
  cellchat_lean <- run_cellchat_from_inputs(input_lean$data, input_lean$meta, "lean")
  cellchat_obese <- run_cellchat_from_inputs(input_obese$data, input_obese$meta, "obese")

  saveRDS(cellchat_lean, lean_rds)
  saveRDS(cellchat_obese, obese_rds)
}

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

# NOTE: netVisual_diffInteraction currently errors with igraph >= 2.x (replacement has length zero)
# in this Docker environment. As a robust alternative, we visualize obese-lean deltas as heatmaps.

delta_count <- cellchat_obese@net$count - cellchat_lean@net$count
delta_weight <- cellchat_obese@net$weight - cellchat_lean@net$weight

p_delta_count <- ggplot(mat_to_df(delta_count, "delta"), aes(x = target, y = source, fill = delta)) +
  geom_tile(color = "grey85") +
  scale_fill_gradient2(low = "#2c7fb8", mid = "white", high = "#d7301f", midpoint = 0) +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank()) +
  labs(title = "Δ interactions (count): obese - lean", x = "Target", y = "Source", fill = "Δ")

p_delta_weight <- ggplot(mat_to_df(delta_weight, "delta"), aes(x = target, y = source, fill = delta)) +
  geom_tile(color = "grey85") +
  scale_fill_gradient2(low = "#2c7fb8", mid = "white", high = "#d7301f", midpoint = 0) +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank()) +
  labs(title = "Δ interactions (weight): obese - lean", x = "Target", y = "Source", fill = "Δ")

p_diff <- p_delta_count + p_delta_weight + plot_layout(ncol = 2)

ggsave(file.path(out_fig, "Fig6b_cellchat_diff_interactions.png"), p_diff, width = 14, height = 6, dpi = 300)
ggsave(file.path(out_fig, "Fig6b_cellchat_diff_interactions.pdf"), p_diff, width = 14, height = 6)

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
