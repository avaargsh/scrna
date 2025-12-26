# =============================================================================
# Key Cell Selection + Enrichment (Fig.3)
# - Fig.3a: Cell type composition per sample
# - Fig.3b: Differential cell types (Wilcoxon obese vs lean)
# - Fig.3c: Key cell enrichment via ReactomeGSA (Top10)
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(ReactomeGSA)
  library(SingleCellExperiment)
  library(SummarizedExperiment)
})

# Set paths (project-relative)
out_fig <- file.path("results", "figures")
out_data <- file.path("results", "data")

dir.create(out_fig, recursive = TRUE, showWarnings = FALSE)
dir.create(out_data, recursive = TRUE, showWarnings = FALSE)

cat("=== Loading annotated Seurat object ===\n")
seurat <- readRDS(file.path(out_data, "GSE155960_seurat_annotated.rds"))
cat("Cells:", ncol(seurat), "Genes:", nrow(seurat), "\n")

md <- as.data.frame(seurat@meta.data)
req_cols <- c("sample", "group", "cell_type")
if (!all(req_cols %in% colnames(md))) {
  stop("Missing required metadata columns: ", paste(setdiff(req_cols, colnames(md)), collapse = ", "))
}

cat("\n=== Computing cell type proportions per sample ===\n")
cell_counts <- md %>%
  dplyr::count(sample, group, cell_type, name = "n_cells")

sample_totals <- md %>%
  dplyr::count(sample, group, name = "n_total")

cell_prop <- cell_counts %>%
  dplyr::left_join(sample_totals, by = c("sample", "group")) %>%
  dplyr::mutate(prop = n_cells / n_total)

# Factor ordering
sample_levels <- unique(c(paste0("L", 1:10), paste0("O", 1:10), sort(unique(as.character(cell_prop$sample)))))
sample_levels <- sample_levels[sample_levels %in% unique(as.character(cell_prop$sample))]
cell_prop$sample <- factor(cell_prop$sample, levels = sample_levels)
cell_prop$group <- factor(cell_prop$group, levels = c("lean", "obese"))

# Save proportions table
write.csv(cell_prop, file.path(out_data, "Fig3_celltype_proportions_per_sample.csv"), row.names = FALSE)

cat("\n=== Wilcoxon test: obese vs lean (per cell type) ===\n")
stat <- cell_prop %>%
  dplyr::group_by(cell_type) %>%
  dplyr::summarise(
    p_value = tryCatch(wilcox.test(prop ~ group)$p.value, error = function(e) NA_real_),
    mean_lean = mean(prop[group == "lean"], na.rm = TRUE),
    mean_obese = mean(prop[group == "obese"], na.rm = TRUE),
    delta = mean_obese - mean_lean,
    .groups = "drop"
  ) %>%
  dplyr::mutate(p_adj = p.adjust(p_value, method = "BH")) %>%
  dplyr::arrange(p_value)

write.csv(stat, file.path(out_data, "Fig3_celltype_wilcoxon_stats.csv"), row.names = FALSE)

# Determine differential cell types
sig_celltypes <- stat %>%
  dplyr::filter(!is.na(p_value) & p_value < 0.05) %>%
  dplyr::pull(cell_type) %>%
  as.character()

cat("Significant cell types (p<0.05): ", ifelse(length(sig_celltypes) == 0, "None", paste(sig_celltypes, collapse = ", ")), "\n", sep = "")

# Choose key cell types: prefer Adipocytes if significant; otherwise take top by p-value
key_cells <- character()
if ("Adipocytes" %in% sig_celltypes) {
  key_cells <- c(key_cells, "Adipocytes")
}
if (length(key_cells) < 3 && length(sig_celltypes) > 0) {
  add <- stat %>%
    dplyr::filter(cell_type %in% sig_celltypes) %>%
    dplyr::arrange(p_value) %>%
    dplyr::pull(cell_type) %>%
    as.character()
  add <- add[!add %in% key_cells]
  key_cells <- c(key_cells, head(add, 3 - length(key_cells)))
}
if (length(key_cells) == 0) {
  # Fallback: include Adipocytes if present at all, then fill from top-ranked
  if ("Adipocytes" %in% unique(as.character(cell_prop$cell_type))) {
    key_cells <- c(key_cells, "Adipocytes")
  }
  add <- stat %>% dplyr::arrange(p_value) %>% dplyr::pull(cell_type) %>% as.character()
  add <- add[!add %in% key_cells]
  key_cells <- c(key_cells, head(add, max(0, 3 - length(key_cells))))
}
key_cells <- unique(key_cells)

writeLines(key_cells, file.path(out_data, "Fig3_key_cell_types.txt"))
cat("Key cell types selected: ", paste(key_cells, collapse = ", "), "\n", sep = "")

# -----------------------------------------------------------------------------
# Fig.3a: cell type composition per sample
# -----------------------------------------------------------------------------
cat("\n=== Generating Fig.3a ===\n")

pct_label <- function(x) paste0(round(x * 100, 1), "%")

p3a <- ggplot(cell_prop, aes(x = sample, y = prop, fill = cell_type)) +
  geom_col(color = "white", linewidth = 0.2) +
  facet_grid(. ~ group, scales = "free_x", space = "free_x") +
  scale_y_continuous(labels = pct_label, limits = c(0, 1)) +
  labs(title = "Cell type composition per sample", x = "Sample", y = "Proportion") +
  theme_bw(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(hjust = 0.5)
  )

ggsave(file.path(out_fig, "Fig3a_celltype_composition.png"), p3a, width = 12, height = 6, dpi = 300)
ggsave(file.path(out_fig, "Fig3a_celltype_composition.pdf"), p3a, width = 12, height = 6)

# -----------------------------------------------------------------------------
# Fig.3b: differential cell types
# -----------------------------------------------------------------------------
cat("\n=== Generating Fig.3b ===\n")

plot_celltypes <- sig_celltypes
if (length(plot_celltypes) == 0) {
  # If none significant, still plot top-ranked cell types for inspection
  plot_celltypes <- head(as.character(stat$cell_type), 6)
}

cell_prop_b <- cell_prop %>% dplyr::filter(cell_type %in% plot_celltypes)

anno <- stat %>%
  dplyr::filter(cell_type %in% plot_celltypes) %>%
  dplyr::mutate(label = paste0("p=", signif(p_value, 3))) %>%
  dplyr::select(cell_type, label)

ymax <- cell_prop_b %>%
  dplyr::group_by(cell_type) %>%
  dplyr::summarise(y = max(prop, na.rm = TRUE) + 0.02, .groups = "drop")

anno <- dplyr::left_join(anno, ymax, by = "cell_type")

p3b <- ggplot(cell_prop_b, aes(x = group, y = prop, fill = group)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.12, size = 2, alpha = 0.85) +
  facet_wrap(~cell_type, scales = "free_y") +
  geom_text(data = anno, aes(x = 1.5, y = y, label = label), inherit.aes = FALSE, size = 3) +
  labs(title = "Differential cell types (Wilcoxon obese vs lean)", x = NULL, y = "Proportion") +
  theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5),
    legend.position = "none"
  )

ggsave(file.path(out_fig, "Fig3b_differential_celltypes.png"), p3b, width = 12, height = 6, dpi = 300)
ggsave(file.path(out_fig, "Fig3b_differential_celltypes.pdf"), p3b, width = 12, height = 6)

# -----------------------------------------------------------------------------
# Fig.3c: key cell enrichment via ReactomeGSA
# -----------------------------------------------------------------------------
cat("\n=== Generating Fig.3c (ReactomeGSA) ===\n")

if (length(key_cells) < 2) {
  cat("Skipping Fig.3c: need at least 2 key cell types for ReactomeGSA.\n")
} else {
  # ReactomeGSA uses https calls; on Windows, libcurl may fail with SSL errors.
  # url.method=wininet is deprecated but works as a practical workaround.
  if (.Platform$OS.type == "windows") {
    options(url.method = "wininet")
    options(download.file.method = "wininet")
  }

  s_key <- seurat
  Idents(s_key) <- "cell_type"
  s_key <- subset(s_key, idents = key_cells)
  Idents(s_key) <- "cell_type"

  cat("Key cells subset: ", ncol(s_key), " cells; idents: ", paste(levels(Idents(s_key)), collapse = ", "), "\n", sep = "")

  # Use SingleCellExperiment method to avoid Seurat v5 slot/layer incompatibility
  sce <- as.SingleCellExperiment(s_key)
  colData(sce)$cell_type <- s_key$cell_type[colnames(sce)]

  gsa_path <- file.path(out_data, "Fig3c_keycells_reactomegsa.rds")
  if (file.exists(gsa_path)) {
    cat("Found existing ReactomeGSA result, loading: ", gsa_path, "\n", sep = "")
    gsa_res <- readRDS(gsa_path)
  } else {
    gsa_res <- analyse_sc_clusters(sce, cell_ids = "cell_type", verbose = TRUE)
    saveRDS(gsa_res, gsa_path)
  }

  # plot_gsva_heatmap draws using base graphics and returns a list; save via png()/pdf()
  png(file.path(out_fig, "Fig3c_keycells_reactomegsa_heatmap.png"), width = 3000, height = 2400, res = 300)
  plot_gsva_heatmap(gsa_res, max_pathways = 10)
  dev.off()

  pdf(file.path(out_fig, "Fig3c_keycells_reactomegsa_heatmap.pdf"), width = 10, height = 8)
  plot_gsva_heatmap(gsa_res, max_pathways = 10)
  dev.off()
}

cat("\nDone!\n")
