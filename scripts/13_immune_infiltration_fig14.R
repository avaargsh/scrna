# =============================================================================
# Immune infiltration analysis (Fig.14) - ssGSEA with 28 immune cell types
# - Dataset: GSE25401 (obese vs lean)
# - Method: GSVA ssGSEA
# - Gene set: 28-immune-cell markers (Charoentong et al. 2017)
# Outputs:
# - Fig14A: ssGSEA scores heatmap (all samples)
# - Fig14B: Differential immune cells (Wilcoxon P < 0.05)
# - Fig14C: Correlation heatmap among differential immune cells
# - Fig14D: Correlation between key genes and differential immune cells
# - results/data/Fig14_ssGSEA_scores.csv
# - results/data/Fig14_differential_immune_cells.csv
# - results/data/Fig14_keygene_immune_correlations.csv
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(GSVA)
  library(pheatmap)
  library(psych)
})

set.seed(1)

out_fig <- "results/figures"
out_data <- "results/data"
dir.create(out_fig, recursive = TRUE, showWarnings = FALSE)
dir.create(out_data, recursive = TRUE, showWarnings = FALSE)

expr_rds <- file.path(out_data, "GSE25401_expr_gene_level.rds")
key_path <- file.path(out_data, "Fig12_final_key_genes.csv")
if (!file.exists(key_path)) key_path <- file.path(out_data, "Fig11_key_genes.csv")

if (!file.exists(expr_rds)) stop("Missing: ", expr_rds)
if (!file.exists(key_path)) stop("Missing: ", key_path)

obj <- readRDS(expr_rds)
expr <- obj$expr  # genes x samples
meta <- obj$meta

stopifnot(all(c("sample", "group") %in% colnames(meta)))

key_df <- read.csv(key_path, stringsAsFactors = FALSE)
key_genes <- unique(na.omit(key_df$gene))
key_genes <- key_genes[key_genes != ""]
key_genes <- intersect(key_genes, rownames(expr))

cat("Key genes:", paste(key_genes, collapse = ", "), "\n")

# -----------------------------------------------------------------------------
# 28 immune cell gene sets (Charoentong et al. 2017 - commonly used for ssGSEA)
# -----------------------------------------------------------------------------
immune_genesets <- list(
  Activated_B_cell = c("ADAM28", "CD180", "CD79B", "CR2", "EBF1", "FCRL1", "FCRL2", "FCRL5", "FCRLA", "HVCN1", "PAX5", "STAP1", "TCL1A"),
  Activated_CD4_T_cell = c("BHLHE40", "CCL20", "CD200", "CD200R1", "CD40LG", "CD70", "CRTAM", "CSF2", "CTLA4", "EBI3", "FABP5", "FAM3C", "GJB2", "GK", "GZMB", "HIF1A", "IL10", "IL12RB2", "IL13", "IL17A", "IL17F", "IL21", "IL22", "IL26", "IL2RA", "IL3", "IL4", "IL5", "IL9", "LAIR2", "LRMP", "LTA", "PDCD1", "PRDM1", "PRTG", "RGCC", "TGFB1", "TNFRSF8", "TNFSF11", "TNFSF14", "TNFSF8", "ZBED2"),
  Activated_CD8_T_cell = c("CD68", "CXCR3", "CX3CR1", "GNLY", "GZMB", "GZMH", "GZMK", "IFNG", "KLRC4", "KLRD1", "NKG7", "PRF1", "TYROBP"),
  Activated_dendritic_cell = c("ADAM8", "AK1", "BTLA", "C1QA", "C1QC", "CD40", "CD80", "CD83", "CD86", "CD163L1", "CES1", "EBI3", "ETS2", "FPGT", "GALK1", "GPR18", "HN1", "IL12B", "IL15", "IL15RA", "IL1B", "IL1RN", "IL23A", "IL6", "KYNU", "MAP7", "MARCKSL1", "MYCL", "NFKB1", "NR1H3", "PLA2G4A", "SCARB1", "SIGLEC1", "SPINT1", "SSC5D", "STEAP4", "TNFAIP2", "TNIP3", "TRAF1"),
  CD56bright_natural_killer_cell = c("GZMK", "KLRC1", "KLRC2", "KLRC3", "XCL1", "XCL2"),
  CD56dim_natural_killer_cell = c("CD160", "CLIC3", "CX3CR1", "CYP1B1", "FGFBP2", "GNLY", "GZMB", "IL21R", "KIR2DL1", "KIR2DL3", "KIR2DL4", "KIR3DL1", "KIR3DL2", "LILRB1", "MYOM2", "PLEK", "PRF1", "S1PR5", "SPON2", "SH2D1B"),
  Central_memory_CD4_T_cell = c("AQP3", "CD28", "CD40LG", "GPR183", "SELL", "TNFRSF4"),
  Central_memory_CD8_T_cell = c("CCR7", "CD28", "CD40LG", "IL7R", "SELL"),
  Effector_memory_CD4_T_cell = c("CCL5", "CCR5", "CD40LG", "CD44", "CXCR3", "CXCR6", "FYB1", "GZMK", "IL12RB2", "IL18RAP", "KLRB1", "TBX21"),
  Effector_memory_CD8_T_cell = c("CCL5", "CCR5", "CXCR3", "GZMA", "GZMK", "IFNG", "KLRG1", "PRF1"),
  Eosinophil = c("CCR3", "CLC", "EPX", "GATA1", "GATA2", "IL5RA", "PTGDR2", "SIGLEC8"),
  Gamma_delta_T_cell = c("TCRG1", "TRDV1", "TRDV2", "TRDV3", "TRGC1", "TRGV1", "TRGV10", "TRGV2", "TRGV3", "TRGV4", "TRGV5", "TRGV8", "TRGV9"),
  Immature_B_cell = c("AICDA", "CCNB1", "CD38", "EBF1", "IGLL1", "IGLL3", "MME", "PCNA", "RAG1", "RAG2", "TDT"),
  Immature_dendritic_cell = c("BATF3", "BCAR3", "CLEC10A", "CLEC6A", "ID2", "IRF4", "IRF8", "ITGAX", "KLF4", "LAMP3", "SLAMF7", "SNX22", "THBD"),
  Macrophage = c("CD163", "CD68", "CD84", "CD14", "CSF1R", "IL10", "IL1B", "IL6", "MARCO", "MERTK", "MRC1", "MSR1", "NRP1", "SIGLEC1", "TLR2", "TLR4", "TREM2"),
  Mast_cell = c("CMA1", "CTSG", "HDC", "KIT", "MS4A2", "TPSAB1", "TPSB2"),
  MDSC = c("ARG1", "CD14", "CD33", "ITGAM", "S100A8", "S100A9"),
  Memory_B_cell = c("AIM2", "CD27", "TNFRSF13B"),
  Monocyte = c("CCR2", "CD14", "CD16", "CD300E", "CSF1R", "FCGR3A", "ITGAM", "S100A8", "S100A9", "SELL"),
  Natural_killer_cell = c("CD160", "CD226", "CD244", "FCGR3A", "GZMB", "KLRB1", "KLRC1", "KLRD1", "KLRF1", "KLRK1", "NCR1", "NCR3", "NKG7", "PRF1", "SH2D1A", "TYROBP"),
  Natural_killer_T_cell = c("CD160", "CD1D", "CD244", "CD3D", "CD3E", "FCGR3A", "KLRB1", "NCAM1", "NKG7"),
  Neutrophil = c("CAMP", "CEACAM8", "CXCR1", "CXCR2", "FCGR3B", "FPR1", "FPR2", "G0S2", "KCNJ15", "LTB4R", "MME", "VNN3"),
  Plasmacytoid_dendritic_cell = c("BDCA2", "BDCA4", "CLEC4C", "IL3RA", "IRF7", "NRP1", "PTPRS", "TCF4", "TLR7", "TLR9"),
  Regulatory_T_cell = c("CCR4", "CCR8", "CD25", "CTLA4", "FOXP3", "GITR", "ICOS", "IL10", "IL2RA", "TNFRSF18"),
  T_follicular_helper_cell = c("BCL6", "CD200", "CD38", "CD40LG", "CD84", "CXCR5", "ICOS", "IL21", "MAF", "PDCD1", "PRDM1", "SH2D1A", "TIGIT", "TOX2"),
  Type_1_T_helper_cell = c("CCR1", "CCR5", "CD4", "CXCR3", "HAVCR2", "IFNG", "IL12RB2", "IL18R1", "STAT1", "STAT4", "TBX21", "TNF"),
  Type_17_T_helper_cell = c("BATF", "CCR6", "IL17A", "IL17F", "IL21", "IL22", "IL23R", "IL26", "RORC", "STAT3"),
  Type_2_T_helper_cell = c("CCR3", "CCR4", "GATA3", "IL13", "IL17RB", "IL4", "IL5", "IL6", "PTGDR2", "STAT5A", "STAT6")
)

cat("Immune gene sets:", length(immune_genesets), "\n")

# -----------------------------------------------------------------------------
# ssGSEA via GSVA
# -----------------------------------------------------------------------------
cat("\n=== Running ssGSEA ===\n")

expr_mat <- as.matrix(expr)

# GSVA >=1.52 uses Param API
param <- ssgseaParam(
  exprData = expr_mat,
  geneSets = immune_genesets,
  minSize = 1,
  maxSize = Inf,
  alpha = 0.25,
  normalize = TRUE
)
gsva_res <- gsva(param)

# gsva_res: cell-type x samples
ssgsea_df <- as.data.frame(t(gsva_res))
ssgsea_df$sample <- rownames(ssgsea_df)
ssgsea_df <- ssgsea_df %>%
  left_join(meta %>% dplyr::select(sample, group), by = "sample")

write.csv(ssgsea_df, file.path(out_data, "Fig14_ssGSEA_scores.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# Fig14A: ssGSEA heatmap (all samples)
# -----------------------------------------------------------------------------
cat("\n=== Fig14A: ssGSEA heatmap ===\n")

ann_col <- data.frame(Group = meta$group, row.names = meta$sample)

png(file.path(out_fig, "Fig14A_ssGSEA_heatmap.png"), width = 3600, height = 2800, res = 300)
pheatmap(
  gsva_res[, meta$sample],
  annotation_col = ann_col,
  scale = "row",
  show_colnames = FALSE,
  clustering_distance_rows = "correlation",
  clustering_distance_cols = "correlation",
  main = "Fig14A ssGSEA immune cell scores"
)
dev.off()

pdf(file.path(out_fig, "Fig14A_ssGSEA_heatmap.pdf"), width = 12, height = 10)
pheatmap(
  gsva_res[, meta$sample],
  annotation_col = ann_col,
  scale = "row",
  show_colnames = FALSE,
  clustering_distance_rows = "correlation",
  clustering_distance_cols = "correlation",
  main = "Fig14A ssGSEA immune cell scores"
)
dev.off()

# -----------------------------------------------------------------------------
# Fig14B: Differential immune cells (Wilcoxon P < 0.05)
# -----------------------------------------------------------------------------
cat("\n=== Fig14B: Differential immune cells ===\n")

immune_types <- rownames(gsva_res)
diff_immune <- lapply(immune_types, function(ct) {
  vals <- ssgsea_df[[ct]]
  grps <- ssgsea_df$group
  p <- tryCatch(wilcox.test(vals ~ grps)$p.value, error = function(e) NA_real_)
  med_lean <- median(vals[grps == "lean"], na.rm = TRUE)
  med_obese <- median(vals[grps == "obese"], na.rm = TRUE)
  data.frame(cell_type = ct, p = p, med_lean = med_lean, med_obese = med_obese, delta = med_obese - med_lean, stringsAsFactors = FALSE)
}) %>% bind_rows()

diff_immune <- diff_immune %>%
  mutate(sig = p < 0.05) %>%
  arrange(p)

write.csv(diff_immune, file.path(out_data, "Fig14_differential_immune_cells.csv"), row.names = FALSE)

sig_cells <- diff_immune$cell_type[diff_immune$sig]
cat("Significant immune cells (P<0.05):", length(sig_cells), "\n")

# Boxplot for differential cells
if (length(sig_cells) > 0) {
  plot_df <- ssgsea_df %>%
    dplyr::select(sample, group, all_of(sig_cells)) %>%
    pivot_longer(cols = all_of(sig_cells), names_to = "cell_type", values_to = "score")

  p_diff <- ggplot(plot_df, aes(x = group, y = score, fill = group)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.7) +
    geom_jitter(width = 0.15, size = 1.2, alpha = 0.5) +
    facet_wrap(~cell_type, scales = "free_y", ncol = 4) +
    scale_fill_manual(values = c(lean = "#80b1d3", obese = "#fb8072")) +
    theme_bw(base_size = 11) +
    theme(legend.position = "none") +
    labs(title = "Fig14B Differential immune cells (P<0.05)", x = NULL, y = "ssGSEA score")

  ggsave(file.path(out_fig, "Fig14B_differential_immune_cells.png"), p_diff, width = 12, height = max(4, ceiling(length(sig_cells) / 4) * 3), dpi = 300)
  ggsave(file.path(out_fig, "Fig14B_differential_immune_cells.pdf"), p_diff, width = 12, height = max(4, ceiling(length(sig_cells) / 4) * 3))
} else {
  cat("No significantly differential immune cells; skipping Fig14B boxplot.\n")
  p_empty <- ggplot() + theme_void() + labs(title = "No differential immune cells (P<0.05)")
  ggsave(file.path(out_fig, "Fig14B_differential_immune_cells.png"), p_empty, width = 6, height = 4, dpi = 300)
  ggsave(file.path(out_fig, "Fig14B_differential_immune_cells.pdf"), p_empty, width = 6, height = 4)
}

# -----------------------------------------------------------------------------
# Fig14C: Correlation among differential immune cells (|cor|>0.3 & P<0.05)
# -----------------------------------------------------------------------------
cat("\n=== Fig14C: Immune cell correlation ===\n")

if (length(sig_cells) >= 2) {
  mat_sig <- ssgsea_df[, sig_cells, drop = FALSE]
  ct <- psych::corr.test(mat_sig, method = "spearman", adjust = "none")
  cor_mat <- ct$r
  p_mat <- ct$p

  # mask non-significant
  cor_mat_masked <- cor_mat
  cor_mat_masked[p_mat >= 0.05 | abs(cor_mat) < 0.3] <- 0

  png(file.path(out_fig, "Fig14C_immune_cell_correlation.png"), width = 2800, height = 2600, res = 300)
  pheatmap(
    cor_mat_masked,
    main = "Fig14C Immune cell correlation (|r|>0.3, P<0.05)",
    color = colorRampPalette(c("#4575b4", "white", "#d73027"))(100),
    breaks = seq(-1, 1, length.out = 101)
  )
  dev.off()

  pdf(file.path(out_fig, "Fig14C_immune_cell_correlation.pdf"), width = 10, height = 9)
  pheatmap(
    cor_mat_masked,
    main = "Fig14C Immune cell correlation (|r|>0.3, P<0.05)",
    color = colorRampPalette(c("#4575b4", "white", "#d73027"))(100),
    breaks = seq(-1, 1, length.out = 101)
  )
  dev.off()
} else {
  cat("<2 differential immune cells; skipping Fig14C.\n")
}

# -----------------------------------------------------------------------------
# Fig14D: Correlation between key genes and differential immune cells
# -----------------------------------------------------------------------------
cat("\n=== Fig14D: Key gene vs immune cell correlation ===\n")

if (length(key_genes) >= 1 && length(sig_cells) >= 1) {
  gene_expr <- t(expr[key_genes, ssgsea_df$sample, drop = FALSE])
  immune_scores <- ssgsea_df[, sig_cells, drop = FALSE]

  cor_tbl <- expand.grid(gene = key_genes, cell_type = sig_cells, stringsAsFactors = FALSE) %>%
    rowwise() %>%
    mutate(
      cor = {
        x <- gene_expr[, gene]
        y <- immune_scores[[cell_type]]
        ct <- suppressWarnings(cor.test(x, y, method = "spearman"))
        ct$estimate
      },
      p = {
        x <- gene_expr[, gene]
        y <- immune_scores[[cell_type]]
        ct <- suppressWarnings(cor.test(x, y, method = "spearman"))
        ct$p.value
      }
    ) %>%
    ungroup() %>%
    mutate(pass = abs(cor) > 0.3 & p < 0.05)

  write.csv(cor_tbl, file.path(out_data, "Fig14_keygene_immune_correlations.csv"), row.names = FALSE)

  # pivot to matrix for heatmap
  cor_wide <- cor_tbl %>%
    dplyr::select(gene, cell_type, cor) %>%
    pivot_wider(names_from = cell_type, values_from = cor) %>%
    tibble::column_to_rownames("gene")

  cor_mat_geneimm <- as.matrix(cor_wide)

  # mask non-significant
  p_wide <- cor_tbl %>%
    dplyr::select(gene, cell_type, p) %>%
    pivot_wider(names_from = cell_type, values_from = p) %>%
    tibble::column_to_rownames("gene")

  p_mat_geneimm <- as.matrix(p_wide)
  cor_mat_geneimm_masked <- cor_mat_geneimm
  cor_mat_geneimm_masked[p_mat_geneimm >= 0.05 | abs(cor_mat_geneimm) < 0.3] <- 0

  png(file.path(out_fig, "Fig14D_keygene_immune_correlation.png"), width = 2800, height = 1400, res = 300)
  pheatmap(
    cor_mat_geneimm_masked,
    main = "Fig14D Key gene vs immune cell (|r|>0.3, P<0.05)",
    cluster_rows = FALSE,
    cluster_cols = TRUE,
    color = colorRampPalette(c("#4575b4", "white", "#d73027"))(100),
    breaks = seq(-1, 1, length.out = 101)
  )
  dev.off()

  pdf(file.path(out_fig, "Fig14D_keygene_immune_correlation.pdf"), width = 10, height = 5)
  pheatmap(
    cor_mat_geneimm_masked,
    main = "Fig14D Key gene vs immune cell (|r|>0.3, P<0.05)",
    cluster_rows = FALSE,
    cluster_cols = TRUE,
    color = colorRampPalette(c("#4575b4", "white", "#d73027"))(100),
    breaks = seq(-1, 1, length.out = 101)
  )
  dev.off()
} else {
  cat("No key genes or differential immune cells; skipping Fig14D.\n")
}

cat("\nDone!\n")
