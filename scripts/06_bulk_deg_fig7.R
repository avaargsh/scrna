# =============================================================================
# Bulk DEGs (Fig.7)
# - Fig.7A: GSE25401 (obese vs lean) volcano
# - Fig.7B: GSE25401 circos heatmap (top DEGs)
# - Fig.7C: GSE249195 (D14 vs D0) volcano
# - Fig.7D: GSE249195 circos heatmap (top DEGs)
# =============================================================================

suppressPackageStartupMessages({
  library(limma)
  library(DESeq2)
  library(dplyr)
  library(ggplot2)
  library(ggrepel)
  library(circlize)
  library(ComplexHeatmap)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
  library(hugene10sttranscriptcluster.db)
})

out_fig <- "results/figures"
out_data <- "results/data"
dir.create(out_fig, recursive = TRUE, showWarnings = FALSE)
dir.create(out_data, recursive = TRUE, showWarnings = FALSE)

set.seed(1)

# -----------------------------------------------------------------------------
# Helpers
# -----------------------------------------------------------------------------
choose_degs <- function(df, lfc_col, padj_col, p_col) {
  # Return a list: list(degs=df_subset, rule=data.frame(...))
  rules <- list(
    list(lfc = 1.0, p = 0.05, pcol = padj_col, label = "|log2FC|>1 & adj.P<0.05"),
    list(lfc = 0.5, p = 0.05, pcol = padj_col, label = "|log2FC|>0.5 & adj.P<0.05"),
    list(lfc = 0.5, p = 0.05, pcol = p_col, label = "|log2FC|>0.5 & P<0.05"),
    list(lfc = 0.0, p = 0.05, pcol = p_col, label = "P<0.05"))

  for (r in rules) {
    x <- df %>%
      filter(!is.na(.data[[lfc_col]]), !is.na(.data[[r$pcol]])) %>%
      filter(abs(.data[[lfc_col]]) > r$lfc, .data[[r$pcol]] < r$p)
    if (nrow(x) > 0) {
      return(list(
        degs = x,
        rule = data.frame(lfc = r$lfc, p = r$p, pcol = r$pcol, label = r$label, stringsAsFactors = FALSE)
      ))
    }
  }

  list(
    degs = df[0, , drop = FALSE],
    rule = data.frame(lfc = NA, p = NA, pcol = NA, label = "no DEGs", stringsAsFactors = FALSE)
  )
}

plot_volcano <- function(df, lfc_col, p_col, label_col, title, out_prefix, lfc_cut = 1, p_cut = 0.05, top_n = 12) {
  df2 <- df %>%
    mutate(
      neglog10p = -log10(pmax(.data[[p_col]], 1e-300)),
      sig = case_when(
        .data[[p_col]] < p_cut & .data[[lfc_col]] > lfc_cut ~ "Up",
        .data[[p_col]] < p_cut & .data[[lfc_col]] < -lfc_cut ~ "Down",
        TRUE ~ "NS"
      )
    )

  labs_df <- df2 %>%
    filter(sig != "NS") %>%
    arrange(.data[[p_col]]) %>%
    head(top_n)

  p <- ggplot(df2, aes(x = .data[[lfc_col]], y = neglog10p)) +
    geom_point(aes(color = sig), alpha = 0.7, size = 1.2) +
    scale_color_manual(values = c(Up = "#d73027", Down = "#4575b4", NS = "grey70")) +
    geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = "dashed", color = "grey50") +
    geom_hline(yintercept = -log10(p_cut), linetype = "dashed", color = "grey50") +
    ggrepel::geom_text_repel(
      data = labs_df,
      aes(label = .data[[label_col]]),
      size = 3,
      max.overlaps = Inf,
      box.padding = 0.4,
      point.padding = 0.2
    ) +
    theme_classic(base_size = 12) +
    labs(title = title, x = "log2FC", y = "-log10(P)", color = NULL)

  ggsave(file.path(out_fig, paste0(out_prefix, ".png")), p, width = 8, height = 6, dpi = 300)
  ggsave(file.path(out_fig, paste0(out_prefix, ".pdf")), p, width = 8, height = 6)
}

plot_circos_heatmap <- function(mat_samples_by_genes, split_factor, title, out_prefix) {
  # mat: samples x genes
  mat <- as.matrix(mat_samples_by_genes)
  mat <- scale(mat)
  mat[is.na(mat)] <- 0

  col_fun <- circlize::colorRamp2(c(-2, 0, 2), c("#2166ac", "white", "#b2182b"))

  png(file.path(out_fig, paste0(out_prefix, ".png")), width = 3000, height = 3000, res = 300)
  circos.clear()
  circos.par(start.degree = 90, gap.degree = 1)
  circos.heatmap(
    mat,
    split = split_factor,
    col = col_fun,
    show.sector.labels = FALSE,
    track.height = 0.25
  )
  lgd <- ComplexHeatmap::Legend(title = "Z", col_fun = col_fun)
  ComplexHeatmap::draw(lgd, x = unit(0.92, "npc"), y = unit(0.8, "npc"))
  title(main = title)
  dev.off()

  pdf(file.path(out_fig, paste0(out_prefix, ".pdf")), width = 9, height = 9)
  circos.clear()
  circos.par(start.degree = 90, gap.degree = 1)
  circos.heatmap(
    mat,
    split = split_factor,
    col = col_fun,
    show.sector.labels = FALSE,
    track.height = 0.25
  )
  lgd <- ComplexHeatmap::Legend(title = "Z", col_fun = col_fun)
  ComplexHeatmap::draw(lgd, x = unit(0.92, "npc"), y = unit(0.8, "npc"))
  title(main = title)
  dev.off()

  circos.clear()
}

# =============================================================================
# Fig7A/B: GSE25401 (limma)
# =============================================================================
cat("\n=== Fig7A/B: GSE25401 limma (obese vs lean) ===\n")

meta_25401 <- read.delim("data/GSE25401/GSE25401_sample_meta.tsv", stringsAsFactors = FALSE)
stopifnot(all(c("sample", "group") %in% colnames(meta_25401)))

expr_25401_df <- read.delim(
  gzfile("data/GSE25401/GSE25401_series_matrix.txt.gz"),
  comment.char = "!",
  quote = "\"",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

stopifnot(ncol(expr_25401_df) >= 3)
colnames(expr_25401_df)[1] <- "ID_REF"

expr_25401 <- as.matrix(expr_25401_df[, -1, drop = FALSE])
expr_25401 <- apply(expr_25401, 2, as.numeric)
rownames(expr_25401) <- expr_25401_df$ID_REF

# Align columns to metadata
meta_25401 <- meta_25401 %>% filter(sample %in% colnames(expr_25401))
expr_25401 <- expr_25401[, meta_25401$sample, drop = FALSE]
meta_25401 <- meta_25401[match(colnames(expr_25401), meta_25401$sample), , drop = FALSE]

# Log2 transform if needed
q99 <- as.numeric(stats::quantile(expr_25401, 0.99, na.rm = TRUE))
if (!is.na(q99) && q99 > 50) {
  cat("GSE25401 looks non-log (q99=", round(q99, 2), ") -> log2(x+1)\n", sep = "")
  expr_25401 <- log2(expr_25401 + 1)
}

group_25401 <- factor(meta_25401$group, levels = c("lean", "obese"))
design <- model.matrix(~ 0 + group_25401)
colnames(design) <- levels(group_25401)

fit <- lmFit(expr_25401, design)
ct <- makeContrasts(obese_minus_lean = obese - lean, levels = design)
fit2 <- eBayes(contrasts.fit(fit, ct))

res_25401 <- topTable(fit2, coef = "obese_minus_lean", number = Inf, sort.by = "P", adjust.method = "BH")
res_25401$ID_REF <- rownames(res_25401)

# Annotate probes -> gene symbols
keytype <- if ("PROBEID" %in% keytypes(hugene10sttranscriptcluster.db)) "PROBEID" else keytypes(hugene10sttranscriptcluster.db)[1]
ann_25401 <- AnnotationDbi::select(
  hugene10sttranscriptcluster.db,
  keys = res_25401$ID_REF,
  keytype = keytype,
  columns = c("SYMBOL", "GENENAME")
)
colnames(ann_25401)[colnames(ann_25401) == keytype] <- "ID_REF"
res_25401 <- dplyr::left_join(res_25401, ann_25401, by = "ID_REF")

# Collapse to one probe per symbol (best adj.P)
res_25401_gene <- res_25401 %>%
  filter(!is.na(SYMBOL), SYMBOL != "") %>%
  arrange(adj.P.Val, desc(abs(logFC))) %>%
  distinct(SYMBOL, .keep_all = TRUE)

# Save expression matrix (gene-level) for downstream steps
expr_25401_gene <- expr_25401[res_25401_gene$ID_REF, , drop = FALSE]
rownames(expr_25401_gene) <- res_25401_gene$SYMBOL
saveRDS(
  list(expr = expr_25401_gene, meta = meta_25401),
  file.path(out_data, "GSE25401_expr_gene_level.rds")
)

# Choose DEGs
picked_25401 <- choose_degs(res_25401_gene, lfc_col = "logFC", padj_col = "adj.P.Val", p_col = "P.Value")
degs_25401 <- picked_25401$degs
write.csv(picked_25401$rule, file.path(out_data, "Fig7A_GSE25401_limma_deg_rule.csv"), row.names = FALSE)

# Save tables
write.csv(res_25401, file.path(out_data, "Fig7A_GSE25401_limma_all_probes.csv"), row.names = FALSE)
write.csv(res_25401_gene, file.path(out_data, "Fig7A_GSE25401_limma_all_genes.csv"), row.names = FALSE)
write.csv(degs_25401, file.path(out_data, "Fig7A_GSE25401_limma_DEGs.csv"), row.names = FALSE)

# Volcano
plot_volcano(
  df = res_25401_gene %>% mutate(label = SYMBOL),
  lfc_col = "logFC",
  p_col = "P.Value",
  label_col = "label",
  title = "GSE25401 (obese vs lean)\nVolcano (limma)",
  out_prefix = "Fig7A_GSE25401_volcano",
  lfc_cut = 1,
  p_cut = 0.05
)

# Circos heatmap (use top 20 genes by adj.P, or all DEGs if fewer)
heat_genes_25401 <- res_25401_gene %>% arrange(adj.P.Val) %>% head(20) %>% pull(SYMBOL)
mat_25401 <- t(expr_25401_gene[heat_genes_25401, , drop = FALSE])
plot_circos_heatmap(
  mat_samples_by_genes = mat_25401,
  split_factor = group_25401,
  title = "GSE25401 (obese vs lean)\nTop genes circos heatmap",
  out_prefix = "Fig7B_GSE25401_circos_heatmap"
)

# =============================================================================
# Fig7C/D: GSE249195 (DESeq2)
# =============================================================================
cat("\n=== Fig7C/D: GSE249195 DESeq2 (D14 vs D0) ===\n")

meta_249195 <- read.delim("data/GSE249195/GSE249195_D0_D14_sample_meta.tsv", stringsAsFactors = FALSE)
stopifnot(all(c("sample", "day") %in% colnames(meta_249195)))

counts_df <- read.delim("data/GSE249195/GSE249195_D0_D14_counts.tsv", stringsAsFactors = FALSE, check.names = FALSE)
stopifnot(colnames(counts_df)[1] == "gene_id")

counts_df$gene_id <- sub("\\..*$", "", counts_df$gene_id)
rownames(counts_df) <- counts_df$gene_id
counts_mat <- as.matrix(counts_df[, -1, drop = FALSE])
mode(counts_mat) <- "numeric"

# Align columns to metadata
counts_mat <- counts_mat[, meta_249195$sample, drop = FALSE]
meta_249195 <- meta_249195[match(colnames(counts_mat), meta_249195$sample), , drop = FALSE]
meta_249195$day <- factor(meta_249195$day, levels = c("D0", "D14"))

dds <- DESeqDataSetFromMatrix(
  countData = round(counts_mat),
  colData = meta_249195,
  design = ~ day
)

dds <- dds[rowSums(counts(dds)) > 10, ]
dds <- DESeq(dds)

res_249195 <- results(dds, contrast = c("day", "D14", "D0"))
res_249195_df <- as.data.frame(res_249195)
res_249195_df$ENSEMBL <- rownames(res_249195_df)

# Add symbols
sym <- AnnotationDbi::mapIds(
  org.Hs.eg.db,
  keys = res_249195_df$ENSEMBL,
  keytype = "ENSEMBL",
  column = "SYMBOL",
  multiVals = "first"
)
res_249195_df$SYMBOL <- unname(sym[res_249195_df$ENSEMBL])

# Choose DEGs (DESeq2 uses log2FoldChange + padj)
res_249195_gene <- res_249195_df %>%
  filter(!is.na(pvalue)) %>%
  arrange(padj, desc(abs(log2FoldChange)))

picked_249195 <- choose_degs(res_249195_gene, lfc_col = "log2FoldChange", padj_col = "padj", p_col = "pvalue")
degs_249195 <- picked_249195$degs
write.csv(picked_249195$rule, file.path(out_data, "Fig7C_GSE249195_deseq2_deg_rule.csv"), row.names = FALSE)

# Save tables
write.csv(res_249195_gene, file.path(out_data, "Fig7C_GSE249195_deseq2_all_genes.csv"), row.names = FALSE)
write.csv(degs_249195, file.path(out_data, "Fig7C_GSE249195_deseq2_DEGs.csv"), row.names = FALSE)

# Volcano (use pvalue for axis)
res_249195_vol <- res_249195_gene %>% mutate(label = ifelse(is.na(SYMBOL) | SYMBOL == "", ENSEMBL, SYMBOL))
plot_volcano(
  df = res_249195_vol,
  lfc_col = "log2FoldChange",
  p_col = "pvalue",
  label_col = "label",
  title = "GSE249195 (D14 vs D0)\nVolcano (DESeq2)",
  out_prefix = "Fig7C_GSE249195_volcano",
  lfc_cut = 1,
  p_cut = 0.05
)

# Circos heatmap using vst normalized expression
vsd <- vst(dds, blind = TRUE)
mat_vst <- assay(vsd)

# pick top 20 genes by padj for heatmap
heat_ens_249195 <- res_249195_gene %>% arrange(padj) %>% head(20) %>% pull(ENSEMBL)
heat_labels_249195 <- res_249195_gene %>%
  filter(ENSEMBL %in% heat_ens_249195) %>%
  mutate(label = ifelse(is.na(SYMBOL) | SYMBOL == "", ENSEMBL, SYMBOL)) %>%
  distinct(ENSEMBL, .keep_all = TRUE)

mat_249195 <- t(mat_vst[heat_labels_249195$ENSEMBL, , drop = FALSE])
colnames(mat_249195) <- heat_labels_249195$label

plot_circos_heatmap(
  mat_samples_by_genes = mat_249195,
  split_factor = meta_249195$day,
  title = "GSE249195 (D14 vs D0)\nTop genes circos heatmap (vst)",
  out_prefix = "Fig7D_GSE249195_circos_heatmap"
)

cat("\nDone!\n")
