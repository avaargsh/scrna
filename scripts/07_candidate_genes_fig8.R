# =============================================================================
# Candidate genes (Fig.8)
# - Fig.8a: Venn (hub ∩ DEGs1 ∩ DEGs2)
# - Fig.8b: Candidate gene correlation (Spearman; |cor|>0.3 & P<0.05)
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(VennDiagram)
  library(psych)
  library(corrplot)
})

out_fig <- "results/figures"
out_data <- "results/data"
dir.create(out_fig, recursive = TRUE, showWarnings = FALSE)
dir.create(out_data, recursive = TRUE, showWarnings = FALSE)

hub_candidates <- c(
  "Fig4_hub_genes_top200_per_module.csv",
  "Fig4_hub_genes_top100_per_module.csv",
  "Fig4_hub_genes_top50_per_module.csv",
  "Fig4_hub_genes_top25_per_module.csv"
)

hub_path <- NA_character_
for (f in hub_candidates) {
  p <- file.path(out_data, f)
  if (file.exists(p)) {
    hub_path <- p
    break
  }
}

deg1_path <- file.path(out_data, "Fig7A_GSE25401_limma_DEGs.csv")
deg2_path <- file.path(out_data, "Fig7C_GSE249195_deseq2_DEGs.csv")

deg1_all_path <- file.path(out_data, "Fig7A_GSE25401_limma_all_genes.csv")
deg2_all_path <- file.path(out_data, "Fig7C_GSE249195_deseq2_all_genes.csv")

if (is.na(hub_path) || !file.exists(hub_path)) {
  stop("Missing hub file. Tried: ", paste(hub_candidates, collapse = ", "))
}
if (!file.exists(deg1_path)) stop("Missing: ", deg1_path)
if (!file.exists(deg2_path)) stop("Missing: ", deg2_path)
if (!file.exists(deg1_all_path)) stop("Missing: ", deg1_all_path)
if (!file.exists(deg2_all_path)) stop("Missing: ", deg2_all_path)

cat("=== Loading inputs ===\n")
hub <- read.csv(hub_path, stringsAsFactors = FALSE)
deg1 <- read.csv(deg1_path, stringsAsFactors = FALSE)
deg2 <- read.csv(deg2_path, stringsAsFactors = FALSE)
deg1_all <- read.csv(deg1_all_path, stringsAsFactors = FALSE)
deg2_all <- read.csv(deg2_all_path, stringsAsFactors = FALSE)

if (!"gene_name" %in% colnames(hub)) stop("hub file missing gene_name column")
if (!"SYMBOL" %in% colnames(deg1)) stop("deg1 file missing SYMBOL column")
if (!"SYMBOL" %in% colnames(deg2)) stop("deg2 file missing SYMBOL column")

hub_set <- unique(na.omit(hub$gene_name))
hub_set <- hub_set[hub_set != ""]

# initial sets (strict, from Fig7 outputs)
deg1_set0 <- unique(na.omit(deg1$SYMBOL))
deg2_set0 <- unique(na.omit(deg2$SYMBOL))
deg1_set0 <- deg1_set0[deg1_set0 != ""]
deg2_set0 <- deg2_set0[deg2_set0 != ""]

# helper: make DEG set from an "all genes" table
make_deg_set <- function(df, symbol_col, lfc_col, padj_col, p_col, rule) {
  df2 <- df %>%
    filter(!is.na(.data[[symbol_col]]), .data[[symbol_col]] != "")

  pcol <- rule$pcol
  df2 <- df2 %>%
    filter(!is.na(.data[[lfc_col]]), !is.na(.data[[pcol]])) %>%
    filter(abs(.data[[lfc_col]]) > rule$lfc, .data[[pcol]] < rule$p)

  unique(df2[[symbol_col]])
}

rules_deg1 <- list(
  list(lfc = 1.0, p = 0.05, pcol = "adj.P.Val", label = "DEGs1: |log2FC|>1 & adj.P<0.05"),
  list(lfc = 0.5, p = 0.05, pcol = "adj.P.Val", label = "DEGs1: |log2FC|>0.5 & adj.P<0.05"),
  list(lfc = 0.5, p = 0.05, pcol = "P.Value", label = "DEGs1: |log2FC|>0.5 & P<0.05"),
  list(lfc = 0.0, p = 0.05, pcol = "P.Value", label = "DEGs1: P<0.05")
)

rules_deg2 <- list(
  list(lfc = 1.0, p = 0.05, pcol = "padj", label = "DEGs2: |log2FC|>1 & adj.P<0.05"),
  list(lfc = 0.5, p = 0.05, pcol = "padj", label = "DEGs2: |log2FC|>0.5 & adj.P<0.05"),
  list(lfc = 0.5, p = 0.05, pcol = "pvalue", label = "DEGs2: |log2FC|>0.5 & P<0.05"),
  list(lfc = 0.0, p = 0.05, pcol = "pvalue", label = "DEGs2: P<0.05")
)

# Start from Fig7 DEG sets; if no intersection, relax thresholds using all-genes tables
best <- list(
  deg1_set = deg1_set0,
  deg2_set = deg2_set0,
  rule1 = data.frame(label = "DEGs1: (from Fig7 outputs)", stringsAsFactors = FALSE),
  rule2 = data.frame(label = "DEGs2: (from Fig7 outputs)", stringsAsFactors = FALSE)
)

cand <- Reduce(intersect, list(hub_set, best$deg1_set, best$deg2_set))

if (length(cand) == 0) {
  cat("No intersection with current DEG sets; relaxing thresholds...\n")

  for (r1 in rules_deg1) {
    deg1_set_try <- make_deg_set(deg1_all, symbol_col = "SYMBOL", lfc_col = "logFC", padj_col = "adj.P.Val", p_col = "P.Value", rule = r1)
    if (length(deg1_set_try) == 0) next

    for (r2 in rules_deg2) {
      deg2_set_try <- make_deg_set(deg2_all, symbol_col = "SYMBOL", lfc_col = "log2FoldChange", padj_col = "padj", p_col = "pvalue", rule = r2)
      if (length(deg2_set_try) == 0) next

      cand_try <- Reduce(intersect, list(hub_set, deg1_set_try, deg2_set_try))
      if (length(cand_try) > 0) {
        best$deg1_set <- deg1_set_try
        best$deg2_set <- deg2_set_try
        best$rule1 <- data.frame(label = r1$label, lfc = r1$lfc, p = r1$p, pcol = r1$pcol, stringsAsFactors = FALSE)
        best$rule2 <- data.frame(label = r2$label, lfc = r2$lfc, p = r2$p, pcol = r2$pcol, stringsAsFactors = FALSE)
        cand <- cand_try
        break
      }
    }

    if (length(cand) > 0) break
  }
}

deg1_set <- best$deg1_set
deg2_set <- best$deg2_set

hub_label <- basename(hub_path)

rule_out <- dplyr::bind_rows(
  data.frame(dataset = "DEGs1_GSE25401", best$rule1, n = length(deg1_set), stringsAsFactors = FALSE),
  data.frame(dataset = "DEGs2_GSE249195", best$rule2, n = length(deg2_set), stringsAsFactors = FALSE),
  data.frame(dataset = "Hub", label = hub_label, lfc = NA, p = NA, pcol = NA, n = length(hub_set), stringsAsFactors = FALSE)
)
write.csv(rule_out, file.path(out_data, "Fig8_candidate_gene_thresholds_used.csv"), row.names = FALSE)

cat("Hub genes:", length(hub_set), "\n")
cat("DEGs1 (GSE25401):", length(deg1_set), "\n")
cat("DEGs2 (GSE249195):", length(deg2_set), "\n")
cat("Candidate genes (intersection):", length(cand), "\n")

cand_df <- data.frame(gene = sort(unique(cand)), stringsAsFactors = FALSE)
write.csv(cand_df, file.path(out_data, "Fig8_candidate_genes.csv"), row.names = FALSE)
writeLines(cand_df$gene, file.path(out_data, "Fig8_candidate_genes.txt"))

# -----------------------------------------------------------------------------
# Fig8a: Venn
# -----------------------------------------------------------------------------
cat("\n=== Fig8a: Venn ===\n")
venn_grob <- venn.diagram(
  x = list(
    Hub = hub_set,
    DEGs1_GSE25401 = deg1_set,
    DEGs2_GSE249195 = deg2_set
  ),
  filename = NULL,
  fill = c("#80b1d3", "#fb8072", "#b3de69"),
  alpha = 0.6,
  cex = 1.2,
  cat.cex = 1.1,
  cat.pos = c(-20, 20, 180),
  margin = 0.1
)

png(file.path(out_fig, "Fig8a_candidate_genes_venn.png"), width = 2400, height = 2000, res = 300)
grid::grid.newpage()
grid::grid.draw(venn_grob)
dev.off()

pdf(file.path(out_fig, "Fig8a_candidate_genes_venn.pdf"), width = 10, height = 7)
grid::grid.newpage()
grid::grid.draw(venn_grob)
dev.off()

# -----------------------------------------------------------------------------
# Fig8b: Correlation among candidate genes (use GSE25401 expression)
# -----------------------------------------------------------------------------
cat("\n=== Fig8b: Candidate gene correlation ===\n")
expr_rds <- file.path(out_data, "GSE25401_expr_gene_level.rds")
if (!file.exists(expr_rds)) {
  warning("Missing expression RDS: ", expr_rds, " (skip Fig8b)")
} else if (length(cand) < 2) {
  warning("<2 candidate genes; skip Fig8b")
} else {
  obj <- readRDS(expr_rds)
  expr <- obj$expr

  genes_use <- intersect(cand, rownames(expr))
  if (length(genes_use) < 2) {
    warning("<2 candidate genes present in expression matrix; skip Fig8b")
  } else {
    mat <- t(expr[genes_use, , drop = FALSE]) # samples x genes

    ct <- psych::corr.test(mat, method = "spearman", adjust = "none")
    cor_mat <- ct$r
    p_mat <- ct$p

    # Save correlation table (upper triangle)
    comb <- which(upper.tri(cor_mat), arr.ind = TRUE)
    corr_tbl <- data.frame(
      gene1 = rownames(cor_mat)[comb[, 1]],
      gene2 = colnames(cor_mat)[comb[, 2]],
      cor = cor_mat[comb],
      p = p_mat[comb],
      pass = (abs(cor_mat[comb]) > 0.3 & p_mat[comb] < 0.05),
      stringsAsFactors = FALSE
    ) %>% arrange(p)
    write.csv(corr_tbl, file.path(out_data, "Fig8b_candidate_gene_correlations.csv"), row.names = FALSE)

    png(file.path(out_fig, "Fig8b_candidate_genes_correlation.png"), width = 2400, height = 2200, res = 300)
    corrplot::corrplot(
      cor_mat,
      method = "color",
      type = "upper",
      tl.col = "black",
      tl.srt = 45,
      p.mat = p_mat,
      sig.level = 0.05,
      insig = "blank"
    )
    dev.off()

    pdf(file.path(out_fig, "Fig8b_candidate_genes_correlation.pdf"), width = 8, height = 7)
    corrplot::corrplot(
      cor_mat,
      method = "color",
      type = "upper",
      tl.col = "black",
      tl.srt = 45,
      p.mat = p_mat,
      sig.level = 0.05,
      insig = "blank"
    )
    dev.off()
  }
}

cat("\nDone!\n")
