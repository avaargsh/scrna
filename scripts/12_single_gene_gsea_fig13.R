# =============================================================================
# Single-gene GSEA (Fig.13)
# - Dataset: GSE25401 (train)
# - Gene sets: MsigDB C2:CP:KEGG (via msigdbr)
# - Ranking: Spearman correlation (key gene vs all genes)
# - Filters: |NES|>1, FDR<0.25, P<0.05; show Top10 by |NES| (per gene)
# Outputs:
# - results/figures/Fig13_single_gene_GSEA.(png|pdf)
# - results/data/Fig13_<gene>_GSEA_full.csv
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(clusterProfiler)
  library(msigdbr)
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

key_df <- read.csv(key_path, stringsAsFactors = FALSE)
stopifnot("gene" %in% colnames(key_df))
key_genes <- unique(na.omit(key_df$gene))
key_genes <- key_genes[key_genes != ""]

if (length(key_genes) == 0) stop("No key genes found in ", key_path)

obj <- readRDS(expr_rds)
expr <- obj$expr # genes x samples

key_genes <- intersect(key_genes, rownames(expr))
if (length(key_genes) == 0) stop("None of the key genes are present in expression matrix")

cat("Key genes for GSEA:", paste(key_genes, collapse = ", "), "\n")

# -----------------------------------------------------------------------------
# Load gene sets (MsigDB C2:CP:KEGG)
# -----------------------------------------------------------------------------
# msigdbr API changed; use collection/subcollection
# KEGG is now split; CP:KEGG_LEGACY is closest to the classic c2.cp.kegg sets
msig <- msigdbr::msigdbr(
  species = "Homo sapiens",
  collection = "C2",
  subcollection = "CP:KEGG_LEGACY"
)
term2gene <- msig %>% dplyr::select(gs_name, gene_symbol) %>% distinct()

cat("Gene sets:", length(unique(term2gene$gs_name)), "\n")

# -----------------------------------------------------------------------------
# Per-gene GSEA
# -----------------------------------------------------------------------------
plots <- list()

for (g in key_genes) {
  cat("\n=== GSEA for ", g, " ===\n", sep = "")
  y <- as.numeric(expr[g, ])

  # Spearman correlation of every gene with g
  cors <- suppressWarnings(cor(t(expr), y, method = "spearman", use = "pairwise.complete.obs"))
  cors <- as.numeric(cors)
  names(cors) <- rownames(expr)
  cors <- cors[!is.na(cors)]

  cors <- sort(cors, decreasing = TRUE)

  gsea_res <- tryCatch({
    clusterProfiler::GSEA(
      geneList = cors,
      TERM2GENE = term2gene,
      pvalueCutoff = 1,
      verbose = FALSE
    )
  }, error = function(e) {
    warning("GSEA failed for ", g, ": ", conditionMessage(e))
    NULL
  })

  if (is.null(gsea_res)) {
    plots[[g]] <- ggplot() + theme_void() + labs(title = paste0(g, " GSEA failed"))
    next
  }

  df_all <- as.data.frame(gsea_res)
  write.csv(df_all, file.path(out_data, paste0("Fig13_", g, "_GSEA_full.csv")), row.names = FALSE)

  df_show <- df_all %>%
    filter(!is.na(NES), !is.na(pvalue), !is.na(p.adjust)) %>%
    filter(abs(NES) > 1, p.adjust < 0.25, pvalue < 0.05) %>%
    mutate(absNES = abs(NES)) %>%
    arrange(desc(absNES)) %>%
    slice_head(n = 10)

  if (nrow(df_show) == 0) {
    # fallback: show top10 by |NES|
    df_show <- df_all %>%
      filter(!is.na(NES)) %>%
      mutate(absNES = abs(NES)) %>%
      arrange(desc(absNES)) %>%
      slice_head(n = 10)
    subtitle <- "Top10 by |NES| (no term passed filters)"
  } else {
    subtitle <- "|NES|>1, FDR<0.25, P<0.05"
  }

  # shorten pathway names for plotting
  df_show <- df_show %>%
    mutate(Description = gsub("^KEGG_", "", Description)) %>%
    mutate(Description = ifelse(nchar(Description) > 45, paste0(substr(Description, 1, 42), "..."), Description))

  p <- ggplot(df_show, aes(x = reorder(Description, NES), y = NES, fill = NES)) +
    geom_col() +
    coord_flip() +
    scale_fill_gradient2(low = "#4575b4", mid = "white", high = "#d73027", midpoint = 0) +
    theme_bw(base_size = 12) +
    theme(legend.position = "none") +
    labs(title = paste0("Fig13 ", g), subtitle = subtitle, x = NULL, y = "NES")

  plots[[g]] <- p
}

# Combine plots
p_all <- wrap_plots(plots, ncol = 1)

ggsave(file.path(out_fig, "Fig13_single_gene_GSEA.png"), p_all, width = 9, height = max(4, 3 * length(plots)), dpi = 300)
ggsave(file.path(out_fig, "Fig13_single_gene_GSEA.pdf"), p_all, width = 9, height = max(4, 3 * length(plots)))

cat("\nDone!\n")
