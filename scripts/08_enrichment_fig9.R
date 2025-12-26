# =============================================================================
# Candidate gene enrichment (Fig.9)
# - Fig.9A: GO BP dotplot
# - Fig.9B: GO CC dotplot
# - Fig.9C: GO MF dotplot
# - Fig.9D: KEGG dotplot
# - Fig.9E: Reactome dotplot
# Notes:
# - Prefer adj.P<0.05; if none, fallback to P<0.05; if still none, show top terms.
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(ReactomePA)
})

out_fig <- "results/figures"
out_data <- "results/data"
dir.create(out_fig, recursive = TRUE, showWarnings = FALSE)
dir.create(out_data, recursive = TRUE, showWarnings = FALSE)

cand_path <- file.path(out_data, "Fig8_candidate_genes.csv")
if (!file.exists(cand_path)) stop("Missing: ", cand_path)

cand_df <- read.csv(cand_path, stringsAsFactors = FALSE)
stopifnot("gene" %in% colnames(cand_df))
cand <- unique(na.omit(cand_df$gene))
cand <- cand[cand != ""]

if (length(cand) == 0) stop("No candidate genes found in ", cand_path)

cat("Candidate genes:", length(cand), "\n")
print(cand)

# -----------------------------------------------------------------------------
# Helpers
# -----------------------------------------------------------------------------
parse_ratio <- function(x) {
  if (is.numeric(x)) return(as.numeric(x))
  if (is.na(x) || !nzchar(x)) return(NA_real_)
  sp <- strsplit(x, "/", fixed = TRUE)[[1]]
  if (length(sp) != 2) return(NA_real_)
  as.numeric(sp[1]) / as.numeric(sp[2])
}

dotplot_df <- function(df, title) {
  if (is.null(df) || nrow(df) == 0) {
    return(
      ggplot() +
        theme_void() +
        labs(title = title, subtitle = "No enrichment terms")
    )
  }

  df <- df %>%
    mutate(GeneRatioNum = vapply(GeneRatio, parse_ratio, numeric(1))) %>%
    mutate(GeneRatioNum = ifelse(is.na(GeneRatioNum), Count / max(Count, na.rm = TRUE), GeneRatioNum))

  ggplot(df, aes(x = GeneRatioNum, y = reorder(Description, GeneRatioNum))) +
    geom_point(aes(size = Count, color = p.adjust), alpha = 0.85) +
    scale_color_gradient(low = "#d73027", high = "#4575b4", name = "adj.P") +
    scale_size_continuous(name = "Count") +
    theme_bw(base_size = 12) +
    labs(title = title, x = "GeneRatio", y = NULL)
}

select_terms <- function(df, top_n = 10) {
  if (is.null(df) || nrow(df) == 0) {
    return(list(df_show = df, rule = "no terms"))
  }

  df <- df %>% arrange(p.adjust, pvalue)
  df_adj <- df %>% filter(!is.na(p.adjust), p.adjust < 0.05)
  if (nrow(df_adj) > 0) {
    return(list(df_show = head(df_adj, top_n), rule = "adj.P<0.05"))
  }

  df_p <- df %>% filter(!is.na(pvalue), pvalue < 0.05)
  if (nrow(df_p) > 0) {
    return(list(df_show = head(df_p, top_n), rule = "P<0.05"))
  }

  list(df_show = head(df, top_n), rule = "top terms (no P<0.05)")
}

run_enrich <- function(obj, label, top_n = 10) {
  if (is.null(obj)) {
    return(list(df_all = data.frame(), df_show = data.frame(), rule = "error", plot = dotplot_df(NULL, label)))
  }
  df_all <- as.data.frame(obj)
  sel <- select_terms(df_all, top_n = top_n)
  p <- dotplot_df(sel$df_show, paste0(label, " (", sel$rule, ")"))
  list(df_all = df_all, df_show = sel$df_show, rule = sel$rule, plot = p)
}

# -----------------------------------------------------------------------------
# Map SYMBOL -> ENTREZID
# -----------------------------------------------------------------------------
map_df <- tryCatch({
  bitr(cand, fromType = "SYMBOL", toType = c("ENTREZID"), OrgDb = org.Hs.eg.db)
}, error = function(e) {
  warning("bitr mapping failed: ", conditionMessage(e))
  data.frame()
})

if (!all(c("SYMBOL", "ENTREZID") %in% colnames(map_df))) {
  stop("Failed to map candidate genes to ENTREZID; cannot run enrichment")
}

map_df <- map_df %>% distinct(SYMBOL, .keep_all = TRUE)
entrez <- unique(na.omit(map_df$ENTREZID))

cat("Mapped to ENTREZIDs:", length(entrez), "\n")

# -----------------------------------------------------------------------------
# Run enrichments (use loose cutoffs then apply rule selection for display)
# -----------------------------------------------------------------------------
cat("\n=== Running GO enrichment ===\n")
ego_bp <- tryCatch({
  enrichGO(gene = entrez, OrgDb = org.Hs.eg.db, ont = "BP", pvalueCutoff = 1, qvalueCutoff = 1, readable = TRUE)
}, error = function(e) {
  warning("GO BP failed: ", conditionMessage(e)); NULL
})

ego_cc <- tryCatch({
  enrichGO(gene = entrez, OrgDb = org.Hs.eg.db, ont = "CC", pvalueCutoff = 1, qvalueCutoff = 1, readable = TRUE)
}, error = function(e) {
  warning("GO CC failed: ", conditionMessage(e)); NULL
})

ego_mf <- tryCatch({
  enrichGO(gene = entrez, OrgDb = org.Hs.eg.db, ont = "MF", pvalueCutoff = 1, qvalueCutoff = 1, readable = TRUE)
}, error = function(e) {
  warning("GO MF failed: ", conditionMessage(e)); NULL
})

cat("\n=== Running KEGG enrichment ===\n")
ekegg_obj <- tryCatch({
  enrichKEGG(gene = entrez, organism = "hsa", pvalueCutoff = 1, qvalueCutoff = 1)
}, error = function(e) {
  warning("KEGG failed: ", conditionMessage(e)); NULL
})

if (is.null(ekegg_obj)) {
  # fallback: clusterProfiler internal KEGG data (if available)
  ekegg_obj <- tryCatch({
    enrichKEGG(gene = entrez, organism = "hsa", pvalueCutoff = 1, qvalueCutoff = 1, use_internal_data = TRUE)
  }, error = function(e) {
    warning("KEGG internal-data fallback failed: ", conditionMessage(e)); NULL
  })
}

cat("\n=== Running Reactome enrichment ===\n")
react_obj <- tryCatch({
  ReactomePA::enrichPathway(gene = entrez, organism = "human", pvalueCutoff = 1, qvalueCutoff = 1, readable = TRUE)
}, error = function(e) {
  warning("Reactome failed: ", conditionMessage(e)); NULL
})

# -----------------------------------------------------------------------------
# Prepare outputs
# -----------------------------------------------------------------------------
res_bp <- run_enrich(ego_bp, "Fig9A GO BP")
res_cc <- run_enrich(ego_cc, "Fig9B GO CC")
res_mf <- run_enrich(ego_mf, "Fig9C GO MF")
res_kegg <- run_enrich(ekegg_obj, "Fig9D KEGG")
res_react <- run_enrich(react_obj, "Fig9E Reactome")

# Save tables
write.csv(map_df, file.path(out_data, "Fig9_candidate_gene_symbol_to_entrez.csv"), row.names = FALSE)
write.csv(res_bp$df_all, file.path(out_data, "Fig9A_GO_BP_enrichment_all.csv"), row.names = FALSE)
write.csv(res_cc$df_all, file.path(out_data, "Fig9B_GO_CC_enrichment_all.csv"), row.names = FALSE)
write.csv(res_mf$df_all, file.path(out_data, "Fig9C_GO_MF_enrichment_all.csv"), row.names = FALSE)
write.csv(res_kegg$df_all, file.path(out_data, "Fig9D_KEGG_enrichment_all.csv"), row.names = FALSE)
write.csv(res_react$df_all, file.path(out_data, "Fig9E_Reactome_enrichment_all.csv"), row.names = FALSE)

summary_tbl <- data.frame(
  analysis = c("GO_BP", "GO_CC", "GO_MF", "KEGG", "Reactome"),
  n_terms = c(nrow(res_bp$df_all), nrow(res_cc$df_all), nrow(res_mf$df_all), nrow(res_kegg$df_all), nrow(res_react$df_all)),
  rule_used_for_plot = c(res_bp$rule, res_cc$rule, res_mf$rule, res_kegg$rule, res_react$rule),
  stringsAsFactors = FALSE
)
write.csv(summary_tbl, file.path(out_data, "Fig9_enrichment_summary.csv"), row.names = FALSE)

# Save plots
plots <- list(
  A = res_bp$plot,
  B = res_cc$plot,
  C = res_mf$plot,
  D = res_kegg$plot,
  E = res_react$plot
)

for (nm in names(plots)) {
  p <- plots[[nm]]
  png(file.path(out_fig, paste0("Fig9", nm, "_enrichment_dotplot.png")), width = 2400, height = 1800, res = 300)
  print(p)
  dev.off()

  pdf(file.path(out_fig, paste0("Fig9", nm, "_enrichment_dotplot.pdf")), width = 8, height = 6)
  print(p)
  dev.off()
}

cat("\nDone!\n")
