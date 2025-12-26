# =============================================================================
# Fig.19A Drug prediction (DSigDB) + gene–drug network
# Requirement (项目需求.md 3.19):
# - Drug prediction: DSigDB (Cytoscape for mRNA–drug network)
#
# Inputs:
# - results/data/Fig12_final_key_genes.csv (fallback: Fig11_key_genes.csv)
# Outputs:
# - results/figures/Fig19A_gene_drug_network.(png|pdf)
# - results/data/Fig19_DSigDB_enrichment_raw.csv
# - results/data/Fig19_gene_drug_edges.csv
# - results/data/Fig19_gene_drug_nodes.csv
# - results/data/Fig19_selected_drugs_per_gene.csv
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(igraph)
  library(ggraph)
  library(ggplot2)
  library(httr)
  library(jsonlite)
})

out_fig <- "results/figures"
out_data <- "results/data"
dir.create(out_fig, recursive = TRUE, showWarnings = FALSE)
dir.create(out_data, recursive = TRUE, showWarnings = FALSE)

key_path <- file.path(out_data, "Fig12_final_key_genes.csv")
if (!file.exists(key_path)) key_path <- file.path(out_data, "Fig11_key_genes.csv")
if (!file.exists(key_path)) stop("Missing key genes file: ", key_path)

key_df <- read.csv(key_path, stringsAsFactors = FALSE)
stopifnot("gene" %in% colnames(key_df))
key_genes <- unique(na.omit(key_df$gene))
key_genes <- key_genes[key_genes != ""]
if (length(key_genes) == 0) stop("No genes in ", key_path)
cat("Key genes:", paste(key_genes, collapse = ", "), "\n")

# -----------------------------------------------------------------------------
# Enrichr helpers
# -----------------------------------------------------------------------------
enrichr_add_list <- function(genes, description = "genes") {
  res <- httr::POST(
    "https://maayanlab.cloud/Enrichr/addList",
    body = list(list = paste(genes, collapse = "\n"), description = description),
    encode = "multipart"
  )
  httr::stop_for_status(res)
  js <- jsonlite::fromJSON(httr::content(res, as = "text", encoding = "UTF-8"))
  js$userListId
}

enrichr_dataset_statistics <- function() {
  res <- httr::GET("https://maayanlab.cloud/Enrichr/datasetStatistics")
  httr::stop_for_status(res)
  js <- jsonlite::fromJSON(httr::content(res, as = "text", encoding = "UTF-8"))
  js$statistics
}

enrichr_enrich <- function(userListId, library) {
  res <- httr::GET("https://maayanlab.cloud/Enrichr/enrich", query = list(userListId = userListId, backgroundType = library))
  httr::stop_for_status(res)
  js <- jsonlite::fromJSON(httr::content(res, as = "text", encoding = "UTF-8"))
  js[[library]]
}

split_genes <- function(x) {
  if (is.na(x) || !nzchar(x)) return(character())
  g <- unlist(strsplit(x, "[;,]"))
  g <- trimws(g)
  g[g != ""]
}

# Try to locate DSigDB library name
stats <- tryCatch(enrichr_dataset_statistics(), error = function(e) NULL)
lib <- "DSigDB"
if (!is.null(stats) && "libraryName" %in% colnames(stats)) {
  libs <- unique(stats$libraryName)
  if ("DSigDB" %in% libs) lib <- "DSigDB"
}

cat("Using Enrichr library:", lib, "\n")

userListId <- enrichr_add_list(key_genes, description = "Key genes for DSigDB")
raw <- enrichr_enrich(userListId, lib)

if (length(raw) == 0) {
  warning("No DSigDB enrichment returned; will output empty network")
  df <- data.frame()
} else {
  rows <- lapply(raw, function(x) unlist(x, use.names = FALSE))
  mat <- do.call(rbind, rows)
  df <- as.data.frame(mat, stringsAsFactors = FALSE)
  colnames(df)[1:min(ncol(df), 9)] <- c(
    "rank", "term", "pvalue", "zscore", "combined_score", "overlap_genes", "adj_pvalue", "old_pvalue", "old_adj_pvalue"
  )[1:min(ncol(df), 9)]

  for (nm in intersect(c("rank", "pvalue", "zscore", "combined_score", "adj_pvalue"), colnames(df))) {
    df[[nm]] <- suppressWarnings(as.numeric(df[[nm]]))
  }
  df <- df %>% arrange(adj_pvalue, desc(combined_score))
}

write.csv(df, file.path(out_data, "Fig19_DSigDB_enrichment_raw.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# Build gene–drug edges from overlap genes
# -----------------------------------------------------------------------------
edges <- data.frame(from = character(), to = character(), stringsAsFactors = FALSE)

if (nrow(df) > 0 && all(c("term", "overlap_genes") %in% colnames(df))) {
  n_terms <- min(30, nrow(df))
  df_top <- df %>% slice_head(n = n_terms)

  ed_list <- lapply(seq_len(nrow(df_top)), function(i) {
    drug <- df_top$term[i]
    og <- split_genes(df_top$overlap_genes[i])
    og <- intersect(og, key_genes)
    if (length(og) == 0) return(NULL)
    data.frame(from = og, to = drug, stringsAsFactors = FALSE)
  })

  edges <- bind_rows(ed_list)
}

write.csv(edges, file.path(out_data, "Fig19_gene_drug_edges.csv"), row.names = FALSE)

nodes <- data.frame(
  name = unique(c(edges$from, edges$to, key_genes)),
  type = ifelse(unique(c(edges$from, edges$to, key_genes)) %in% key_genes, "Gene", "Drug"),
  stringsAsFactors = FALSE
)
write.csv(nodes, file.path(out_data, "Fig19_gene_drug_nodes.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# Select one drug per gene (for docking)
# - Prefer terms whose overlap contains that gene.
# - If none, fallback to the top-ranked term overall.
# -----------------------------------------------------------------------------
clean_drug_name <- function(term) {
  if (is.na(term) || !nzchar(term)) return(NA_character_)
  # remove trailing database/codes like "CTD 00006973"
  x <- gsub("\\s+CTD\\s+\\d+.*$", "", term, ignore.case = TRUE)
  x <- trimws(x)
  x
}

sel_rows <- list()

for (g in key_genes) {
  method <- NA_character_
  term <- NA_character_

  if (nrow(df) > 0 && all(c("term", "overlap_genes", "adj_pvalue", "combined_score") %in% colnames(df))) {
    hit <- df %>%
      filter(sapply(overlap_genes, function(x) g %in% split_genes(x)))

    if (nrow(hit) > 0) {
      hit <- hit %>% arrange(adj_pvalue, desc(combined_score))
      term <- hit$term[1]
      method <- "per-gene_top_by_adjP"
    } else {
      term <- df$term[1]
      method <- "fallback_global_top"
    }
  } else {
    method <- "no_enrichment"
  }

  sel_rows[[g]] <- data.frame(
    gene = g,
    selected_term = term,
    selected_drug_name = clean_drug_name(term),
    selection_method = method,
    stringsAsFactors = FALSE
  )
}

sel_df <- bind_rows(sel_rows)
write.csv(sel_df, file.path(out_data, "Fig19_selected_drugs_per_gene.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# Plot Fig19A network
# -----------------------------------------------------------------------------
if (nrow(edges) == 0) {
  p <- ggplot() + theme_void() +
    labs(title = "Fig19A Gene–drug network (DSigDB)", subtitle = "No edges (small gene list / limited DSigDB overlap)")
} else {
  gnet <- igraph::graph_from_data_frame(edges, directed = FALSE, vertices = nodes)
  p <- ggraph(gnet, layout = "fr") +
    geom_edge_link(alpha = 0.35, color = "grey60") +
    geom_node_point(aes(color = type), size = 5) +
    geom_node_text(aes(label = name), repel = TRUE, size = 3) +
    scale_color_manual(values = c(Gene = "#fb8072", Drug = "#80b1d3")) +
    theme_void() +
    labs(title = "Fig19A Gene–drug network (DSigDB)", subtitle = paste0("Top terms: ", min(30, nrow(df))))
}

ggsave(file.path(out_fig, "Fig19A_gene_drug_network.png"), p, width = 11, height = 8, dpi = 300)

ggsave(file.path(out_fig, "Fig19A_gene_drug_network.pdf"), p, width = 11, height = 8)

cat("\nDone!\n")
