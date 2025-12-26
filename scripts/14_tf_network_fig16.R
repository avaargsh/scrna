# =============================================================================
# TF prediction network (Fig.16)
# Requirement: NetworkAnalyst + JASPAR (manual web workflow).
# Here we provide a reproducible, programmatic alternative using Enrichr JASPAR
# library to infer TFs associated with the key-gene list.
#
# Inputs:
# - results/data/Fig12_final_key_genes.csv
# Outputs:
# - results/figures/Fig16_TF_network.(png|pdf)
# - results/data/Fig16_TF_enrichment_raw.csv
# - results/data/Fig16_TF_gene_edges.csv
# - results/data/Fig16_TF_nodes.csv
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
genes <- unique(na.omit(key_df$gene))
genes <- genes[genes != ""]
if (length(genes) == 0) stop("No genes in ", key_path)

cat("Key genes:", paste(genes, collapse = ", "), "\n")

# -----------------------------------------------------------------------------
# Enrichr helpers
# -----------------------------------------------------------------------------
enrichr_add_list <- function(genes, description = "key genes") {
  url <- "https://maayanlab.cloud/Enrichr/addList"
  res <- httr::POST(
    url,
    body = list(list = paste(genes, collapse = "\n"), description = description),
    encode = "multipart"
  )
  httr::stop_for_status(res)
  txt <- httr::content(res, as = "text", encoding = "UTF-8")
  js <- jsonlite::fromJSON(txt)
  js$userListId
}

enrichr_dataset_statistics <- function() {
  url <- "https://maayanlab.cloud/Enrichr/datasetStatistics"
  res <- httr::GET(url)
  httr::stop_for_status(res)
  txt <- httr::content(res, as = "text", encoding = "UTF-8")
  js <- jsonlite::fromJSON(txt)
  js$statistics
}

enrichr_enrich <- function(userListId, library) {
  url <- "https://maayanlab.cloud/Enrichr/enrich"
  res <- httr::GET(url, query = list(userListId = userListId, backgroundType = library))
  httr::stop_for_status(res)
  txt <- httr::content(res, as = "text", encoding = "UTF-8")
  js <- jsonlite::fromJSON(txt)
  js[[library]]
}

# Pick a JASPAR library if available
stats <- tryCatch(enrichr_dataset_statistics(), error = function(e) NULL)
lib <- NA_character_

if (!is.null(stats) && "libraryName" %in% colnames(stats)) {
  libs <- unique(stats$libraryName)
  preferred <- c("JASPAR2024", "JASPAR2022", "JASPAR2020", "JASPAR2016")
  lib <- preferred[preferred %in% libs][1]
  if (is.na(lib)) {
    lib <- libs[grepl("JASPAR", libs, ignore.case = TRUE)][1]
  }
}

if (is.na(lib) || !nzchar(lib)) {
  warning("Could not auto-detect JASPAR library from Enrichr; falling back to ChEA_2022")
  lib <- "ChEA_2022"
}

cat("Using Enrichr library: ", lib, "\n", sep = "")

userListId <- enrichr_add_list(genes, description = "Key genes for TF enrichment")
raw <- enrichr_enrich(userListId, lib)

if (length(raw) == 0) stop("No enrichment results returned from Enrichr")

# Enrichr result format: list of rows (each row is a list of length 9).
# NOTE: overlap_genes (field 6) can itself be a vector of genes; collapse it to
# a single ';'-separated string before unlisting to keep a consistent width.
rows <- lapply(raw, function(x) {
  x <- as.list(x)
  if (length(x) < 9) return(NULL)

  og <- x[[6]]
  if (is.null(og)) {
    og <- NA_character_
  } else if (length(og) > 1) {
    og <- paste(og, collapse = ";")
  }
  x[[6]] <- og

  x <- x[1:9]
  unlist(x, use.names = FALSE)
})
rows <- Filter(Negate(is.null), rows)
mat <- do.call(rbind, rows)
df <- as.data.frame(mat, stringsAsFactors = FALSE)

colnames(df)[1:min(ncol(df), 9)] <- c(
  "rank", "term", "pvalue", "zscore", "combined_score", "overlap_genes", "adj_pvalue", "old_pvalue", "old_adj_pvalue"
)[1:min(ncol(df), 9)]

# numeric conversions
for (nm in intersect(c("rank", "pvalue", "zscore", "combined_score", "adj_pvalue"), colnames(df))) {
  df[[nm]] <- suppressWarnings(as.numeric(df[[nm]]))
}

df <- df %>% arrange(adj_pvalue, desc(combined_score))
write.csv(df, file.path(out_data, "Fig16_TF_enrichment_raw.csv"), row.names = FALSE)

# Build gene-TF edges from overlap genes
n_tf <- min(30, nrow(df))
df_top <- df %>% slice_head(n = n_tf)

split_genes <- function(x) {
  if (is.na(x) || !nzchar(x)) return(character())
  # Enrichr uses semicolon; sometimes comma
  g <- unlist(strsplit(x, "[;,]"))
  g <- trimws(g)
  g[g != ""]
}

edges <- lapply(seq_len(nrow(df_top)), function(i) {
  tf <- df_top$term[i]
  gs <- split_genes(df_top$overlap_genes[i])
  gs <- intersect(gs, genes)
  if (length(gs) == 0) return(NULL)
  data.frame(from = gs, to = tf, stringsAsFactors = FALSE)
})

edges <- bind_rows(edges)
if (nrow(edges) == 0) {
  warning("No overlap genes found in top TF terms; will plot genes only")
}

write.csv(edges, file.path(out_data, "Fig16_TF_gene_edges.csv"), row.names = FALSE)

nodes <- data.frame(
  name = unique(c(edges$from, edges$to, genes)),
  type = ifelse(unique(c(edges$from, edges$to, genes)) %in% genes, "Gene", "TF"),
  stringsAsFactors = FALSE
)
write.csv(nodes, file.path(out_data, "Fig16_TF_nodes.csv"), row.names = FALSE)

# Plot network
if (nrow(edges) > 0) {
  g <- igraph::graph_from_data_frame(edges, directed = FALSE, vertices = nodes)

  p <- ggraph(g, layout = "fr") +
    geom_edge_link(alpha = 0.4, color = "grey60") +
    geom_node_point(aes(color = type), size = 5) +
    geom_node_text(aes(label = name), repel = TRUE, size = 3) +
    scale_color_manual(values = c(Gene = "#fb8072", TF = "#80b1d3")) +
    theme_void() +
    labs(title = "Fig16 TF–mRNA network (Enrichr)", subtitle = paste0("Library: ", lib, "; top terms: ", n_tf))
} else {
  p <- ggplot() + theme_void() + labs(title = "Fig16 TF–mRNA network", subtitle = "No edges")
}

ggsave(file.path(out_fig, "Fig16_TF_network.png"), p, width = 10, height = 7, dpi = 300)
ggsave(file.path(out_fig, "Fig16_TF_network.pdf"), p, width = 10, height = 7)

cat("\nDone!\n")
