# =============================================================================
# PPI network (Fig.10)
# - Source: STRING (API)
# - Default interaction score threshold: >0.4 (required_score=400)
# - If no edges, relax to 0.15 (required_score=150)
# Outputs:
# - results/figures/Fig10_STRING_PPI_network.(png|pdf)
# - results/data/Fig10_STRING_edges.csv
# - results/data/Fig10_STRING_nodes.csv
# - results/data/Fig10_STRING_params.csv
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(igraph)
})

out_fig <- "results/figures"
out_data <- "results/data"
dir.create(out_fig, recursive = TRUE, showWarnings = FALSE)
dir.create(out_data, recursive = TRUE, showWarnings = FALSE)

cand_path <- file.path(out_data, "Fig8_candidate_genes.csv")
if (!file.exists(cand_path)) stop("Missing: ", cand_path)

cand_df <- read.csv(cand_path, stringsAsFactors = FALSE)
stopifnot("gene" %in% colnames(cand_df))
genes <- unique(na.omit(cand_df$gene))
genes <- genes[genes != ""]

if (length(genes) == 0) stop("No candidate genes in ", cand_path)

cat("Candidate genes:", length(genes), "\n")
print(ggenes <- genes)

# -----------------------------------------------------------------------------
# Query STRING API
# -----------------------------------------------------------------------------
fetch_string_network <- function(genes, required_score = 400, species = 9606) {
  ids <- URLencode(paste(genes, collapse = "\r"), reserved = TRUE)
  url <- paste0(
    "https://string-db.org/api/tsv/network?identifiers=", ids,
    "&species=", species,
    "&required_score=", required_score,
    "&caller_identity=warp_agent"
  )

  lines <- tryCatch(readLines(url, warn = FALSE), error = function(e) character())
  if (length(lines) < 2) {
    return(data.frame())
  }
  con <- textConnection(lines)
  on.exit(close(con), add = TRUE)
  df <- tryCatch(read.delim(con, stringsAsFactors = FALSE, check.names = FALSE), error = function(e) data.frame())
  df
}

edges <- fetch_string_network(ggenes, required_score = 400)
required_score_used <- 400

if (nrow(edges) == 0) {
  cat("No STRING edges at required_score=400; relaxing to 150...\n")
  edges <- fetch_string_network(ggenes, required_score = 150)
  required_score_used <- 150
}

# Keep only interactions among input genes (STRING can include extra interactors)
if (nrow(edges) > 0) {
  if (all(c("preferredName_A", "preferredName_B") %in% colnames(edges))) {
    edges <- edges %>%
      filter(preferredName_A %in% ggenes, preferredName_B %in% ggenes)
  }
}

cat("Edges returned:", nrow(edges), "\n")

# -----------------------------------------------------------------------------
# Build graph
# -----------------------------------------------------------------------------
if (nrow(edges) > 0 && all(c("preferredName_A", "preferredName_B") %in% colnames(edges))) {
  edf <- edges %>%
    transmute(
      from = preferredName_A,
      to = preferredName_B,
      score = if ("score" %in% colnames(edges)) as.numeric(score) else NA_real_
    ) %>%
    filter(!is.na(from), !is.na(to), from != "", to != "")

  g <- igraph::graph_from_data_frame(edf, directed = FALSE, vertices = data.frame(name = ggenes))
} else {
  g <- igraph::make_empty_graph(n = length(ggenes), directed = FALSE)
  V(g)$name <- ggenes
  edf <- data.frame(from = character(), to = character(), score = numeric(), stringsAsFactors = FALSE)
}

# nodes table
nodes <- data.frame(name = V(g)$name, stringsAsFactors = FALSE)

write.csv(edf, file.path(out_data, "Fig10_STRING_edges.csv"), row.names = FALSE)
write.csv(nodes, file.path(out_data, "Fig10_STRING_nodes.csv"), row.names = FALSE)
write.csv(
  data.frame(
    required_score_used = required_score_used,
    n_input_genes = length(ggenes),
    n_nodes = igraph::vcount(g),
    n_edges = igraph::ecount(g),
    stringsAsFactors = FALSE
  ),
  file.path(out_data, "Fig10_STRING_params.csv"),
  row.names = FALSE
)

# -----------------------------------------------------------------------------
# Plot
# -----------------------------------------------------------------------------
set.seed(1)
lay <- igraph::layout_with_fr(g)

# edge widths (score is 0-1 in API; if NA, use 1)
ew <- rep(1, igraph::ecount(g))
if (igraph::ecount(g) > 0 && "score" %in% colnames(edf)) {
  sc <- edf$score
  if (all(is.na(sc))) {
    ew <- rep(1, length(sc))
  } else {
    sc[is.na(sc)] <- min(sc, na.rm = TRUE)
    ew <- 1 + 6 * (sc - min(sc)) / (max(sc) - min(sc) + 1e-6)
  }
}

plot_fun <- function() {
  plot(
    g,
    layout = lay,
    vertex.color = "#80b1d3",
    vertex.frame.color = "grey30",
    vertex.size = 28,
    vertex.label.color = "black",
    vertex.label.cex = 1.0,
    edge.color = "grey60",
    edge.width = ew,
    main = paste0("STRING PPI (required_score=", required_score_used, ")")
  )
}

png(file.path(out_fig, "Fig10_STRING_PPI_network.png"), width = 2400, height = 2000, res = 300)
plot_fun()
dev.off()

pdf(file.path(out_fig, "Fig10_STRING_PPI_network.pdf"), width = 9, height = 7)
plot_fun()
dev.off()

cat("\nDone!\n")
