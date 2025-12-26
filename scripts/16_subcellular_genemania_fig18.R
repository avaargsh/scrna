# =============================================================================
# Fig.18 Subcellular localization + GeneMANIA network (key genes)
# Requirement (项目需求.md 3.18):
# - Localization: mRNALocator (website appears unavailable); we use UniProt CC 'Subcellular location'
#   as a reproducible alternative.
# - Download protein sequences (FASTA).
# - Interaction network: GeneMANIA; we provide a reproducible alternative using STRING expanded network.
#
# Inputs:
# - results/data/Fig12_final_key_genes.csv (fallback: Fig11_key_genes.csv)
# Outputs:
# - results/figures/Fig18A_subcellular_localization.(png|pdf)
# - results/data/Fig18A_uniprot_subcellular_location.csv
# - results/data/Fig18_protein_sequences/*.fasta
# - results/figures/Fig18B_interaction_network.(png|pdf)
# - results/data/Fig18B_STRING_edges.csv
# - results/data/Fig18B_STRING_nodes.csv
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(httr)
  library(igraph)
  library(ggraph)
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
# Fig18A: UniProt subcellular location + protein FASTA export
# -----------------------------------------------------------------------------
uniprot_search <- function(gene) {
  q <- paste0("gene_exact:", gene, " AND organism_id:9606 AND reviewed:true")
  r <- httr::RETRY(
    "GET",
    "https://rest.uniprot.org/uniprotkb/search",
    query = list(query = q, format = "tsv", fields = "accession,protein_name,cc_subcellular_location"),
    times = 4,
    pause_base = 2,
    pause_cap = 12
  )
  httr::stop_for_status(r)
  txt <- httr::content(r, as = "text", encoding = "UTF-8")
  lines <- strsplit(txt, "\n")[[1]]
  if (length(lines) < 2) return(data.frame())
  con <- textConnection(lines)
  on.exit(close(con), add = TRUE)
  read.delim(con, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)
}

classify_locations <- function(loc_txt) {
  if (is.na(loc_txt) || !nzchar(loc_txt)) return(character())
  x <- tolower(loc_txt)
  cats <- character()
  add <- function(cat) cats <<- unique(c(cats, cat))

  if (grepl("secreted|extracellular", x)) add("Extracellular/Secreted")
  if (grepl("cell membrane|plasma membrane|cell surface|membrane", x)) add("Membrane")
  if (grepl("cytoplasm", x)) add("Cytoplasm")
  if (grepl("nucleus|nuclear", x)) add("Nucleus")
  if (grepl("endoplasmic reticulum|er ", x)) add("ER")
  if (grepl("golgi", x)) add("Golgi")
  if (grepl("mitochond", x)) add("Mitochondrion")
  if (grepl("lysosom", x)) add("Lysosome")

  if (length(cats) == 0) cats <- "Other/Unknown"
  cats
}

loc_rows <- lapply(key_genes, function(g) {
  df <- uniprot_search(g)
  if (nrow(df) == 0) {
    return(data.frame(gene = g, accession = NA_character_, protein_name = NA_character_, subcellular_location = NA_character_, stringsAsFactors = FALSE))
  }
  # take the first reviewed match
  df1 <- df[1, , drop = FALSE]
  data.frame(
    gene = g,
    accession = df1[["Entry"]],
    protein_name = df1[["Protein names"]],
    subcellular_location = df1[["Subcellular location [CC]"]],
    stringsAsFactors = FALSE
  )
})

loc_df <- bind_rows(loc_rows)
write.csv(loc_df, file.path(out_data, "Fig18A_uniprot_subcellular_location.csv"), row.names = FALSE)

# Export FASTA sequences (UniProt) for each accession
fasta_dir <- file.path(out_data, "Fig18_protein_sequences")
dir.create(fasta_dir, recursive = TRUE, showWarnings = FALSE)

for (i in seq_len(nrow(loc_df))) {
  acc <- loc_df$accession[i]
  g <- loc_df$gene[i]
  if (is.na(acc) || !nzchar(acc)) next

  r <- httr::RETRY(
    "GET",
    paste0("https://rest.uniprot.org/uniprotkb/", acc, ".fasta"),
    times = 4,
    pause_base = 2,
    pause_cap = 12
  )
  httr::stop_for_status(r)
  fasta <- httr::content(r, as = "text", encoding = "UTF-8")
  out_fa <- file.path(fasta_dir, paste0(g, "_", acc, ".fasta"))
  writeLines(fasta, out_fa)
}

# Build gene x compartment matrix for plotting
loc_long <- loc_df %>%
  mutate(compartments = lapply(subcellular_location, classify_locations)) %>%
  tidyr::unnest_longer(compartments) %>%
  distinct(gene, compartments)

# Make stable order
comp_levels <- c(
  "Extracellular/Secreted", "Membrane", "Cytoplasm", "Nucleus", "ER", "Golgi", "Mitochondrion", "Lysosome", "Other/Unknown"
)
loc_long$compartments <- factor(loc_long$compartments, levels = comp_levels)
loc_long$gene <- factor(loc_long$gene, levels = key_genes)

p18a <- ggplot(loc_long, aes(x = compartments, y = gene)) +
  geom_tile(fill = "#80b1d3", color = "white") +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid = element_blank()
  ) +
  labs(title = "Fig18A Subcellular localization (UniProt)", x = NULL, y = NULL)

ggsave(file.path(out_fig, "Fig18A_subcellular_localization.png"), p18a, width = 9, height = 3.5, dpi = 300)

ggsave(file.path(out_fig, "Fig18A_subcellular_localization.pdf"), p18a, width = 9, height = 3.5)

# -----------------------------------------------------------------------------
# Fig18B: Interaction network (STRING expanded network, GeneMANIA-like)
# -----------------------------------------------------------------------------
fetch_string_network <- function(genes, required_score = 400, add_nodes = 10, species = 9606) {
  ids <- URLencode(paste(genes, collapse = "\r"), reserved = TRUE)
  url <- paste0(
    "https://string-db.org/api/tsv/network?identifiers=", ids,
    "&species=", species,
    "&required_score=", required_score,
    "&add_nodes=", add_nodes,
    "&caller_identity=warp_agent"
  )
  lines <- tryCatch(readLines(url, warn = FALSE), error = function(e) character())
  if (length(lines) < 2) return(data.frame())
  con <- textConnection(lines)
  on.exit(close(con), add = TRUE)
  read.delim(con, stringsAsFactors = FALSE, check.names = FALSE)
}

edges_raw <- fetch_string_network(key_genes, required_score = 400, add_nodes = 10)
if (nrow(edges_raw) == 0) {
  cat("No edges at required_score=400; relaxing to 150...\n")
  edges_raw <- fetch_string_network(key_genes, required_score = 150, add_nodes = 10)
}

if (nrow(edges_raw) == 0) {
  warning("No STRING edges returned; skipping Fig18B")
} else {
  stopifnot(all(c("preferredName_A", "preferredName_B") %in% colnames(edges_raw)))

  edges <- edges_raw %>%
    transmute(
      from = preferredName_A,
      to = preferredName_B,
      score = if ("score" %in% colnames(edges_raw)) as.numeric(score) else NA_real_
    ) %>%
    filter(!is.na(from), !is.na(to), from != "", to != "")

  nodes <- data.frame(name = unique(c(edges$from, edges$to)), stringsAsFactors = FALSE) %>%
    mutate(type = ifelse(name %in% key_genes, "KeyGene", "Interactor"))

  g <- igraph::graph_from_data_frame(edges, directed = FALSE, vertices = nodes)
  igraph::V(g)$degree <- igraph::degree(g)
  nodes$degree <- igraph::V(g)$degree

  write.csv(edges, file.path(out_data, "Fig18B_STRING_edges.csv"), row.names = FALSE)
  write.csv(nodes, file.path(out_data, "Fig18B_STRING_nodes.csv"), row.names = FALSE)

  set.seed(1)
  p18b <- ggraph(g, layout = "fr") +
    geom_edge_link(alpha = 0.35, color = "grey60") +
    geom_node_point(aes(color = type, size = degree)) +
    geom_node_text(aes(label = name), repel = TRUE, size = 3) +
    scale_color_manual(values = c(KeyGene = "#fb8072", Interactor = "#80b1d3")) +
    scale_size(range = c(2.5, 7)) +
    theme_void() +
    labs(title = "Fig18B Interaction network (STRING expanded)", subtitle = "GeneMANIA-like alternative")

  ggsave(file.path(out_fig, "Fig18B_interaction_network.png"), p18b, width = 10, height = 7, dpi = 300)
  ggsave(file.path(out_fig, "Fig18B_interaction_network.pdf"), p18b, width = 10, height = 7)
}

cat("\nDone!\n")
