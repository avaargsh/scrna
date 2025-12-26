# =============================================================================
# Fig.17 ceRNA network (lncRNA–miRNA–mRNA)
# Requirement (项目需求.md 3.17):
# - miRNA prediction: miRTarBase + miRDB + TargetScan (3-database intersection; fallback if empty)
# - lncRNA prediction: StarBase/ENCORI
# - Build ceRNA network and export for Cytoscape
#
# Inputs:
# - results/data/Fig12_final_key_genes.csv (fallback: Fig11_key_genes.csv)
# Outputs:
# - results/figures/Fig17_ceRNA_network.(png|pdf)
# - results/data/Fig17_miRNA_selection_summary.csv
# - results/data/Fig17_miRNA_mRNA_edges.csv
# - results/data/Fig17_lncRNA_miRNA_edges.csv
# - results/data/Fig17_ceRNA_edges.csv
# - results/data/Fig17_ceRNA_nodes.csv
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(igraph)
  library(ggraph)
  library(ggplot2)
  library(httr)
  library(jsonlite)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
  library(multiMiR)
})

out_fig <- "results/figures"
out_data <- "results/data"
dir.create(out_fig, recursive = TRUE, showWarnings = FALSE)
dir.create(out_data, recursive = TRUE, showWarnings = FALSE)

# -----------------------------------------------------------------------------
# Key genes
# -----------------------------------------------------------------------------
key_path <- file.path(out_data, "Fig12_final_key_genes.csv")
if (!file.exists(key_path)) key_path <- file.path(out_data, "Fig11_key_genes.csv")
if (!file.exists(key_path)) stop("Missing key genes file: ", key_path)

key_df <- read.csv(key_path, stringsAsFactors = FALSE)
stopifnot("gene" %in% colnames(key_df))
key_genes <- unique(na.omit(key_df$gene))
key_genes <- key_genes[key_genes != ""]
if (length(key_genes) == 0) stop("No genes in ", key_path)
cat("Key genes:", paste(key_genes, collapse = ", "), "\n")

# Map SYMBOL -> ENSEMBL for more complete multiMiR predicted coverage
ens_map <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = key_genes,
  keytype = "SYMBOL",
  columns = c("SYMBOL", "ENSEMBL")
) %>%
  filter(!is.na(SYMBOL), SYMBOL != "") %>%
  filter(!is.na(ENSEMBL), ENSEMBL != "") %>%
  distinct(SYMBOL, .keep_all = TRUE)

sym_to_ens <- setNames(ens_map$ENSEMBL, ens_map$SYMBOL)

# -----------------------------------------------------------------------------
# Cache multiMiR cutoffs locally (prevents intermittent failures when fetching cutoffs)
# NOTE:
# - multiMiR uses getOption('multimir.url') as the base URL for ALL endpoints.
# - So we must NOT set multimir.url to file:// (that would break the API queries).
# - Instead we cache the cutoffs file and monkey-patch multiMiR's internal
#   get.multimir.cutoffs() to load from the local file.
# -----------------------------------------------------------------------------
cache_dir <- file.path(out_data, "multiMiR_cache")
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
cutoffs_file <- file.path(cache_dir, "multimir_cutoffs_2.4.rda")

if (!file.exists(cutoffs_file) || is.na(file.info(cutoffs_file)$size) || file.info(cutoffs_file)$size < 1000) {
  cat("Downloading multiMiR cutoffs file...\n")
  download.file("http://multimir.org/multimir_cutoffs_2.4.rda", cutoffs_file, mode = "wb", quiet = TRUE)
}

local_get_cutoffs <- function(name = NULL, cutoff.file = NULL) {
  multimir_cutoffs <- NULL
  load(cutoffs_file)
  if (is.null(name)) return(multimir_cutoffs)
  multimir_cutoffs[[name]]
}

# assignInNamespace will replace the internal function used by sql_predicted()->cutoff_to_score()
try(assignInNamespace("get.multimir.cutoffs", local_get_cutoffs, ns = "multiMiR"), silent = TRUE)

# -----------------------------------------------------------------------------
# Helpers
# -----------------------------------------------------------------------------
retry <- function(fun, tries = 4, sleep = 2) {
  last_err <- NULL
  for (i in seq_len(tries)) {
    out <- tryCatch(fun(), error = function(e) e)
    if (!inherits(out, "error")) return(out)
    last_err <- out
    cat("  attempt", i, "failed:", conditionMessage(out), "\n")
    Sys.sleep(sleep)
  }
  stop("All retries failed: ", conditionMessage(last_err))
}

mm_validated_mirtarbase <- function(target_symbol) {
  df <- retry(function() get_multimir(target = target_symbol, table = "validated", summary = FALSE)@data)
  if (nrow(df) == 0) return(df)
  df %>% filter(database == "mirtarbase")
}

mm_predicted <- function(target_id, predicted_site = c("conserved", "nonconserved")) {
  predicted_site <- match.arg(predicted_site)
  retry(function() get_multimir(target = target_id, table = "predicted", predicted.site = predicted_site, summary = FALSE)@data)
}

pick_top_miRNAs <- function(miRNAs, df_support, n = 10) {
  miRNAs <- unique(miRNAs)
  if (length(miRNAs) <= n) return(miRNAs)
  if (is.null(df_support) || nrow(df_support) == 0) return(head(miRNAs, n))

  # Prefer miRTarBase record counts if present; otherwise use predicted score.
  if ("database" %in% colnames(df_support) && any(df_support$database == "mirtarbase", na.rm = TRUE)) {
    score <- df_support %>%
      filter(mature_mirna_id %in% miRNAs) %>%
      group_by(mature_mirna_id) %>%
      summarise(n_records = n(), .groups = "drop") %>%
      arrange(desc(n_records), mature_mirna_id)
    head(score$mature_mirna_id, n)
  } else if ("score" %in% colnames(df_support)) {
    score <- df_support %>%
      filter(mature_mirna_id %in% miRNAs) %>%
      group_by(mature_mirna_id) %>%
      summarise(best_score = suppressWarnings(max(as.numeric(score), na.rm = TRUE)), .groups = "drop") %>%
      arrange(desc(best_score), mature_mirna_id)
    head(score$mature_mirna_id, n)
  } else {
    head(miRNAs, n)
  }
}

encori_miRNA_lncRNA <- function(mirna, assembly = "hg38", geneType = "lncRNA") {
  u <- "https://rnasysu.com/encori/api/miRNATarget/"
  res <- retry(function() httr::GET(u, query = list(miRNA = mirna, geneType = geneType, assembly = assembly)), tries = 3, sleep = 2)
  httr::stop_for_status(res)
  txt <- httr::content(res, as = "text", encoding = "UTF-8")
  lines <- unlist(strsplit(txt, "\n", fixed = TRUE))
  lines <- lines[lines != ""]

  # Handle server error responses (sometimes HTML)
  if (length(lines) == 0 || any(grepl("^<", lines))) {
    return(data.frame())
  }

  # Remove comment lines starting with '#'
  lines2 <- lines[!grepl("^#", lines)]
  if (length(lines2) < 2) return(data.frame())

  con <- textConnection(lines2)
  on.exit(close(con), add = TRUE)
  df <- tryCatch(
    read.delim(con, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE),
    error = function(e) data.frame()
  )
  df
}

split_genes <- function(x) {
  if (is.na(x) || !nzchar(x)) return(character())
  g <- unlist(strsplit(x, "[;,]"))
  g <- trimws(g)
  g[g != ""]
}

# -----------------------------------------------------------------------------
# Step 1: miRNA selection for each key gene
# -----------------------------------------------------------------------------
miRNA_summary <- list()
miRNA_mRNA_edges <- list()
selected_miRNAs_all <- character()

for (g in key_genes) {
  cat("\n[miRNA] gene:", g, "\n")

  ens <- unname(sym_to_ens[g])
  query_targets <- unique(na.omit(c(g, ens)))

  # miRTarBase validated
  v_mirt <- mm_validated_mirtarbase(g)
  s_mirt <- unique(v_mirt$mature_mirna_id)

  # predicted (miRDB + TargetScan) across IDs and sites
  pred_list <- list()
  for (tgt in query_targets) {
    for (site in c("conserved", "nonconserved")) {
      cat("  predicted target=", tgt, " site=", site, "\n", sep = "")
      p <- tryCatch(mm_predicted(tgt, predicted_site = site), error = function(e) {
        cat("    predicted query failed:", conditionMessage(e), "\n")
        data.frame()
      })
      if (nrow(p) > 0) {
        pred_list[[paste(tgt, site, sep = "|")]] <- p
      }
    }
  }
  p_all <- bind_rows(pred_list)
  if (nrow(p_all) > 0) {
    p_all <- p_all %>% distinct()
  }

  s_mirdb <- character()
  s_ts <- character()
  if (nrow(p_all) > 0) {
    s_mirdb <- unique(p_all$mature_mirna_id[p_all$database == "mirdb"])
    s_ts <- unique(p_all$mature_mirna_id[p_all$database == "targetscan"])
  }

  inter3 <- Reduce(intersect, list(s_mirt, s_mirdb, s_ts))
  inter2_pred <- intersect(s_mirdb, s_ts)

  method <- NA_character_
  chosen <- character()

  if (length(inter3) > 0) {
    method <- "3way_intersection_miRTarBase_miRDB_TargetScan"
    chosen <- inter3
  } else if (length(inter2_pred) > 0) {
    method <- "fallback_2way_intersection_miRDB_TargetScan"
    chosen <- inter2_pred
  } else if (length(s_mirt) > 0) {
    method <- "fallback_miRTarBase_only"
    chosen <- s_mirt
  } else {
    method <- "no_miRNA_found"
    chosen <- character()
  }

  chosen <- pick_top_miRNAs(chosen, df_support = bind_rows(v_mirt, p_all), n = 10)

  miRNA_summary[[g]] <- data.frame(
    gene = g,
    ensembl = ifelse(is.na(ens) || !nzchar(ens), NA_character_, ens),
    n_miRTarBase = length(s_mirt),
    n_miRDB = length(s_mirdb),
    n_TargetScan = length(s_ts),
    n_intersect_3way = length(inter3),
    n_intersect_pred_2way = length(inter2_pred),
    method_used = method,
    selected_miRNAs = paste(chosen, collapse = ";"),
    stringsAsFactors = FALSE
  )

  if (length(chosen) > 0) {
    selected_miRNAs_all <- unique(c(selected_miRNAs_all, chosen))
    miRNA_mRNA_edges[[g]] <- data.frame(
      from = chosen,
      to = g,
      edge_type = "miRNA-mRNA",
      stringsAsFactors = FALSE
    )
  }
}

miRNA_summary_df <- bind_rows(miRNA_summary)
write.csv(miRNA_summary_df, file.path(out_data, "Fig17_miRNA_selection_summary.csv"), row.names = FALSE)

miRNA_mRNA_edges_df <- bind_rows(miRNA_mRNA_edges)
write.csv(miRNA_mRNA_edges_df, file.path(out_data, "Fig17_miRNA_mRNA_edges.csv"), row.names = FALSE)

cat("\nSelected miRNAs (union):", length(selected_miRNAs_all), "\n")

# -----------------------------------------------------------------------------
# Step 2: lncRNA prediction via ENCORI/StarBase API (miRNA -> lncRNA)
# -----------------------------------------------------------------------------
lnc_edges <- list()

if (length(selected_miRNAs_all) > 0) {
  for (m in selected_miRNAs_all) {
    cat("[ENCORI] miRNA:", m, "\n")
    df <- tryCatch(encori_miRNA_lncRNA(m, assembly = "hg38", geneType = "lncRNA"), error = function(e) {
      cat("  ENCORI query failed:", conditionMessage(e), "\n")
      data.frame()
    })

    if (nrow(df) == 0) next

    # Make numeric if present
    for (nm in intersect(c("clipExpNum", "pancancerNum"), colnames(df))) {
      df[[nm]] <- suppressWarnings(as.numeric(df[[nm]]))
    }

    # Prioritize lncRNAs by CLIP support
    if (all(c("geneName", "clipExpNum") %in% colnames(df))) {
      df2 <- df %>%
        filter(!is.na(geneName), geneName != "") %>%
        arrange(desc(clipExpNum), desc(ifelse("pancancerNum" %in% colnames(df), pancancerNum, 0)), geneName) %>%
        distinct(geneName, .keep_all = TRUE)

      if (nrow(df2) == 0) next

      top_k <- 10
      df2 <- df2 %>% slice_head(n = top_k)

      if (nrow(df2) == 0) next

      lnc_edges[[m]] <- data.frame(
        from = df2$geneName,
        to = m,
        edge_type = "lncRNA-miRNA",
        clipExpNum = if ("clipExpNum" %in% colnames(df2)) df2$clipExpNum else NA_real_,
        pancancerNum = if ("pancancerNum" %in% colnames(df2)) df2$pancancerNum else NA_real_,
        stringsAsFactors = FALSE
      )
    }
  }
}

lnc_edges_df <- bind_rows(lnc_edges)
write.csv(lnc_edges_df, file.path(out_data, "Fig17_lncRNA_miRNA_edges.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# Combine ceRNA network
# -----------------------------------------------------------------------------
edges_all <- bind_rows(
  miRNA_mRNA_edges_df,
  lnc_edges_df %>% dplyr::select(from, to, edge_type)
) %>%
  filter(!is.na(from), !is.na(to), from != "", to != "")

write.csv(edges_all, file.path(out_data, "Fig17_ceRNA_edges.csv"), row.names = FALSE)

nodes <- data.frame(name = unique(c(edges_all$from, edges_all$to)), stringsAsFactors = FALSE) %>%
  mutate(type = case_when(
    name %in% key_genes ~ "mRNA",
    grepl("^hsa-", name, ignore.case = TRUE) ~ "miRNA",
    TRUE ~ "lncRNA"
  ))

write.csv(nodes, file.path(out_data, "Fig17_ceRNA_nodes.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# Plot
# -----------------------------------------------------------------------------
if (nrow(edges_all) == 0) {
  p <- ggplot() + theme_void() +
    labs(title = "Fig17 ceRNA network", subtitle = "No edges generated")
} else {
  g <- igraph::graph_from_data_frame(edges_all, directed = FALSE, vertices = nodes)
  set.seed(1)

  p <- ggraph(g, layout = "fr") +
    geom_edge_link(alpha = 0.35, colour = "grey60") +
    geom_node_point(aes(color = type), size = 4) +
    geom_node_text(aes(label = name), repel = TRUE, size = 2.8, max.overlaps = Inf) +
    scale_color_manual(values = c(mRNA = "#fb8072", miRNA = "#80b1d3", lncRNA = "#b3de69")) +
    theme_void() +
    labs(
      title = "Fig17 lncRNA–miRNA–mRNA (ceRNA) network",
      subtitle = paste0("Key genes: ", paste(key_genes, collapse = ", "), "; miRNAs: ", length(selected_miRNAs_all), "; lncRNA edges: ", nrow(lnc_edges_df))
    )
}

ggsave(file.path(out_fig, "Fig17_ceRNA_network.png"), p, width = 11, height = 8, dpi = 300)

ggsave(file.path(out_fig, "Fig17_ceRNA_network.pdf"), p, width = 11, height = 8)

cat("\nDone!\n")
