# =============================================================================
# ROC + expression validation (Fig.12)
# - Train: GSE25401 (obese vs lean)
# - Validate: GSE110729 (obese vs lean)
# Requirements (项目需求.md):
# - ROC: AUC > 0.7
# - Expression: Wilcoxon P < 0.05
# - Final key genes: significant in both datasets and same trend
# Outputs:
# - Fig12A: ROC curves (train + validate)
# - Fig12B: Expression boxplots (train + validate)
# - results/data/Fig12_final_key_genes.csv
# - results/data/Fig12_ROC_AUC.csv
# - results/data/Fig12_expression_wilcoxon.csv
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(pROC)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
  library(data.table)
})

set.seed(1)

out_fig <- "results/figures"
out_data <- "results/data"
dir.create(out_fig, recursive = TRUE, showWarnings = FALSE)
dir.create(out_data, recursive = TRUE, showWarnings = FALSE)

# Inputs
expr_train_rds <- file.path(out_data, "GSE25401_expr_gene_level.rds")
key_path <- file.path(out_data, "Fig11_key_genes.csv")
cand_path <- file.path(out_data, "Fig8_candidate_genes.csv")

meta_val_path <- "data/GSE110729/GSE110729_sample_meta.tsv"
raw_val_dir <- "data/GSE110729/raw"

if (!file.exists(expr_train_rds)) stop("Missing: ", expr_train_rds)
if (!file.exists(meta_val_path)) stop("Missing: ", meta_val_path)
if (!dir.exists(raw_val_dir)) stop("Missing dir: ", raw_val_dir)

# Gene pool: key genes (ML) + candidates (fallback)
get_gene_list <- function(path) {
  if (!file.exists(path)) return(character())
  df <- read.csv(path, stringsAsFactors = FALSE)
  if (!"gene" %in% colnames(df)) return(character())
  x <- unique(na.omit(df$gene))
  x[x != ""]
}

genes_key <- get_gene_list(key_path)
genes_cand <- get_gene_list(cand_path)
genes_pool <- sort(unique(c(genes_key, genes_cand)))

if (length(genes_pool) == 0) stop("No genes found in Fig11/Fig8 inputs")

cat("Genes to evaluate:", length(genes_pool), "\n")
print(genes_pool)

# -----------------------------------------------------------------------------
# Load TRAIN expression
# -----------------------------------------------------------------------------
train <- readRDS(expr_train_rds)
expr_train <- train$expr  # genes x samples
meta_train <- train$meta

stopifnot(all(c("sample", "group") %in% colnames(meta_train)))

# Subset genes present
genes_train <- intersect(genes_pool, rownames(expr_train))
if (length(genes_train) == 0) stop("None of the genes are present in TRAIN expression matrix")

train_df <- data.frame(sample = colnames(expr_train), stringsAsFactors = FALSE) %>%
  left_join(meta_train %>% dplyr::select(sample, group), by = "sample")

stopifnot(all(!is.na(train_df$group)))

x_train_long <- lapply(genes_train, function(g) {
  data.frame(
    sample = colnames(expr_train),
    gene = g,
    expr = as.numeric(expr_train[g, ]),
    stringsAsFactors = FALSE
  )
}) %>% bind_rows() %>%
  left_join(train_df, by = "sample") %>%
  mutate(dataset = "GSE25401_train")

# -----------------------------------------------------------------------------
# Build VALIDATION expression (from raw per-sample quant files)
# -----------------------------------------------------------------------------
meta_val <- read.delim(meta_val_path, stringsAsFactors = FALSE)
stopifnot(all(c("sample", "group") %in% colnames(meta_val)))

files_val <- list.files(raw_val_dir, pattern = "\\.tsv\\.gz$", full.names = TRUE)
if (length(files_val) == 0) stop("No raw .tsv.gz files in ", raw_val_dir)

# Map SYMBOL -> ENSEMBL (can be 1:many; keep all)
map_sym_ens <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = genes_pool,
  keytype = "SYMBOL",
  columns = c("ENSEMBL")
) %>%
  filter(!is.na(ENSEMBL), ENSEMBL != "") %>%
  distinct(SYMBOL, ENSEMBL)

if (nrow(map_sym_ens) == 0) stop("Failed to map gene SYMBOLs to ENSEMBL IDs for validation")

ens_target <- unique(map_sym_ens$ENSEMBL)

cat("Validation mapping: ", nrow(map_sym_ens), " SYMBOL-ENSEMBL pairs\n", sep = "")

# helper: read one sample file and sum TPM for target ENSEMBL genes
fread_tsv_gz <- function(path, select = NULL) {
  # Try direct fread() first (works in many environments)
  dt <- tryCatch({
    data.table::fread(
      path,
      sep = "\t",
      header = TRUE,
      select = select,
      showProgress = FALSE
    )
  }, error = function(e) NULL)
  if (!is.null(dt)) return(dt)

  # Fallback: zcat (available in most Linux/Docker images)
  zcat <- Sys.which("zcat")
  if (nzchar(zcat)) {
    cmd <- paste(shQuote(zcat), shQuote(path))
    dt <- tryCatch({
      data.table::fread(
        cmd = cmd,
        sep = "\t",
        header = TRUE,
        select = select,
        showProgress = FALSE
      )
    }, error = function(e) NULL)
    if (!is.null(dt)) return(dt)
  }

  # Last resort: decompress to a temp file via gzfile()
  tmp <- tempfile(fileext = ".tsv")
  con_in <- gzfile(path, open = "rt")
  con_out <- file(tmp, open = "wt")
  on.exit({
    try(close(con_in), silent = TRUE)
    try(close(con_out), silent = TRUE)
  }, add = TRUE)

  repeat {
    chunk <- readLines(con_in, n = 100000)
    if (length(chunk) == 0) break
    writeLines(chunk, con_out)
  }
  close(con_in)
  close(con_out)

  data.table::fread(
    tmp,
    sep = "\t",
    header = TRUE,
    select = select,
    showProgress = FALSE
  )
}

# helper: read one sample file and sum TPM for target ENSEMBL genes
read_sample_tpm <- function(f, ens_target) {
  dt <- fread_tsv_gz(f, select = c("target_id", "tpm"))

  # gene part before '|', then strip version suffix
  dt[, gene_id := sub("\\|.*$", "", target_id)]
  dt[, gene_id := sub("\\..*$", "", gene_id)]

  dt <- dt[gene_id %in% ens_target]
  if (nrow(dt) == 0) {
    return(setNames(rep(0, length(ens_target)), ens_target))
  }

  agg <- dt[, .(tpm = sum(as.numeric(tpm), na.rm = TRUE)), by = gene_id]

  out <- setNames(rep(0, length(ens_target)), ens_target)
  out[agg$gene_id] <- agg$tpm
  out
}

# build matrix ENSEMBL x sample
val_mat_ens <- lapply(files_val, function(f) {
  sample_id <- sub("\\.tsv\\.gz$", "", basename(f))
  vec <- read_sample_tpm(f, ens_target)
  vec
})

sample_ids <- sub("\\.tsv\\.gz$", "", basename(files_val))
val_mat_ens <- do.call(cbind, val_mat_ens)
colnames(val_mat_ens) <- sample_ids

# Align to meta
meta_val <- meta_val %>% filter(sample %in% colnames(val_mat_ens))
val_mat_ens <- val_mat_ens[, meta_val$sample, drop = FALSE]
meta_val <- meta_val[match(colnames(val_mat_ens), meta_val$sample), , drop = FALSE]

# Convert ENSEMBL -> SYMBOL, sum if multiple ENSEMBL map to same SYMBOL
val_long <- as.data.frame(val_mat_ens) %>%
  mutate(ENSEMBL = rownames(val_mat_ens)) %>%
  pivot_longer(-ENSEMBL, names_to = "sample", values_to = "tpm") %>%
  left_join(map_sym_ens, by = "ENSEMBL") %>%
  filter(!is.na(SYMBOL), SYMBOL != "") %>%
  group_by(SYMBOL, sample) %>%
  summarize(expr = sum(tpm, na.rm = TRUE), .groups = "drop")

# log2(TPM+1) for comparability
val_long <- val_long %>% mutate(expr = log2(expr + 1))

val_long <- val_long %>%
  left_join(meta_val, by = "sample") %>%
  mutate(dataset = "GSE110729_validate")

# keep only genes we can evaluate in validation
genes_val <- intersect(genes_pool, unique(val_long$SYMBOL))
if (length(genes_val) == 0) stop("None of the genes are present in VALIDATION expression")

val_long <- val_long %>% filter(SYMBOL %in% genes_val)

# save validation expression used
saveRDS(
  list(expr_long = val_long, map_symbol_ensembl = map_sym_ens),
  file.path(out_data, "GSE110729_expr_selected_genes.rds")
)

# -----------------------------------------------------------------------------
# ROC analysis (per gene)
# -----------------------------------------------------------------------------
roc_one <- function(df, gene_col, expr_col, group_col, pos = "obese") {
  df <- df %>% filter(!is.na(.data[[expr_col]]), !is.na(.data[[group_col]]))
  y <- factor(df[[group_col]], levels = c("lean", "obese"))
  x <- as.numeric(df[[expr_col]])
  roc_obj <- pROC::roc(y, x, levels = c("lean", "obese"), quiet = TRUE)
  list(roc = roc_obj, auc = as.numeric(pROC::auc(roc_obj)))
}

roc_tbl <- list()
roc_objs_train <- list()
roc_objs_val <- list()

for (g in sort(unique(c(genes_train, genes_val)))) {
  # train
  df_tr <- x_train_long %>% filter(gene == g)
  if (nrow(df_tr) > 0) {
    r <- roc_one(df_tr, gene_col = "gene", expr_col = "expr", group_col = "group")
    roc_objs_train[[g]] <- r$roc
    roc_tbl[[length(roc_tbl) + 1]] <- data.frame(dataset = "GSE25401_train", gene = g, auc = r$auc, stringsAsFactors = FALSE)
  }

  # validate
  df_va <- val_long %>% filter(SYMBOL == g)
  if (nrow(df_va) > 0) {
    r <- roc_one(df_va, gene_col = "SYMBOL", expr_col = "expr", group_col = "group")
    roc_objs_val[[g]] <- r$roc
    roc_tbl[[length(roc_tbl) + 1]] <- data.frame(dataset = "GSE110729_validate", gene = g, auc = r$auc, stringsAsFactors = FALSE)
  }
}

roc_tbl <- bind_rows(roc_tbl)
write.csv(roc_tbl, file.path(out_data, "Fig12_ROC_AUC.csv"), row.names = FALSE)

p_roc_train <- if (length(roc_objs_train) > 0) {
  pROC::ggroc(roc_objs_train, legacy.axes = TRUE) +
    theme_bw(base_size = 12) +
    geom_abline(linetype = "dashed", color = "grey50") +
    labs(title = "ROC (GSE25401 train)", x = "1 - Specificity", y = "Sensitivity", color = "Gene")
} else {
  ggplot() + theme_void() + labs(title = "ROC (train) - no data")
}

p_roc_val <- if (length(roc_objs_val) > 0) {
  pROC::ggroc(roc_objs_val, legacy.axes = TRUE) +
    theme_bw(base_size = 12) +
    geom_abline(linetype = "dashed", color = "grey50") +
    labs(title = "ROC (GSE110729 validate)", x = "1 - Specificity", y = "Sensitivity", color = "Gene")
} else {
  ggplot() + theme_void() + labs(title = "ROC (validate) - no data")
}

p_fig12a <- p_roc_train + p_roc_val + plot_layout(guides = "collect")

ggsave(file.path(out_fig, "Fig12A_ROC_train_validate.png"), p_fig12a, width = 12, height = 5.5, dpi = 300)
ggsave(file.path(out_fig, "Fig12A_ROC_train_validate.pdf"), p_fig12a, width = 12, height = 5.5)

# -----------------------------------------------------------------------------
# Expression difference (Wilcoxon)
# -----------------------------------------------------------------------------
wilcox_one <- function(df, expr_col, group_col) {
  df <- df %>% filter(!is.na(.data[[expr_col]]), !is.na(.data[[group_col]]))
  g <- factor(df[[group_col]], levels = c("lean", "obese"))
  x <- df[[expr_col]]
  p <- tryCatch(wilcox.test(x ~ g)$p.value, error = function(e) NA_real_)
  med_lean <- median(x[g == "lean"], na.rm = TRUE)
  med_obese <- median(x[g == "obese"], na.rm = TRUE)
  data.frame(p = p, med_lean = med_lean, med_obese = med_obese, delta = med_obese - med_lean, stringsAsFactors = FALSE)
}

expr_stats <- list()

for (g in sort(unique(c(genes_train, genes_val)))) {
  df_tr <- x_train_long %>% filter(gene == g)
  if (nrow(df_tr) > 0) {
    st <- wilcox_one(df_tr, expr_col = "expr", group_col = "group")
    expr_stats[[length(expr_stats) + 1]] <- cbind(dataset = "GSE25401_train", gene = g, st)
  }

  df_va <- val_long %>% filter(SYMBOL == g)
  if (nrow(df_va) > 0) {
    st <- wilcox_one(df_va, expr_col = "expr", group_col = "group")
    expr_stats[[length(expr_stats) + 1]] <- cbind(dataset = "GSE110729_validate", gene = g, st)
  }
}

expr_stats <- bind_rows(expr_stats)
write.csv(expr_stats, file.path(out_data, "Fig12_expression_wilcoxon.csv"), row.names = FALSE)

# Long df for plotting
plot_long <- bind_rows(
  x_train_long %>% dplyr::select(dataset, gene, sample, group, expr),
  val_long %>% transmute(dataset, gene = SYMBOL, sample, group, expr)
)

# annotate p-values
ann <- expr_stats %>%
  mutate(label = paste0("P=", signif(p, 3))) %>%
  group_by(dataset, gene) %>%
  summarize(label = label[1], y = max(plot_long$expr, na.rm = TRUE) + 0.2, .groups = "drop")

p_expr <- ggplot(plot_long, aes(x = group, y = expr, fill = group)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.15, size = 1.2, alpha = 0.6) +
  facet_grid(dataset ~ gene, scales = "free_y") +
  scale_fill_manual(values = c(lean = "#80b1d3", obese = "#fb8072")) +
  theme_bw(base_size = 12) +
  theme(legend.position = "none") +
  labs(title = "Expression (log2 scale)", x = NULL, y = "log2(expr+1)")

ggsave(file.path(out_fig, "Fig12B_expression_train_validate.png"), p_expr, width = 10, height = 6, dpi = 300)
ggsave(file.path(out_fig, "Fig12B_expression_train_validate.pdf"), p_expr, width = 10, height = 6)

# -----------------------------------------------------------------------------
# Final key genes selection
# -----------------------------------------------------------------------------
auc_wide <- roc_tbl %>%
  pivot_wider(names_from = dataset, values_from = auc)

p_wide <- expr_stats %>%
  dplyr::select(dataset, gene, p, delta) %>%
  pivot_wider(names_from = dataset, values_from = c(p, delta))

final_tbl <- auc_wide %>%
  full_join(p_wide, by = "gene") %>%
  mutate(
    pass_auc = (GSE25401_train >= 0.7 & GSE110729_validate >= 0.7),
    pass_p = (p_GSE25401_train < 0.05 & p_GSE110729_validate < 0.05),
    same_trend = (sign(delta_GSE25401_train) == sign(delta_GSE110729_validate)),
    pass = pass_auc & pass_p & same_trend
  ) %>%
  arrange(desc((GSE25401_train + GSE110729_validate) / 2))

write.csv(final_tbl, file.path(out_data, "Fig12_key_gene_screening_table.csv"), row.names = FALSE)

final_genes <- final_tbl %>% filter(pass) %>% pull(gene)

# keep 2-5 if possible
if (length(final_genes) > 5) {
  final_genes <- head(final_genes, 5)
}

write.csv(data.frame(gene = final_genes), file.path(out_data, "Fig12_final_key_genes.csv"), row.names = FALSE)
writeLines(final_genes, file.path(out_data, "Fig12_final_key_genes.txt"))

cat("\nFinal key genes (pass filters): ", length(final_genes), "\n", sep = "")
print(final_genes)

cat("\nDone!\n")
