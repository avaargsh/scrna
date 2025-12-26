# =============================================================================
# Export hub genes from existing hdWGCNA object
# - Reads: results/data/GSE155960_adipocytes_hdwgcna.rds
# - Uses: seu@misc[[wgcna_name]]$wgcna_modules (contains kME_* columns)
# - Writes: results/data/Fig4_hub_genes_top{N}_per_module.csv
# =============================================================================

suppressPackageStartupMessages({
  library(SeuratObject)
  library(dplyr)
})

out_data <- "results/data"
dir.create(out_data, recursive = TRUE, showWarnings = FALSE)

wgcna_name <- "Adipocytes"
args <- commandArgs(trailingOnly = TRUE)
top_n <- 50
if (length(args) >= 1) {
  x <- suppressWarnings(as.integer(args[1]))
  if (!is.na(x) && x > 0) top_n <- x
}

obj_path <- file.path(out_data, "GSE155960_adipocytes_hdwgcna.rds")
if (!file.exists(obj_path)) stop("Missing: ", obj_path)

cat("Loading: ", obj_path, "\n", sep = "")
seu <- readRDS(obj_path)

if (!wgcna_name %in% names(seu@misc)) {
  stop("wgcna_name not found in seu@misc: ", wgcna_name)
}

mod_df <- seu@misc[[wgcna_name]]$wgcna_modules
if (is.null(mod_df) || !is.data.frame(mod_df)) {
  stop("Missing wgcna_modules table in seu@misc[[wgcna_name]]")
}

stopifnot(all(c("gene_name", "module") %in% colnames(mod_df)))

# compute module-specific kME
kme_cols <- paste0("kME_", mod_df$module)
idx <- match(kme_cols, colnames(mod_df))
mod_df$kME <- NA_real_
ok <- which(!is.na(idx))
mod_df$kME[ok] <- mapply(function(i, j) as.numeric(mod_df[i, j]), ok, idx[ok])

hubs <- mod_df %>%
  filter(!is.na(gene_name), gene_name != "") %>%
  filter(!is.na(module), module != "", module != "grey") %>%
  filter(!is.na(kME)) %>%
  group_by(module) %>%
  arrange(desc(kME), .by_group = TRUE) %>%
  slice_head(n = top_n) %>%
  ungroup() %>%
  select(gene_name, module, kME)

out_path <- file.path(out_data, paste0("Fig4_hub_genes_top", top_n, "_per_module.csv"))
write.csv(hubs, out_path, row.names = FALSE)

cat("Wrote: ", out_path, "\n", sep = "")
cat("Modules: ", paste(sort(unique(hubs$module)), collapse = ", "), "\n", sep = "")
cat("Total hub genes: ", nrow(hubs), "\n", sep = "")
cat("Done!\n")
