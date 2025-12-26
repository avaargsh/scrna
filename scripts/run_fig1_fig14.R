# =============================================================================
# Run Fig1–Fig14 pipeline end-to-end (Docker-friendly)
# - Installs required packages (cached via R_LIBS_USER)
# - Ensures datasets exist (scripts/ensure_data.R)
# - Runs analysis scripts sequentially as separate Rscript processes
# - Skips completed steps unless --force
# =============================================================================

options(stringsAsFactors = FALSE)

get_project_root <- function() {
  ca <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", ca[grepl("^--file=", ca)])[1]
  if (!is.na(f) && nzchar(f)) {
    return(normalizePath(file.path(dirname(f), ".."), mustWork = TRUE))
  }
  normalizePath(getwd(), mustWork = TRUE)
}

args <- commandArgs(trailingOnly = TRUE)

has_flag <- function(x) any(args == x)
get_kv_int <- function(prefix, default) {
  hit <- grep(paste0("^", prefix, "="), args, value = TRUE)
  if (length(hit) == 0) return(default)
  v <- suppressWarnings(as.integer(sub(paste0("^", prefix, "="), "", hit[1])))
  if (is.na(v)) default else v
}

force <- has_flag("--force")
skip_download <- has_flag("--skip-download")
skip_install <- has_flag("--skip-install")

from_step <- get_kv_int("--from", 1)
to_step <- get_kv_int("--to", 15)

root <- get_project_root()
setwd(root)

dir.create(file.path("results", "logs"), recursive = TRUE, showWarnings = FALSE)
log_file <- file.path("results", "logs", "run_fig1_fig14.log")

cat("Project root:", root, "\n")
cat("Log file:", log_file, "\n")
cat("force=", force, ", skip_install=", skip_install, ", skip_download=", skip_download, "\n", sep = "")
cat("steps: from=", from_step, " to=", to_step, "\n", sep = "")

`%||%` <- function(a, b) {
  if (is.null(a)) b else a
}

append_log <- function(x) {
  cat(x, file = log_file, append = TRUE)
}

run_rscript <- function(script, script_args = character()) {
  cmd <- c(script, script_args)
  append_log(paste0("\n[", Sys.time(), "] Rscript ", paste(cmd, collapse = " "), "\n"))
  code <- system2("Rscript", cmd)
  if (!identical(code, 0L)) {
    stop("Rscript failed (exit code ", code, "): ", script)
  }
}

all_outputs_exist <- function(paths) {
  if (length(paths) == 0) return(FALSE)
  all(vapply(paths, function(p) file.exists(p), logical(1)))
}

run_step <- function(id, name, scripts, outputs, script_args = list()) {
  if (id < from_step || id > to_step) {
    cat("[SKIP-range] ", id, ": ", name, "\n", sep = "")
    return(invisible(TRUE))
  }

  if (!force && all_outputs_exist(outputs)) {
    cat("[SKIP-done] ", id, ": ", name, "\n", sep = "")
    return(invisible(TRUE))
  }

  cat("\n[RUN] ", id, ": ", name, "\n", sep = "")

  for (i in seq_along(scripts)) {
    s <- scripts[[i]]
    a <- character()
    if (length(script_args) >= i && length(script_args[[i]]) > 0) {
      a <- script_args[[i]]
    }
    run_rscript(s, a)
  }

  # Post-check
  if (!all_outputs_exist(outputs)) {
    missing <- outputs[!file.exists(outputs)]
    stop("Step ", id, " finished but expected outputs are missing: ", paste(missing, collapse = ", "))
  }

  cat("[OK] ", id, ": ", name, "\n", sep = "")
  invisible(TRUE)
}

# -----------------------------------------------------------------------------
# 0) Install packages (cached via R_LIBS_USER)
# -----------------------------------------------------------------------------
if (!skip_install) {
  cat("\n=== Installing/checking packages ===\n")
  run_rscript(file.path("scripts", "00_install_required_packages.R"))
}

# -----------------------------------------------------------------------------
# 0.5) Ensure data
# -----------------------------------------------------------------------------
if (!skip_download) {
  cat("\n=== Ensuring datasets (download/prepare if missing) ===\n")
  run_rscript(file.path("scripts", "ensure_data.R"))
}

# -----------------------------------------------------------------------------
# Steps (each step runs one or more scripts)
# -----------------------------------------------------------------------------
steps <- list(
  list(
    id = 1,
    name = "Fig1 scRNA processing (QC/HVG/PCA/UMAP)",
    scripts = c(file.path("scripts", "01_scRNA_processing.R")),
    outputs = c(file.path("results", "data", "GSE155960_seurat_processed.rds"))
  ),
  list(
    id = 2,
    name = "Fig2 cell annotation (ENSG->Symbol + markers)",
    scripts = c(file.path("scripts", "02_cell_annotation_symbol.R")),
    outputs = c(file.path("results", "data", "GSE155960_seurat_annotated.rds"))
  ),
  list(
    id = 3,
    name = "Fig3 key cells + ReactomeGSA",
    scripts = c(file.path("scripts", "03_key_cells_fig3.R")),
    outputs = c(file.path("results", "data", "Fig3_key_cell_types.txt"))
  ),
  list(
    id = 4,
    name = "Fig4–Fig5 hdWGCNA (Adipocytes) + hub enrichment",
    scripts = c(file.path("scripts", "04_hdwgcna_fig4_fig5.R")),
    outputs = c(
      file.path("results", "data", "GSE155960_adipocytes_hdwgcna.rds"),
      file.path("results", "data", "Fig4_hub_genes_top25_per_module.csv")
    )
  ),
  list(
    id = 5,
    name = "Export hubs top200 per module (helper for Fig8)",
    scripts = c(file.path("scripts", "04b_export_hubs_topN.R")),
    outputs = c(file.path("results", "data", "Fig4_hub_genes_top200_per_module.csv")),
    script_args = list(c("200"))
  ),
  list(
    id = 6,
    name = "CellChat inputs export (helper)",
    scripts = c(file.path("scripts", "05a_cellchat_export_inputs.R")),
    outputs = c(
      file.path("results", "data", "CellChat_input_lean.rds"),
      file.path("results", "data", "CellChat_input_obese.rds")
    )
  ),
  list(
    id = 7,
    name = "Fig6 CellChat + Table1",
    scripts = c(file.path("scripts", "05b_cellchat_run_fig6_table1.R")),
    outputs = c(file.path("results", "data", "Table1_CellChat_pairwise_stats.csv"))
  ),
  list(
    id = 8,
    name = "Fig7 bulk DEGs (GSE25401 limma + GSE249195 DESeq2)",
    scripts = c(file.path("scripts", "06_bulk_deg_fig7.R")),
    outputs = c(
      file.path("results", "data", "GSE25401_expr_gene_level.rds"),
      file.path("results", "data", "Fig7A_GSE25401_limma_DEGs.csv"),
      file.path("results", "data", "Fig7C_GSE249195_deseq2_DEGs.csv")
    )
  ),
  list(
    id = 9,
    name = "Fig8 candidate genes (hub ∩ DEGs1 ∩ DEGs2)",
    scripts = c(file.path("scripts", "07_candidate_genes_fig8.R")),
    outputs = c(file.path("results", "data", "Fig8_candidate_genes.csv"))
  ),
  list(
    id = 10,
    name = "Fig9 enrichment (GO/KEGG/Reactome)",
    scripts = c(file.path("scripts", "08_enrichment_fig9.R")),
    outputs = c(file.path("results", "data", "Fig9_enrichment_summary.csv"))
  ),
  list(
    id = 11,
    name = "Fig10 PPI (STRING)",
    scripts = c(file.path("scripts", "09_ppi_fig10.R")),
    outputs = c(file.path("results", "data", "Fig10_STRING_nodes.csv"))
  ),
  list(
    id = 12,
    name = "Fig11 machine learning (RF/SVM-RFE/LASSO/XGBoost)",
    scripts = c(file.path("scripts", "10_ml_fig11.R")),
    outputs = c(file.path("results", "data", "Fig11_key_genes.csv"))
  ),
  list(
    id = 13,
    name = "Fig12 ROC + expression validation (train+validate)",
    scripts = c(file.path("scripts", "11_roc_expr_fig12.R")),
    outputs = c(file.path("results", "data", "Fig12_final_key_genes.csv"))
  ),
  list(
    id = 14,
    name = "Fig13 single-gene GSEA",
    scripts = c(file.path("scripts", "12_single_gene_gsea_fig13.R")),
    outputs = c(file.path("results", "figures", "Fig13_single_gene_GSEA.png"))
  ),
  list(
    id = 15,
    name = "Fig14 immune infiltration (ssGSEA)",
    scripts = c(file.path("scripts", "13_immune_infiltration_fig14.R")),
    outputs = c(file.path("results", "data", "Fig14_differential_immune_cells.csv"))
  )
)

for (st in steps) {
  run_step(
    id = st$id,
    name = st$name,
    scripts = st$scripts,
    outputs = st$outputs,
    script_args = st$script_args %||% list()
  )
}

cat("\nAll requested steps finished.\n")
