# =============================================================================
# Install required packages for the project (Windows-friendly)
# - Uses Tsinghua mirrors for CRAN/Bioconductor
# - Forces url.method/download.file.method = wininet to avoid libcurl SSL issues
# =============================================================================

if (.Platform$OS.type == "windows") {
  options(url.method = "wininet")
  options(download.file.method = "wininet")
  options(repos = c(CRAN = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/"))
  options(BioC_mirror = "https://mirrors.tuna.tsinghua.edu.cn/bioconductor")
} else {
  # Docker/Linux
  options(repos = c(CRAN = "https://cloud.r-project.org"))
}

install_cran <- function(pkgs) {
  pkgs <- unique(pkgs)
  need <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(need)) {
    cat("Installing CRAN packages (", length(need), ")...\n", sep = "")
    print(need)
    install.packages(need, dependencies = TRUE)
  } else {
    cat("All CRAN packages already installed.\n")
  }
}

install_bioc <- function(pkgs) {
  pkgs <- unique(pkgs)
  if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
  }
  need <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(need)) {
    cat("Installing Bioconductor packages (", length(need), ")...\n", sep = "")
    print(need)
    BiocManager::install(need, ask = FALSE, update = FALSE)
  } else {
    cat("All Bioconductor packages already installed.\n")
  }
}

install_github <- function(repo, pkg = NULL, ...) {
  if (is.null(pkg)) {
    pkg <- sub("^.*/", "", repo)
  }
  if (requireNamespace(pkg, quietly = TRUE)) {
    cat(pkg, "already installed (skipping GitHub install).\n")
    return(invisible(TRUE))
  }
  if (!requireNamespace("remotes", quietly = TRUE)) {
    install.packages("remotes")
  }
  cat("Installing from GitHub:", repo, "(as package", pkg, ")\n")
  ok <- tryCatch({
    remotes::install_github(repo, dependencies = TRUE, upgrade = "never", ...)
    TRUE
  }, error = function(e) {
    message("GitHub install failed for ", repo, ": ", conditionMessage(e))
    FALSE
  })
  invisible(ok)
}

# Ensure BiocManager is available early (important for mixed CRAN/Bioc dependencies)
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

# -----------------------------------------------------------------------------
# Bioconductor packages
# -----------------------------------------------------------------------------
bioc_pkgs <- c(
  # annotation
  "AnnotationDbi", "org.Hs.eg.db",
  # array annotation (GSE25401)
  "hugene10sttranscriptcluster.db",
  # bulk DE
  "limma", "DESeq2", "edgeR", "tximport", "apeglm",
  # enrichment
  "clusterProfiler", "enrichplot", "ReactomePA", "DOSE", "fgsea", "multtest",
  # ssGSEA
  "GSVA", "GSEABase",
  # heatmap/volcano
  "ComplexHeatmap", "EnhancedVolcano", "PCAtools",
  # scRNA support
  "SingleCellExperiment", "scater", "scran", "scuttle",
  # genome utils
  "GenomicRanges", "SummarizedExperiment", "IRanges", "S4Vectors", "Rsamtools", "rtracklayer",
  # circos
  "RCircos",
  # pathway web (used earlier)
  "ReactomeGSA",
  # annotation helpers
  "biomaRt",
  # SingleR
  "SingleR", "celldex"
)
install_bioc(bioc_pkgs)

# -----------------------------------------------------------------------------
# CRAN packages
# -----------------------------------------------------------------------------
cran_pkgs <- c(
  # general
  "tidyverse", "data.table", "matrixStats", "RColorBrewer",
  # plotting/report
  "ggplot2", "patchwork", "ggrepel", "pheatmap", "corrplot", "circlize", "cowplot",
  "rmarkdown", "knitr",
  # IO
  "openxlsx", "readxl",
  # stats/ML
  "pROC", "randomForest", "e1071", "glmnet", "xgboost",
  # networks
  "igraph",
  # enrichment / correlation
  "VennDiagram", "psych", "msigdbr",
  # scRNA
  "Seurat", "SeuratObject",
  # misc
  "future",
  # WGCNA
  "WGCNA"
)
install_cran(cran_pkgs)

# -----------------------------------------------------------------------------
# GitHub-only packages
# -----------------------------------------------------------------------------
# hdWGCNA
install_github("smorabit/hdWGCNA", pkg = "hdWGCNA")

# CellChat (upstream repo may change; try common origins)
if (!requireNamespace("CellChat", quietly = TRUE)) {
  ok <- install_github("sqjin/CellChat", pkg = "CellChat")
  if (!ok) {
    install_github("jinworks/CellChat", pkg = "CellChat")
  }
}

# Final check
check_pkgs <- c(
  "Seurat", "WGCNA", "limma", "DESeq2", "edgeR", "clusterProfiler", "GSVA",
  "pROC", "randomForest", "e1071", "glmnet", "xgboost",
  "hdWGCNA", "CellChat"
)
cat("\n=== Package availability check ===\n")
for (p in check_pkgs) {
  cat(p, ": ", requireNamespace(p, quietly = TRUE), "\n", sep = "")
}

# Write a small stamp file for reproducibility/debugging
try({
  dir.create(file.path("results", "logs"), recursive = TRUE, showWarnings = FALSE)
  writeLines(
    c(
      paste0("time=", Sys.time()),
      paste0("r_version=", R.version.string),
      paste0("platform=", R.version$platform)
    ),
    file.path("results", "logs", "packages_installed.stamp")
  )
}, silent = TRUE)

cat("\nDone!\n")
