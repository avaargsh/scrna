# Install required packages for single-cell analysis
options(repos = c(CRAN = "https://cloud.r-project.org"))

# Install BiocManager if not available
if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
}

# Core packages
pkgs <- c("Seurat", "ggplot2", "dplyr", "patchwork", "cowplot", "gridExtra")
for (pkg in pkgs) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
        cat("Installing", pkg, "...\n")
        install.packages(pkg)
    } else {
        cat(pkg, "already installed\n")
    }
}

cat("\nDone. Checking versions:\n")
cat("Seurat:", as.character(packageVersion("Seurat")), "\n")
cat("ggplot2:", as.character(packageVersion("ggplot2")), "\n")
