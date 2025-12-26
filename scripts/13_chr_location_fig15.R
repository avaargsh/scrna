# =============================================================================
# Chromosome location (Fig.15)
# - RCircos plot of final key genes along chromosomes
# Inputs:
# - results/data/Fig12_final_key_genes.csv (fallback: Fig11_key_genes.csv)
# Outputs:
# - results/figures/Fig15_chromosome_location.(png|pdf)
# - results/data/Fig15_key_gene_locations.csv
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(RCircos)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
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

cat("Genes:", paste(genes, collapse = ", "), "\n")

# -----------------------------------------------------------------------------
# Map gene -> chr/start/end
# org.Hs.eg.db provides CHR, CHRLOC, CHRLOCEND.
# CHRLOC/CHRLOCEND can be negative for minus strand.
# -----------------------------------------------------------------------------
loc <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = genes,
  keytype = "SYMBOL",
  columns = c("SYMBOL", "CHR", "CHRLOC", "CHRLOCEND")
)

loc <- loc %>%
  filter(!is.na(SYMBOL), SYMBOL != "") %>%
  distinct(SYMBOL, .keep_all = TRUE) %>%
  mutate(
    CHR = as.character(CHR),
    chromStart = pmin(abs(as.numeric(CHRLOC)), abs(as.numeric(CHRLOCEND)), na.rm = TRUE),
    chromEnd = pmax(abs(as.numeric(CHRLOC)), abs(as.numeric(CHRLOCEND)), na.rm = TRUE)
  ) %>%
  filter(!is.na(CHR), CHR != "", !is.na(chromStart), !is.na(chromEnd)) %>%
  mutate(Chromosome = ifelse(grepl("^chr", CHR, ignore.case = TRUE), CHR, paste0("chr", CHR))) %>%
  transmute(Chromosome, chromStart = as.numeric(chromStart), chromEnd = as.numeric(chromEnd), gene = SYMBOL)

if (nrow(loc) == 0) stop("Failed to map gene locations")

write.csv(loc, file.path(out_data, "Fig15_key_gene_locations.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# RCircos plot
# -----------------------------------------------------------------------------
# Use hg19 cytobands shipped with RCircos (works for visualization).

data(UCSC.HG19.Human.CytoBandIdeogram, package = "RCircos")
cyto.info <- UCSC.HG19.Human.CytoBandIdeogram

# Keep standard chromosomes
cyto.info <- cyto.info[cyto.info$Chromosome %in% unique(cyto.info$Chromosome), ]

# Use 2 outside tracks: one for connectors, one for labels
# (After ideogram plot, RCircos can shift track.out.start; 2 tracks avoids out-of-plot-area errors)
RCircos.Set.Core.Components(cyto.info, tracks.inside = 0, tracks.outside = 4)

plot_fun <- function() {
  RCircos.Initialize.Plot.Parameters(tracks.inside = 0, tracks.outside = 4)
  RCircos.Set.Plot.Area()
  RCircos.Chromosome.Ideogram.Plot()
  RCircos.Ideogram.Tick.Plot()

  # connectors + gene names on outside tracks
  RCircos.Gene.Connector.Plot(loc, track.num = 1, side = "out")
  RCircos.Gene.Name.Plot(loc, name.col = 4, track.num = 2, side = "out")

  title("Fig15 Chromosome location of key genes")
}

png(file.path(out_fig, "Fig15_chromosome_location.png"), width = 2400, height = 2400, res = 300)
plot_fun()
dev.off()

pdf(file.path(out_fig, "Fig15_chromosome_location.pdf"), width = 8, height = 8)
plot_fun()
dev.off()

cat("\nDone!\n")
