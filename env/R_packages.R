# ==============================================================================
# R / Bioconductor Dependencies for LN Neutrophil scRNA-seq Analysis
# ==============================================================================

cran_pkgs <- c(
  "Seurat", "SoupX", "harmony", "tidyverse", "dplyr", "tidyr", "stringr",
  "ggplot2", "pheatmap", "cowplot", "patchwork", "ggpubr", "ggrepel",
  "viridis", "RColorBrewer", "colorspace", "reshape2", "matrixStats",
  "mclust", "uwot", "mgcv", "clinfun", "rstatix", "openxlsx",
  "future", "future.apply", "doParallel", "foreach", "RhpcBLASctl",
  "network", "networkD3", "htmlwidgets", "ggVennDiagram", "gridExtra",
  "ggplotify", "gridGraphics"
)

bioc_pkgs <- c(
  "SingleCellExperiment", "AUCell", "slingshot", "tradeSeq",
  "fgsea", "cmapR", "DESeq2", "edgeR", "limma", "KEGGREST",
  "org.Mm.eg.db", "rtracklayer", "GenomicFeatures", "GenomicRanges",
  "BiocParallel"
)

# GitHub-hosted packages (install via remotes::install_github):
# - chris-mcginnis-ucsf/DoubletFinder
# - sqjin/CellChat
# - cole-trapnell-lab/monocle3
# - velocyto-team/velocyto.R
# - satijalab/seurat-wrappers (SeuratWrappers)
# - mojaveazure/seurat-disk (SeuratDisk)

install_missing <- function() {
  missing_cran <- setdiff(cran_pkgs, rownames(installed.packages()))
  if (length(missing_cran) > 0) install.packages(missing_cran)

  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  missing_bioc <- setdiff(bioc_pkgs, rownames(installed.packages()))
  if (length(missing_bioc) > 0) BiocManager::install(missing_bioc)
}

# Run install_missing() if needed
