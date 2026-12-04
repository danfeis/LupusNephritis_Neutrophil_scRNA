# ==============================================================================
# Centralized Path Configuration (Template)
# ==============================================================================
# Update the paths below to match your local / HPC environment before running.
# Original scripts in `scripts/` are preserved verbatim; you can either mirror
# the expected directory layout under `PROJECT_DIR` or source this file.

PROJECT_DIR <- "."

# Core project directories
CELLRANGER_DIR <- file.path(PROJECT_DIR, "CellRanger")
RDATA_DIR      <- file.path(PROJECT_DIR, "RData")
GENELIST_DIR   <- file.path(PROJECT_DIR, "Genelist")
FIGURES_DIR    <- file.path(PROJECT_DIR, "Figures")
SUPP_FIG_DIR   <- file.path(PROJECT_DIR, "SupplementaryFigure")
SUPP_TAB_DIR   <- file.path(PROJECT_DIR, "SupplementaryTable")

# Reference genome (10x Genomics mm10-2020-A)
REF_MM10_GTF   <- "/path/to/refdata-gex-mm10-2020-A/genes/genes.gtf"

# Companion Kidney scRNA-seq objects (for cross-tissue neutrophil analysis)
KIDNEY_COMBINED_RDATA <- "/path/to/scRNA_kidney_mouse/RData/Kidney_Combined.RData"

# External databases
LINCS_DIR      <- file.path(PROJECT_DIR, "LINCS")          # GSE92742, GSE70138, FDA Drugs@FDA
LINCS_PRL_GMT  <- "/path/to/LINCS_PRL_top250.gmt"
SCENIC_DB_DIR  <- file.path(PROJECT_DIR, "SCENIC_CellType") # mm10 cisTarget feather & motifs tbl
MAGMA_DIR      <- file.path(PROJECT_DIR, "MAGMA")
