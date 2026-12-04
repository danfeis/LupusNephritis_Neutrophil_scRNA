## Kidney scRNA-seq Preprocessing & Integration
## 1. Run SoupX for ambient RNA correction (per sample)
## 2. Run DoubletFinder for doublet identification and removal (per sample)
## 3. Integrate SoupX-corrected, singlet-filtered samples with Seurat

library(Seurat)
library(SoupX)
library(DoubletFinder)
library(ggplot2)
library(tidyverse)
source("AllFunctions.R") # SoupX & DoubletFinder helper functions

cellranger_dir <- "./CellRanger"

## kidney sample cellranger
folders <- list.files(cellranger_dir, full.names = FALSE, recursive = FALSE, include.dirs = TRUE)
folders <- folders[file.info(file.path(cellranger_dir, folders))$isdir]

## ============================================================================
## Part 1. Per-sample SoupX ambient RNA correction & QC
## ============================================================================
SeuratObject_SoupX_list <- list()

for (s_name in folders) {

    ## 1. sample cellranger PATH
    print(paste('Sample', s_name, 'is loading.'))

    ## 2. SoupX for ambient RNA removal
    path_raw <- file.path(cellranger_dir, s_name, 'outs', 'raw_feature_bc_matrix')
    path_filtered <- file.path(cellranger_dir, s_name, 'outs', 'filtered_feature_bc_matrix')
    raw_object <- Seurat::Read10X(path_raw) # cellranger raw matrix
    filtered_object <- Seurat::Read10X(path_filtered) # cellranger filtered matrix
    cl <- SeuratCluster(filtered_object, min.features = 200, mt = 10) # all-in-one clustering
    sc <- SoupChannel(raw_object, filtered_object) # SoupX
    sc <- setClusters(sc, cl$clusters)
    sc <- setDR(sc, cl$umap)
    sc <- autoEstCont(sc) # estimate count
    out <- adjustCounts(sc, roundToInt = TRUE) # adjust and round count
    print(paste('Sample', s_name, 'SoupX correction done.'))

    ## 3. Seurat for SoupX corrected matrix
    s_seurat_obj_corrected <- CreateSeuratObject(counts = out, min.cells = 3, project = s_name, min.features = 200)
    s_seurat_obj_corrected$tissue <- 'kidney'
    s_seurat_obj_corrected[["percent.mt"]] <- PercentageFeatureSet(s_seurat_obj_corrected, pattern = "^mt-") # mt
    s_seurat_obj_corrected <- subset(s_seurat_obj_corrected, percent.mt < 50 & nFeature_RNA < 3500 & nFeature_RNA > 200)
    s_seurat_obj_corrected <- NormalizeData(s_seurat_obj_corrected) # normalize and hvg for integration
    s_seurat_obj_corrected <- FindVariableFeatures(s_seurat_obj_corrected, selection.method = "vst", nfeatures = 3000)

    ## 4. Seurat downstream clustering for doublet identification
    s_seurat_obj_corrected <- ScaleData(s_seurat_obj_corrected, verbose = FALSE)
    s_seurat_obj_corrected <- RunPCA(s_seurat_obj_corrected, npcs = 50, verbose = FALSE)
    s_seurat_obj_corrected <- RunUMAP(s_seurat_obj_corrected, reduction = "pca", dims = 1:30)
    s_seurat_obj_corrected <- FindNeighbors(s_seurat_obj_corrected, reduction = "pca", dims = 1:30, k.param = 10)
    s_seurat_obj_corrected <- FindClusters(s_seurat_obj_corrected, resolution = 0.5)

    ## append to list
    SeuratObject_SoupX_list <- c(SeuratObject_SoupX_list, s_seurat_obj_corrected)
}


## ============================================================================
## Part 2. Per-sample DoubletFinder identification & removal
## ============================================================================
rmDoublet_list <- lapply(SeuratObject_SoupX_list, function(s_seurat_obj) {

    sample_name <- as.character(unique(s_seurat_obj$orig.ident))
    print(paste0('DoubletFinder is running for sample ', sample_name))

    ## doublet identification
    res <- DoubletFinder(s_seurat_obj, exp_rate = 0.075, PC = 30, pK.limit = FALSE)
    s_seurat_obj_doublet <- res$obj
    bcmvn <- res$bcmvn

    ## rm doublet
    cols_to_plot <- colnames(s_seurat_obj_doublet@meta.data)[startsWith(colnames(s_seurat_obj_doublet@meta.data), 'DF')]
    cells_keep <- rownames(s_seurat_obj_doublet@meta.data)[s_seurat_obj_doublet@meta.data[[cols_to_plot]] == "Singlet"]
    s_seurat_obj_rmdoublet <- subset(s_seurat_obj_doublet, cells = cells_keep)

    ## return obj, obj_rmdoublet, bcmvn
    list(
        sample = sample_name,
        obj_doublet = s_seurat_obj_doublet,
        bcmvn = bcmvn,
        obj_rmdoublet = s_seurat_obj_rmdoublet
    )
})

sample_lists <- sapply(rmDoublet_list, function(x) x$sample)
SeuratObject_SoupX_Doublet_list <- setNames(lapply(rmDoublet_list, function(x) x$obj_doublet), sample_lists)
bcmvn_list <- setNames(lapply(rmDoublet_list, function(x) x$bcmvn), sample_lists)
SeuratObject_SoupX_rmDoublet_list <- setNames(lapply(rmDoublet_list, function(x) x$obj_rmdoublet), sample_lists)


## ============================================================================
## Part 3. Metadata harmonization, re-normalization & Seurat integration
## ============================================================================
## doublet columns rename
SeuratObject_SoupX_rmDoublet_list <- lapply(SeuratObject_SoupX_rmDoublet_list, function(seurat_obj) {
  meta <- seurat_obj@meta.data
  pann_cols <- grep("^pANN_", colnames(meta), value = TRUE) # pANN cols
  df_cols   <- grep("^DF\\.classifications_", colnames(meta), value = TRUE) # DF classification cols
  meta <- meta %>% rename(Doublet.pANN = pann_cols, Doublet.DF = df_cols) %>% mutate(Doublet.param = pann_cols) # rename
  seurat_obj@meta.data <- meta
  return(seurat_obj)
})

## normalize and hvg again for integration
SeuratObject_SoupX_rmDoublet_list <- lapply(SeuratObject_SoupX_rmDoublet_list, function(seurat_obj) {
  seurat_obj <- NormalizeData(seurat_obj) # normalize and hvg for integration
  seurat_obj <- FindVariableFeatures(seurat_obj, selection.method = "vst", nfeatures = 3000)
  return(seurat_obj)
})

## Integration
features <- SelectIntegrationFeatures(object.list = SeuratObject_SoupX_rmDoublet_list)
kidney_anchors <- FindIntegrationAnchors(object.list = SeuratObject_SoupX_rmDoublet_list, anchor.features = features)
kidney_combined <- IntegrateData(anchorset = kidney_anchors)
