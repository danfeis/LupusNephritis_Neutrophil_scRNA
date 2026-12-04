## Harmony integration, UMAP, and high-resolution clustering for MRL/lpr kidney scRNA-seq

library(Seurat)
library(ggplot2)
library(harmony)

DefaultAssay(kidney_combined) <- "integrated"
kidney_combined <- ScaleData(kidney_combined, verbose = FALSE)
kidney_combined <- RunPCA(kidney_combined, npcs = 50, verbose = FALSE)
ElbowPlot(kidney_combined, ndims = 50)
kidney_combined <- RunHarmony(kidney_combined, "orig.ident") # harmony batch remove

kidney_combined <- RunUMAP(kidney_combined, reduction = "harmony", dims = 1:35)
kidney_combined <- FindNeighbors(kidney_combined, reduction = "harmony", dims = 1:35, k.param = 10)
kidney_combined <- FindClusters(kidney_combined, resolution = 3.0)
DimPlot(kidney_combined, label = TRUE)
