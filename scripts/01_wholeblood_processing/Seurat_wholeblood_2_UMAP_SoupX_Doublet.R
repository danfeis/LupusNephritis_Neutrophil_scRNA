## UMAP for integrated samples with SoupX correction and doublet removal

library(Seurat)
library(ggplot2)
library(harmony)

DefaultAssay(wholeblood_combined) <- "integrated"
wholeblood_combined <- ScaleData(wholeblood_combined, verbose = FALSE)
wholeblood_combined <- RunPCA(wholeblood_combined, npcs = 50, verbose = FALSE)
ElbowPlot(wholeblood_combined, ndims = 50)
wholeblood_combined <- RunHarmony(wholeblood_combined, "orig.ident") # harmony batch remove
wholeblood_combined <- RunUMAP(wholeblood_combined, reduction = "harmony", dims = 1:30)
wholeblood_combined <- FindNeighbors(wholeblood_combined, reduction = "harmony", dims = 1:30, k.param = 10)
wholeblood_combined <- FindClusters(wholeblood_combined, resolution = 0.5)
DimPlot(wholeblood_combined, label = TRUE)


#--------------------------- Run UMAP --------------------------
dim_list <- c(15,20,25,30,35,40,50)
k_list <- c(5,10,15,20,25,30)
reso_list <- c(0.5,0.7,0.8,1.0)

for(dim in dim_list){
    wholeblood_combined <- RunUMAP(wholeblood_combined, reduction = "harmony", dims = 1:dim)
    for(k in k_list){
        for(r in reso_list){
            wholeblood_combined <- FindNeighbors(wholeblood_combined, reduction = "harmony", dims = 1:dim, k.param = k)
            wholeblood_combined <- FindClusters(wholeblood_combined, resolution = r)
            p <- DimPlot(wholeblood_combined, label = TRUE)
            ggsave(paste0('Images/SoupX_rmDoublet_UMAP_wholeblood_dim',dim,'_k',k,'_reso',r,'.pdf'), p, width = 10, height = 10)
        }
    }
}


#--------------------------- Save obj --------------------------
wholeblood_combined <- RunUMAP(wholeblood_combined, reduction = "harmony", dims = 1:30)
wholeblood_combined <- FindNeighbors(wholeblood_combined, reduction = "harmony", dims = 1:30, k.param = 20)
wholeblood_combined <- FindClusters(wholeblood_combined, resolution = 2.5) ## increase resolution for CD4+/CD8+ T cell separation

DimPlot(wholeblood_combined, label = TRUE)
FeaturePlot(wholeblood_combined, features = c('Cd3d','Cd4','Cd8a'), ncol = 3)
VlnPlot(wholeblood_combined, features = c('Cd4','Cd8a'), pt.size=0)
