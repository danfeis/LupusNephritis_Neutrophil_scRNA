## re-clustering and UMAP for neutrophils from whole blood cells

library(Seurat)
library(harmony)

## subset neutrophils
neutrophil <- subset(wholeblood_combined, subset = label=='Neutrophil') # 34,162

DefaultAssay(neutrophil) <- 'RNA'
## re clustering
neutrophil <- NormalizeData(neutrophil)
neutrophil <- FindVariableFeatures(neutrophil, selection.method = "vst", nfeatures = 3000)
neutrophil <- ScaleData(neutrophil, verbose = FALSE)
neutrophil <- RunPCA(neutrophil, npcs = 30, verbose = FALSE)
ElbowPlot(neutrophil, n = 50)
neutrophil <- RunHarmony(neutrophil, group.by.vars = "orig.ident", plot_convergence = TRUE)
neutrophil <- RunUMAP(neutrophil, reduction = "harmony", dims = 1:20, seed.use = 1, return.model=TRUE)
DimPlot(neutrophil, label =T)
neutrophil <- FindNeighbors(neutrophil, reduction = "harmony", dims = 1:20, k.param = 10) # dim = 15, k = 15
neutrophil <- FindClusters(neutrophil, resolution = 0.8) # resolution = 0.7
DimPlot(neutrophil, label =T)


for(k in c(5,10,15,20)){
        for(r in c(0.5,0.6,0.7,0.8,0.9,1.0,1.2,1.5,2.0)){
        neutrophil <- FindNeighbors(neutrophil, reduction = "harmony", dims = 1:20, k.param = k) #20
        neutrophil <- FindClusters(neutrophil, resolution = r)
        p <- DimPlot(neutrophil, group.by = 'seurat_clusters', label = TRUE)
        f <- paste0('Images/UMAP_Neutrophil_dim20_k',k,'_reso0',10*r,'.png')
        ggsave(f, p, width = 10, height = 10)}
}

neutrophil <- FindNeighbors(neutrophil, reduction = "harmony", dims = 1:20, k.param = 10) # dim = 15, k = 15
neutrophil <- FindClusters(neutrophil, resolution = 1.5) # resolution = 0.7
DimPlot(neutrophil, label =T)