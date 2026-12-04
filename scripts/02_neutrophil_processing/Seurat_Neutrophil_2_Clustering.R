## seurat clustering for neutrophil UMAP and remove cluster 20/24/25, then UMAP and clustering again
## cluster20/25: T cell marker Cd3e/Cd3g/Lck
## cluster 24: Lymphocyte and NK, Cd2/Nkg7/Klrb1c

library(Seurat)

## remove cluster 20/24/25
cluster_to_remove <- c("20","24","25")
neutrophil <- subset(neutrophil, idents = cluster_to_remove, invert = TRUE) # 33,445


## UMAP again
neutrophil <- NormalizeData(neutrophil)
neutrophil <- FindVariableFeatures(neutrophil, selection.method = "vst", nfeatures = 3000)
neutrophil <- ScaleData(neutrophil, verbose = FALSE)
neutrophil <- RunPCA(neutrophil, npcs = 50, verbose = FALSE)
ElbowPlot(neutrophil, n = 50)
neutrophil <- RunHarmony(neutrophil, group.by.vars = "orig.ident", plot_convergence = TRUE)
neutrophil <- RunUMAP(neutrophil, reduction = "harmony", dims = 1:30, seed.use = 12, return.model=TRUE)
DimPlot(neutrophil, label =T)
neutrophil <- FindNeighbors(neutrophil, reduction = "harmony", dims = 1:30, k.param = 20) # dim = 15, k = 15
neutrophil <- FindClusters(neutrophil, resolution = 0.8) # resolution = 0.7
DimPlot(neutrophil, label =T)


for(k in c(5,10,15,20)){
        for(r in c(1.2,1.5,2.0,2.5)){
        neutrophil <- FindNeighbors(neutrophil, reduction = "harmony", dims = 1:30, k.param = k) #20
        neutrophil <- FindClusters(neutrophil, resolution = r)
        p <- DimPlot(neutrophil, group.by = 'seurat_clusters', label = TRUE)
        f <- paste0('Images/UMAP_Neutrophil_dim30_k',k,'_reso0',10*r,'.png')
        ggsave(f, p, width = 10, height = 10)}
}

neutrophil <- FindNeighbors(neutrophil, reduction = "harmony", dims = 1:30, k.param = 20) # dim = 15, k = 15
neutrophil <- FindClusters(neutrophil, resolution = 2.5) # resolution = 0.7
DimPlot(neutrophil, label =T)
VlnPlot(neutrophil, c('Ifit1','Ifit3','Herc6','Camp'), pt.size=0, ncol=2)

ggplot(neutrophil@meta.data, aes(x = orig.ident, fill = seurat_clusters)) +
        geom_bar(position = 'fill') +
        scale_fill_brewer(palette = "Set3") +
        theme_classic() +
        theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))

ggplot(neutrophil@meta.data, aes(x = stages, fill = seurat_clusters)) +
        geom_bar(position = 'fill') +
        scale_fill_brewer(palette = "Set3") +
        theme_classic() +
        theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))

neu_clean <- BuildClusterTree(neutrophil, dims = 1:30)
PlotClusterTree(neu_clean)