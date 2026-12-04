## Identify correlations of whole blood neutrophils with kidney neutrophils
## In total, we have 14 neutrophil clusters in blood neutrophils, kidney has much less neutrophils in both scRNA and spatial transcriptomics
## And we are interested in neutrophils in which neutrophils subcluster does kidney come from


library(Seurat)
library(pheatmap)

## blood neutrophil
blood_neutrophil <- neutrophil
Idents(blood_neutrophil) <- 'cluster_level2'
DefaultAssay(blood_neutrophil) <- 'RNA'

## kidney neutrophil
kidney_neutrophil <- subset(kidney_combined, subset = label == 'Neu')

## mapping
kidney_neutrophil <- NormalizeData(kidney_neutrophil)
neutrophil.anchors <- FindTransferAnchors(reference = blood_neutrophil, query = kidney_neutrophil, dims = 1:30, reference.reduction = "pca")
predictions <- TransferData(anchorset = neutrophil.anchors, refdata = blood_neutrophil$cluster_level2, dims = 1:30)
kidney_neutrophil <- AddMetaData(kidney_neutrophil, metadata = predictions)

table(kidney_neutrophil$predicted.id)
ggplot(kidney_neutrophil@meta.data, aes(x = st, fill = predicted.id)) + 
    geom_bar(position = 'stack') +
    theme_classic() +
    labs(title = "Neutrophils", x = "kidney", y = "Proportion")

## Unimodal UMAP Projection
kidney_neutrophil <- MapQuery(anchorset = neutrophil.anchors, reference = blood_neutrophil, query = kidney_neutrophil,
    refdata = list(celltype = "cluster_level2"), reference.reduction = "pca", reduction.model = "umap")
kidney_neutrophil <- ProjectUMAP(query = kidney_neutrophil, query.reduction = "ref.pca", reference = blood_neutrophil,
    reference.reduction = "pca", reduction.model = "umap")

## levels
kidney_neutrophil$predicted.celltype <- factor(kidney_neutrophil$predicted.celltype, levels = c(paste0("C",1:5), paste0("C",7:11), "C13"))
Idents(kidney_neutrophil) <- 'predicted.celltype'

p1 <- DimPlot(blood_neutrophil, reduction = "umap", group.by = "cluster_level2", label = TRUE, label.size = 3,
    repel = TRUE) + NoLegend() + ggtitle("Reference annotations")
p2 <- DimPlot(kidney_neutrophil, reduction = "ref.umap", group.by = "predicted.celltype", label = TRUE,
    label.size = 3, repel = TRUE) + #NoLegend() + ggtitle("Query transferred labels")
p1 + p2

