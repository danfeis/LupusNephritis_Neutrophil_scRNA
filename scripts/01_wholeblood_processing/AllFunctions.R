library(Seurat)

SeuratCluster <- function(filtered_object, min.features = 200, mt = 10){
  seurat_object <- CreateSeuratObject(filtered_object)
  seurat_object <- NormalizeData(seurat_object)
  seurat_object <- FindVariableFeatures(seurat_object, selection.method = "vst", nfeatures = 3000)
  seurat_object <- ScaleData(seurat_object)
  seurat_object <- RunPCA(seurat_object, npcs = 30)
  seurat_object <- RunUMAP(seurat_object, dims = 1:30)
  seurat_object <- FindNeighbors(seurat_object, dims = 1:30, k.param = 10)
  seurat_object <- FindClusters(seurat_object, resolution =  0.5)
  
  # cluster info
  clusters <- seurat_object$seurat_clusters
  names(clusters) <- colnames(seurat_object)
  umap <- seurat_object@reductions$umap@cell.embeddings
  
  return(list("clusters" = clusters,
              "umap" = umap))
}

DoubletFinder <- function(seurat_obj, exp_rate = 0.075, PC = 30, pK.limit = NULL){

  sweep.res.list <- paramSweep(seurat_obj, PCs = 1:PC, sct = FALSE)
  sweep.stats <- summarizeSweep(sweep.res.list, GT = FALSE)
  bcmvn <- find.pK(sweep.stats)
  bcmvn_limit <- bcmvn
  ##------------------------ limit pK, tailored for tissues
  if(!is.na(pK.limit)){
    bcmvn$pK_num <- as.numeric(as.character(bcmvn$pK))
    bcmvn_limit <- bcmvn[bcmvn$pK_num <= pK.limit, ] # for PBMC data, pK > 0.1 resulting in poor DoubletFinder performance
  }
  ##------------------------
  best.pK <- as.numeric(as.character(bcmvn_limit$pK[which.max(bcmvn_limit$BCmetric)])) # Optimize pK
  annotations <- seurat_obj$seurat_clusters # use cluster information as annotations
  homotypic.prop <- modelHomotypic(annotations) # homo doublets
  exp_rate <- exp_rate # revise for sample count, for sample around 13000, the rate would be 7.5%
  nExp_poi <- round(exp_rate*nrow(seurat_obj@meta.data))  ## Assuming 7.5% doublet formation rate - tailor for your dataset
  nExp_poi_adj <- round(nExp_poi*(1-homotypic.prop)) # adjusted
  seurat_obj <- doubletFinder(seurat_obj, PCs = 1:PC, pN = 0.25, pK = best.pK, nExp = nExp_poi_adj, reuse.pANN = FALSE, sct = FALSE) # use optimized pK

  return(seurat_obj)
}
