## slingshot for neutrophil P2
## conda activate hdf5

library(slingshot)
library(tidyverse)
library(uwot)
library(mclust)
library(RColorBrewer)
library(grDevices)
library(SingleCellExperiment)
library(Seurat)
library(cowplot)

## subset clusters
neutrophil_P2 <- subset(neutrophil, idents = setdiff(levels(neutrophil), c('C1', 'C2', 'C3')))
neutrophil_P2$cluster_level2 <- droplevels(neutrophil_P2$cluster_level2)

## convert as singlecellexperiment object
dm_ev <- neutrophil_P2@reductions$umap@cell.embeddings
sce <- as.SingleCellExperiment(neutrophil_P2)
reducedDims(sce)$UMAP <- as.matrix(dm_ev) # diffmap as embeddings

sce_cluster_level2 <- slingshot(
  sce,
  reducedDim    = "UMAP",
  clusterLabels = "cluster_level2", # cluster with merged subclusters
  start.clus    = c("C0"),
  end.clus = c("C11"),
  extend = 'n', # end with cluster center
  stretch = 0.2
)

# Pseudotime (combine multiple lineages by mean if needed)
pt_mat <- slingPseudotime(sce_cluster_level2)             # cells × lineages
cw_mat <- slingCurveWeights(sce_cluster_level2)           # cells × lineages
lineages <- SlingshotDataSet(sce_cluster_level2) 
pt_combined <- rowMeans(as.matrix(pt_mat), na.rm = TRUE)  # combine if multiple

# > lineages
# class: SlingshotDataSet

#  Samples Dimensions
#    33449          2

# lineages: 5
# Lineage1: C0  C4  C5  C12  C9  C8  C10
# Lineage2: C0  C4  C5  C12  C9  C11
# Lineage3: C0  C4  C5  C12  C7
# Lineage4: C0  C4  C5  C12  C13
# Lineage5: C0  C4  C5  C6

# curves: 5
# Curve1: Length: 16.212  Samples: 15935.61
# Curve2: Length: 18.701  Samples: 17037.15
# Curve3: Length: 20.655  Samples: 14113.02
# Curve4: Length: 16.27   Samples: 16296.32
# Curve5: Length: 19.803  Samples: 9775.19
