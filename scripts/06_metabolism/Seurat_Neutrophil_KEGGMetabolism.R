## evaluate and add KEGG metabolism genes
## 1. metabolism with neutrophil cluster metabolism
## 2. metabolism with neutrophil disease stages


library(reshape2)
library(AUCell)
library(pheatmap)
library(tidyverse)
library(KEGGREST)
library(ggpubr)
library(clinfun)

kegg_metabolism <- read_tsv('KEGG_hsa_metabolism2.tsv')

kegg_metabolism_genesets <- lapply(unique(kegg_metabolism$Pathways), function(pathway){
    pathway_df <- kegg_metabolism %>% filter(Pathways==pathway)
    pathway_genes <- as.vector(pathway_df$GeneSymbol)
})
names(kegg_metabolism_genesets) <- unique(kegg_metabolism$Description)

## AUC
exprMatrix_RNA <- neutrophil@assays$RNA@data
RNA_cells_rankings <- AUCell_buildRankings(exprMatrix_RNA, plotStats=FALSE)
RNA_cells_AUC <- AUCell_calcAUC(kegg_metabolism_genesets, RNA_cells_rankings)

if(identical(colnames(neutrophil), colnames(getAUC(RNA_cells_AUC)))){
   AUC_assays <- t(getAUC(RNA_cells_AUC))
   neutrophil@meta.data <- cbind(neutrophil@meta.data, AUC_assays)}

################################################################# Figure1: Metabolism in neutrophil cluster
## 1. FeaturePlot
AUCell_metabolism_list <- colnames(neutrophil@meta.data)[startsWith(colnames(neutrophil@meta.data),'hsa')]

n_metabolism <- length(AUCell_metabolism_list)
for(i in 1:n_metabolism){
  meta <- AUCell_metabolism_list[i]
  p <- FeaturePlot(neutrophil, meta)
}

## 2. VlnPlot
p1 <- VlnPlot(neutrophil, AUCell_metabolism_list[1:20], ncol = 5, pt.size=0)
p2 <- VlnPlot(neutrophil, AUCell_metabolism_list[21:40], ncol = 5, pt.size=0)
p3 <- VlnPlot(neutrophil, AUCell_metabolism_list[41:60], ncol = 5, pt.size=0)
p4 <- VlnPlot(neutrophil, AUCell_metabolism_list[61:80], ncol = 5, pt.size=0)
p5 <- VlnPlot(neutrophil, AUCell_metabolism_list[81:82], ncol = 5, pt.size=0)


################################################################# Figure2: Metabolism in neutrophil groups
AUCell_metabolism_avg_cluster <- neutrophil@meta.data %>%
  group_by(cluster_level2) %>%
  summarise(across(.cols = all_of(AUCell_metabolism_list), .fns = median, na.rm = TRUE)) %>%
  pivot_longer(cols = AUCell_metabolism_list, names_to = 'Metabolism', values_to  = 'Median') %>%
  ungroup()

AUCell_metabolism_avg_maturation <- neutrophil@meta.data %>%
  group_by(maturation_group) %>%
  summarise(across(.cols = all_of(AUCell_metabolism_list), .fns = median, na.rm = TRUE)) %>%
  pivot_longer(cols = AUCell_metabolism_list, names_to = 'Metabolism', values_to  = 'Median') %>%
  ungroup()

AUCell_metabolism_avg_stages <- neutrophil@meta.data %>%
  group_by(stages) %>%
  summarise(across(.cols = all_of(AUCell_metabolism_list), .fns = median, na.rm = TRUE)) %>%
  pivot_longer(cols = AUCell_metabolism_list, names_to = 'Metabolism', values_to  = 'Median') %>%
  ungroup()

neutrophil$cluster_level2.stages <- paste(neutrophil$cluster_level2, neutrophil$stages, sep = '_')
AUCell_metabolism_avg_clusterstages <- neutrophil@meta.data %>%
  group_by(cluster_level2.stages) %>%
  summarise(across(.cols = all_of(AUCell_metabolism_list), .fns = median, na.rm = TRUE)) %>%
  pivot_longer(cols = AUCell_metabolism_list, names_to = 'Metabolism', values_to  = 'Median') %>%
  ungroup()

