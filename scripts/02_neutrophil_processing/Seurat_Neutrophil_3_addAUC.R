## add AUCell score for cytokines, ISG, granules, maturation

library(AUCell)
library(Seurat)
library(pheatmap)
library(cowplot)

Granule_list <- read.table('Genelist/Genelist_Granule.txt')$V1
Maturation_list <- read.table('Genelist/Genelist_Maturation.txt')$V1
IFN_100_list <- read.table('Genelist/Genelist_IFN100.txt')$V1
Cytokine_list <- read.table('Genelist/Genelist_Cytokines.txt')$V1


genesets <- list(IFN_100 = IFN_100_list,
                 Granule = Granule_list,
                 Maturation = Maturation_list,
                 Cytokine = Cytokine_list)


exprMatrix_RNA <- neutrophil@assays$RNA@data
RNA_cells_rankings <- AUCell_buildRankings(exprMatrix_RNA, plotStats=FALSE)
RNA_cells_AUC <- AUCell_calcAUC(genesets, RNA_cells_rankings)


if(identical(colnames(neutrophil), colnames(getAUC(RNA_cells_AUC)))){
   AUC_assays <- t(getAUC(RNA_cells_AUC))
   colnames(AUC_assays) <- paste('AUCell', colnames(AUC_assays), sep = '_')
   neutrophil@meta.data <- cbind(neutrophil@meta.data, AUC_assays)}


################################################################# Median line
cluster_maturation <- neutrophil@meta.data %>%
  group_by(cluster_level2) %>%
  summarise(mean_maturation = mean(AUCell_Maturation), median_maturation = median(AUCell_Maturation),
            mean_granule = mean(AUCell_Granule), median_granule = median(AUCell_Granule),
            mean_IFN = mean(AUCell_IFN_100), median_IFN = median(AUCell_IFN_100),
            mean_cytokine = mean(AUCell_Cytokine), median_cytokine = median(AUCell_Cytokine))

all_maturation <- neutrophil@meta.data %>% 
     summarise(mean_maturation = mean(AUCell_Maturation), median_maturation = median(AUCell_Maturation),
               mean_granule = mean(AUCell_Granule), median_granule = median(AUCell_Granule),
               mean_IFN = mean(AUCell_IFN_100), median_IFN = median(AUCell_IFN_100),
               mean_cytokine = mean(AUCell_Cytokine), median_cytokine = median(AUCell_Cytokine))

cluster_maturation$mean_maturation > all_maturation$mean_maturation
cluster_maturation$median_maturation > all_maturation$median_maturation
cluster_maturation$cluster_level2[cluster_maturation$median_maturation > all_maturation$median_maturation]
cluster_maturation$cluster_level2[cluster_maturation$median_maturation <= all_maturation$median_maturation]

VlnPlot(neutrophil, c('AUCell_Maturation'), pt.size=0) + 
 geom_hline(yintercept = 0.7) +
   geom_hline(yintercept = as.numeric(all_maturation$mean_maturation), linetype = "dashed", color = "red")

auc_to_plot <- c('AUCell_Granule','AUCell_Maturation','AUCell_IFN_100','AUCell_Cytokine')
p_list <- lapply(auc_to_plot, function(auc){
   v_median <- median(neutrophil[[auc]][,1])
   print(v_median)
   p <- VlnPlot(neutrophil, auc, pt.size=0) + geom_hline(yintercept = v_median, linetype = "dashed", color = "red") + theme(legend.position = "none")
})
plot_grid(plotlist = p_list, ncol = 2)
