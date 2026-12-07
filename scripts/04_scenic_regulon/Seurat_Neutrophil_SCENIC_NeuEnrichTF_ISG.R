## Neutrophil TFs regulating ISGs
## Compute ISG score with AUCScore for ISG regulation enrichment analysis for 

library(Seurat)
library(tidyverse)
library(AUCell)
library(RColorBrewer)

## SCENIC
TF_target <- read_tsv('SCENIC_TFTarget_Neutrophil_Select.tsv.gz')

## Neutrophil TF
Neu_TF <- read.csv('Genelist_SCENIC_NeuTF.csv')
Neu_TF_all <- Neu_TF$TF
Neu_TF_M1 <- (Neu_TF %>% filter(Group=='Imm_G1'))$TF
Neu_TF_M2 <- (Neu_TF %>% filter(Group=='Imm_G2'))$TF
Neu_TF_M3 <- (Neu_TF %>% filter(Group=='Mat'))$TF
Neu_TF_M4 <- (Neu_TF %>% filter(Group=='Common'))$TF

## ISG
ISG <- read.table('Genelist/Genelist_IFN100.txt')$V1

##----------------------------------------------- IFN score of each TF
# IFN associated TF regulations
# 1. TF in Neu_TF_all (Neutrophil)
# 2. IFN as TargetGene
# IFN list, TF in Neu_TF_all and IFN as TargetGene
IFN_target_df <- TF_target %>% filter(TF %in% Neu_TF_all, TargetGene %in% ISG) # 15,978, 34 TF
IFN_target_df_immature <- TF_target %>% filter(TF %in% c(Neu_TF_M1,Neu_TF_M2), TargetGene %in% ISG) # 68, 7 TF
IFN_target_df_mature <- TF_target %>% filter(TF %in% Neu_TF_M3, TargetGene %in% ISG) #  15,729, 21 TF

IFN_TF_list <- unique(IFN_target_df$TF) # 56-->34 TF
IFN_target_list <- unique(IFN_target_df$TargetGene) # 66 IFN genes
IFN_target_list_immature <- unique(IFN_target_df_immature$TargetGene) # 9 IFN genes
IFN_target_list_mature <- unique(IFN_target_df_mature$TargetGene) # 58 IFN genes

# expr rank
exprMatrix_RNA <- neutrophil@assays$RNA@data
exprMatrix_RNA_ranked <- AUCell_buildRankings(exprMatrix_RNA, plotStats=FALSE)

geneSets1 <- list(IFN_Immature = IFN_target_list_immature)
geneSets2 <- list(IFN_Mature = IFN_target_list_mature)
geneSets3 <- list(IFN_100 = ISG)


# score
IFN_score_df <- data.frame()

for(tf in Neu_TF_all){
   TF_target_df <- TF_target %>% filter(TF==tf)
   TF_target_list <- unique(TF_target_df$TargetGene)
   TF_target_expr_ranked <- exprMatrix_RNA_ranked[TF_target_list,]

   print(tf)

   # immature
   TF_target_AUC_immature_assays <- tryCatch(
      {
         print('immature')
         TF_target_AUC_immature <- AUCell_calcAUC(geneSets1, TF_target_expr_ranked,  aucMaxRank  = nrow(TF_target_expr_ranked)) # less then 20% genes in geneSets are included
         TF_target_AUC_immature_assays <- getAUC(TF_target_AUC_immature)
         rownames(TF_target_AUC_immature_assays) <- paste(get('tf'), rownames(TF_target_AUC_immature_assays), sep = '_')
         
         TF_target_AUC_immature_assays
      },
      error = function(e) {
         print('immature error')
         TF_target_AUC_immature_assays <- data.frame(matrix(0, nrow=1, ncol = ncol(TF_target_expr_ranked)))
         rownames(TF_target_AUC_immature_assays) <- paste(get('tf'), 'IFN_Immature', sep = '_')
         
         TF_target_AUC_immature_assays
      })

   # mature
   TF_target_AUC_mature_assays <- tryCatch(
      {
         print('mature')
         TF_target_AUC_mature <- AUCell_calcAUC(geneSets2, TF_target_expr_ranked,  aucMaxRank  = nrow(TF_target_expr_ranked)) # less then 20% genes in geneSets are included
         TF_target_AUC_mature_assays <- getAUC(TF_target_AUC_mature)
         rownames(TF_target_AUC_mature_assays) <- paste(get('tf'), rownames(TF_target_AUC_mature_assays), sep = '_')
         
         TF_target_AUC_mature_assays
      },
      error = function(e) {
         print('mature error')
         TF_target_AUC_mature_assays <- data.frame(matrix(0, nrow=1, ncol = ncol(TF_target_expr_ranked)))
         rownames(TF_target_AUC_mature_assays) <- paste(get('tf'), 'IFN_Mature', sep = '_')
         
         TF_target_AUC_mature_assays
      })
   
   # IFN 100
   TF_target_AUC_IFN100_assays <- tryCatch(
      {
         print('IFN 100')
         TF_target_AUC_IFN100 <- AUCell_calcAUC(geneSets3, TF_target_expr_ranked,  aucMaxRank  = nrow(TF_target_expr_ranked)) # less then 20% genes in geneSets are included
         TF_target_AUC_IFN100_assays <- getAUC(TF_target_AUC_IFN100)
         rownames(TF_target_AUC_IFN100_assays) <- paste(get('tf'), rownames(TF_target_AUC_IFN100_assays), sep = '_')
         
         TF_target_AUC_IFN100_assays
      },
      error = function(e) {
         print('IFN 100 error')
         TF_target_AUC_IFN100_assays <- data.frame(matrix(0, nrow=1, ncol = ncol(TF_target_expr_ranked)))
         rownames(TF_target_AUC_IFN100_assays) <- paste(get('tf'), 'IFN_100', sep = '_')
         
         TF_target_AUC_IFN100_assays
      })

   colnames(TF_target_AUC_immature_assays) <- colnames(TF_target_expr_ranked)
   colnames(TF_target_AUC_mature_assays) <- colnames(TF_target_expr_ranked)
   colnames(TF_target_AUC_IFN100_assays) <- colnames(TF_target_expr_ranked)


   IFN_score_df <- rbind(IFN_score_df, TF_target_AUC_immature_assays, TF_target_AUC_mature_assays, TF_target_AUC_IFN100_assays)
   rm(TF_target_AUC_immature_assays, TF_target_AUC_mature_assays, TF_target_AUC_IFN100_assays)
}

IFN_score_df <- data.frame(t(IFN_score_df))
neutrophil@meta.data <- cbind(neutrophil@meta.data, IFN_score_df)

## TFs with ISG enrichement
TF_IFN_list_all <- colnames(IFN_score_df)[colSums(IFN_score_df)>0]
TF_IFN_list_all <- unique(gsub('_IFN_100|_IFN_Immature|_IFN_Mature', '', TF_IFN_list_all))
TF_IFN_list_mature <- TF_IFN_list[endsWith(TF_IFN_list,'IFN_Mature')]
TF_IFN_list_immature <- TF_IFN_list[endsWith(TF_IFN_list,'IFN_Immature')]
TF_IFN_list_IFN100 <- TF_IFN_list[endsWith(TF_IFN_list,'IFN_100')]

##------------------ heatmap of median IFN score on all clusters
# TF mat, row:TF, col:clusters
# TF mat, row:TF, col:clusters
#my_TF <- c('Ets2','Fos','Cebpd','Cebpb','Fosl2','Atf3','Stat2','Irf7','Stat1','Irf5','Jund','Junb','Spi1','Irf9','Runx3','Elf1','Ikzf3','Elk3','Rara','Tcf7l2','Bach1','Nfe2l2','Nfil3') # ordered for hetmap

TF_IFN_list <- colnames(neutrophil@meta.data)[(endsWith(colnames(neutrophil@meta.data), '_IFN_100') | 
                                               endsWith(colnames(neutrophil@meta.data), '_IFN_Immature') | 
                                               endsWith(colnames(neutrophil@meta.data), '_IFN_Mature')) &
                                               colnames(neutrophil@meta.data)!='AUCell_IFN_100'] # also exclude 'IFN score' we used in Fig3
TF_IFN_list2 <- unique(gsub('_IFN_100|_IFN_Immature|_IFN_Mature', '', TF_IFN_list)) # 44
my_clusters <- sort(unique(neutrophil@meta.data$cluster_level2))
n_clusters <- length(my_clusters)
n_TF <- length(TF_IFN_list2)

All_IFNScore2_IFN100_mat <- matrix(0, nrow = n_TF, ncol = n_clusters)
rownames(All_IFNScore2_IFN100_mat) <- TF_IFN_list2
colnames(All_IFNScore2_IFN100_mat) <- my_clusters
All_IFNScore2_IFNImmature_mat <- All_IFNScore2_IFN100_mat
All_IFNScore2_IFNMature_mat <- All_IFNScore2_IFN100_mat

# median
All_IFNScore2 <- neutrophil@meta.data %>% select(cluster_level2, TF_IFN_list) %>% pivot_longer(cols = TF_IFN_list, names_to = 'TF', values_to = 'IFN_score')

All_IFNScore2_IFN100_median <- All_IFNScore2 %>% filter(endsWith(TF, 'IFN_100')) %>% group_by(TF, cluster_level2) %>% summarise(Median = median(IFN_score), Avg = mean(IFN_score))
All_IFNScore2_IFNImmature_median <- All_IFNScore2 %>% filter(endsWith(TF, 'IFN_Immature')) %>% group_by(TF, cluster_level2) %>% summarise(Median = median(IFN_score), Avg = mean(IFN_score))
All_IFNScore2_IFNMature_median <- All_IFNScore2  %>% filter(endsWith(TF, 'IFN_Mature')) %>% group_by(TF, cluster_level2) %>% summarise(Median = median(IFN_score), Avg = mean(IFN_score))

All_IFNScore2_IFN100_median$TF <- gsub('_IFN_100', '', All_IFNScore2_IFN100_median$TF)
All_IFNScore2_IFNImmature_median$TF <- gsub('_IFN_Immature', '', All_IFNScore2_IFNImmature_median$TF)
All_IFNScore2_IFNMature_median$TF <- gsub('_IFN_Mature', '', All_IFNScore2_IFNMature_median$TF)


# update mat with median
for(i in 1:nrow(All_IFNScore2_IFN100_median)){
   x <- All_IFNScore2_IFN100_median[i,]
   All_IFNScore2_IFN100_mat[x$TF,x$cluster_level2] <- x$Median
}
for(i in 1:nrow(All_IFNScore2_IFNImmature_median)){
   x <- All_IFNScore2_IFNImmature_median[i,]
   All_IFNScore2_IFNImmature_mat[x$TF,x$cluster_level2] <- x$Median
}
for(i in 1:nrow(All_IFNScore2_IFNMature_median)){
   x <- All_IFNScore2_IFNMature_median[i,]
   All_IFNScore2_IFNMature_mat[x$TF,x$cluster_level2] <- x$Median
}

colnames(All_IFNScore2_IFN100_mat) <- paste0('ISG_All_', colnames(All_IFNScore2_IFN100_mat))
colnames(All_IFNScore2_IFNImmature_mat) <- paste0('ISG_Imm_', colnames(All_IFNScore2_IFNImmature_mat))
colnames(All_IFNScore2_IFNMature_mat) <- paste0('ISG_Mat_', colnames(All_IFNScore2_IFNMature_mat))

## combine
All_IFN_mat <- cbind(All_IFNScore2_IFN100_mat, All_IFNScore2_IFNImmature_mat, All_IFNScore2_IFNMature_mat)
All_IFN_mat <- All_IFN_mat[rowSums(All_IFN_mat)>0,]

# plot
p <- pheatmap(All_IFN_mat, scale = 'row', cluster_rows = TRUE, cluster_cols = FALSE, show_rownames = TRUE, col =  colorRampPalette(colors = c("navy","white","firebrick3"))(100))
