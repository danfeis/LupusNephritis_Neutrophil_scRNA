## add AUCell score for cytokines, ISG, granules

library(AUCell)

IFN_100_list <- read.table('Genelist/Genelist_IFN100.txt')$V1
Cytokine_list <- read.table('Genelist/Genelist_Cytokines.txt')$V1


genesets <- list(IFN_100 = IFN_100_list,
                 Cytokine = Cytokine_list)


exprMatrix_RNA <- wholeblood_combined@assays$RNA@data
RNA_cells_rankings <- AUCell_buildRankings(exprMatrix_RNA, plotStats=FALSE)
RNA_cells_AUC <- AUCell_calcAUC(genesets, RNA_cells_rankings)

if(identical(colnames(wholeblood_combined), colnames(getAUC(RNA_cells_AUC)))){
   AUC_assays <- t(getAUC(RNA_cells_AUC))
   colnames(AUC_assays) <- paste('AUCell', colnames(AUC_assays), sep = '_')
   wholeblood_combined@meta.data <- cbind(wholeblood_combined@meta.data, AUC_assays)}