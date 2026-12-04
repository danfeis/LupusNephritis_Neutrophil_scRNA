## SCENIC results for neutrophils

library(Seurat)
library(tidyverse)

############################################################ 1. TF and Target
## SCENIC TF and Target
TF_Target <- read_tsv('SCENIC_TFTarget_Select_All.tsv')

## Neutrophil
TF_Target_Neu <- TF_Target %>% filter(CellType=='Neutrophil') # 250 TFs and 7615 genes

############################################################ 2. Regulon
## Regulons
AUCRegulon_Neu <- read.csv('SCENIC_CellType/Result/Wholeblood_Neutrophil_SCENIC_AUCRegulons.csv') # 34162 * 250 TFs
rownames(AUCRegulon_Neu) <- AUCRegulon_Neu$x
AUCRegulon_Neu <- AUCRegulon_Neu[,-1]
colnames(AUCRegulon_Neu) <- gsub("\\.", "", colnames(AUCRegulon_Neu))
TF1 <- colnames(AUCRegulon_Neu)
colnames(AUCRegulon_Neu) <- paste0('AUC_', colnames(AUCRegulon_Neu))

## add to neutrophil seurat obj
neutrophil_SCENIC <- neutrophil
neutrophil_SCENIC@meta.data <- cbind(neutrophil_SCENIC@meta.data, AUCRegulon_Neu)

############################################################ 3. binary Regulon
## Regulons
AUCRegulon_Neu <- read.csv('SCENIC_CellType/Result/Wholeblood_Neutrophil_SCENIC_AUCRegulons_binary.csv') # 34162 * 250 TFs
rownames(AUCRegulon_Neu) <- AUCRegulon_Neu$x
AUCRegulon_Neu <- AUCRegulon_Neu[,-1]
colnames(AUCRegulon_Neu) <- gsub("\\.", "", colnames(AUCRegulon_Neu))
TF1 <- colnames(AUCRegulon_Neu)
colnames(AUCRegulon_Neu) <- paste0('AUC_', colnames(AUCRegulon_Neu))

## add to neutrophil seurat obj
neutrophil_SCENIC_binary <- neutrophil
neutrophil_SCENIC_binary@meta.data <- cbind(neutrophil_SCENIC_binary@meta.data, AUCRegulon_Neu)