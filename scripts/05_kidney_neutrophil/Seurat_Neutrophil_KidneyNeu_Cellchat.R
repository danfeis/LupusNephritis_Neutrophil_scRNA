## cellchat analysis for neutrophil subcluster (in particular C9/C10) with other kidney function cells

library(Seurat)
library(pheatmap)
library(network)
library(ggplot2)
library(ggrepel)
library(tidyverse)
library(CellChat)
library(future)
library(reshape2)
library(cowplot)
library(stringr)

## database
CellChatDB <- CellChatDB.mouse
future::plan(multisession, workers = 16)
options(future.globals.maxSize = 5000 * 1024^2)

################################################################## 1. cellchat
## kidney and kidney neutrophil
kidney <- kidney_combined
kidney_neutrophil <- kidney_neutrophil
barcodes <- colnames(kidney_neutrophil)
new_barcodes <- sub("_[^_]+$", "", barcodes)
kidney_neutrophil <- RenameCells(kidney_neutrophil, new.names = new_barcodes)

## check barcodes
kidney_barcodes <- colnames(kidney)
common_cells <- intersect(new_barcodes, kidney_barcodes)
message("Matched cell counts: ", length(common_cells))

## add Neu annotation
kidney$NeuCellType <- as.character(kidney$label)
cells <- rownames(kidney_neutrophil@meta.data)
kidney@meta.data[cells, 'NeuCellType'] <- paste0('Neu_', kidney_neutrophil$predicted.celltype)
unique(kidney$NeuCellType)

## levels
old_levels <- levels(kidney$label)
neu_subsets <- c("Neu_C1", "Neu_C2", "Neu_C3", "Neu_C4", "Neu_C5", 
                 "Neu_C7", "Neu_C8", "Neu_C9", "Neu_C10", "Neu_C11", "Neu_C13")
neu_index <- which(old_levels == "Neu")
new_levels <- c(old_levels[1:(neu_index-1)], 
                neu_subsets, 
                old_levels[(neu_index+1):length(old_levels)])
kidney$NeuCellType <- factor(kidney$NeuCellType, levels = new_levels)
Idents(kidney) <- "NeuCellType"
levels(kidney$NeuCellType)


## cellchat
expr <- kidney@assays$RNA@data
meta <- kidney@meta.data
cellchat_kidney <- createCellChat(object = expr, meta = meta, group.by = "NeuCellType")
cellchat_kidney@DB <- CellChatDB
cellchat_kidney <- subsetData(cellchat_kidney)
cellchat_kidney <- identifyOverExpressedGenes(cellchat_kidney)
cellchat_kidney <- identifyOverExpressedInteractions(cellchat_kidney)
cellchat_kidney <- computeCommunProb(cellchat_kidney)
cellchat_kidney <- filterCommunication(cellchat_kidney, min.cells = 10)
cellchat_kidney <- computeCommunProbPathway(cellchat_kidney) # signaling pathway
cellchat_kidney <- aggregateNet(cellchat_kidney)

################################################################## 2. C9/C10
## C9 pathways
prob.array <- cellchat_kidney@netP$prob

c9_out <- apply(prob.array["Neu_C9", , , drop = FALSE], 3, sum, na.rm = TRUE)
c9_in  <- apply(prob.array[, "Neu_C9", , drop = FALSE], 3, sum, na.rm = TRUE)

c9_pathways <- names(which((c9_out + c9_in) > 0))
c9_pathways

## C10 pathways
c10_out <- apply(prob.array["Neu_C10", , , drop = FALSE], 3, sum, na.rm = TRUE)
c10_in  <- apply(prob.array[, "Neu_C10", , drop = FALSE], 3, sum, na.rm = TRUE)

c10_pathways <- names(which((c10_out + c10_in) > 0))
c10_pathways


