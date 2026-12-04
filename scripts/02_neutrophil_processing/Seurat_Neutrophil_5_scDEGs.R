## Neutrophil scDEG

library(Seurat)
library(tidyverse)
library(rtracklayer)

####################################################################################### scDEGs were identified from mild and severe (Severe VS. Mild) disease stages with Seurat
cells_mild <- row.names(neutrophil@meta.data %>% filter(stages=='mild')) # 3241
cells_severe <- row.names(neutrophil@meta.data %>% filter(stages=='severe')) # 17598

scDEG <- FindMarkers(neutrophil, ident.1 = cells_severe, ident.2 = cells_mild) # 6324, severe versus mild, same as scDEGs identified from neutrophil
scDEG_upregulate <- scDEG %>% filter(p_val_adj < 0.05, avg_log2FC > 0.25) %>% arrange(p_val, desc(avg_log2FC)) # 213, 12 samples
scDEG_downregulate <- scDEG %>% filter(p_val_adj < 0.05, avg_log2FC <(-0.25)) %>% arrange(p_val, avg_log2FC) # 2636, 12 samples

ISG <- read.table('Genelist/Genelist_IFN100.txt')$V1
cytokine <- read.table('Genelist/Genelist_Cytokines.txt')$V1

intersect(rownames(scDEG_upregulate), ISG)
intersect(rownames(scDEG_downregulate), ISG)
intersect(rownames(scDEG_upregulate), cytokine)
intersect(rownames(scDEG_downregulate), cytokine)

# ####################################################################################### scDEGs in PCGs
## extract pcg from mm10 gtf file
gtf_file <- 'Reference/mouse/mm10/refdata-gex-mm10-2020-A/genes/genes.gtf'
gtf <- import(gtf_file)
pcg <- gtf[gtf$type == "gene" & gtf$gene_type == "protein_coding"] # protein coding genes: 21700
pcg_symbol <- pcg %>% data.frame() %>% select(gene_id, gene_name)

## scDEGs in PCGs
scDGE_PCG_ind <- rownames(scDEG) %in% pcg_symbol$gene_name
scDEG_PCG <- scDEG[scDGE_PCG_ind,] # subset rows for pcgs, 6007
scDEG_PCG_upregulate <- scDEG_PCG %>% filter(p_val_adj < 0.05, avg_log2FC > 0.25) # 203
scDEG_PCG_downregulate <- scDEG_PCG %>% filter(p_val_adj < 0.05, avg_log2FC <(-0.25)) # 2581