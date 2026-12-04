## Highly expressed genes in neutrophil maturation groups

library(Seurat)
library(tidyverse)
library(rtracklayer)

maturation_groups <- levels(neutrophil$maturation_group)
Idents(neutrophil) <- 'maturation_group'

markers <- FindAllMarkers(neutrophil)
markers_pos <- markers %>% filter(p_val_adj < 0.05, avg_log2FC > 0.5) # 9606

####################################################################################### scDEGs in PCGs
## extract pcg from mm10 gtf file
gtf_file <- 'Reference/mouse/mm10/refdata-gex-mm10-2020-A/genes/genes.gtf'
gtf <- import(gtf_file)
pcg <- gtf[gtf$type == "gene" & gtf$gene_type == "protein_coding"] # protein coding genes: 21700
pcg_symbol <- pcg %>% data.frame() %>% select(gene_id, gene_name)

########################## logFC_cutoff=0.5
markers_pos_pcg_ind <- markers_pos$gene %in% pcg_symbol$gene_name
markers_pos_pcg <- markers_pos[markers_pos_pcg_ind,] # subset rows for pcgs, 9210 (7066 unique)

dim(markers_pos_pcg %>% filter(cluster=='Imm_G1')) # 2710
dim(markers_pos_pcg %>% filter(cluster=='Imm_G2')) # 5832
dim(markers_pos_pcg %>% filter(cluster=='Mat_G3')) # 204
dim(markers_pos_pcg %>% filter(cluster=='Mat_G4')) # 464
