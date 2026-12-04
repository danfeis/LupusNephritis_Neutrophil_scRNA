## Highly expressed genes in neutrophil P1 and P2

library(Seurat)
library(rtracklayer)

####################################################################################### scDEGs were identified from P1 and P2
cluster_P1 <- c('C1','C2','C3') # Partition 1
cluster_P2 <- setdiff(levels(neutrophil), cluster_P1) # Partition 2

neutrophil_P1 <- subset(neutrophil, idents = cluster_P1) # 713
neutrophil_P2 <- subset(neutrophil, idents = cluster_P2) # 33449

markers_P1P2 <- FindMarkers(neutrophil, ident.1 = cluster_P1, ident.2 = cluster_P2)
markers_P1P2_pos <- markers_P1P2 %>% filter(p_val_adj < 0.05, abs(avg_log2FC) > 0.25) %>% arrange(p_val, desc(avg_log2FC)) # 7292

markers_pos_P1 <- markers_P1P2_pos %>% filter(avg_log2FC > 0) # 7039
markers_pos_P2 <- markers_P1P2_pos %>% filter(avg_log2FC < 0) # 253

####################################################################################### scDEGs in PCGs
## extract pcg from mm10 gtf file
gtf_file <- 'Reference/mouse/mm10/refdata-gex-mm10-2020-A/genes/genes.gtf'
gtf <- import(gtf_file)
pcg <- gtf[gtf$type == "gene" & gtf$gene_type == "protein_coding"] # protein coding genes: 21700
pcg_symbol <- pcg %>% data.frame() %>% select(gene_id, gene_name)

## scDEGs in PCGs
markers_P1P2_pos_PCG_ind <- rownames(markers_P1P2_pos) %in% pcg_symbol$gene_name
markers_P1P2_pos_PCG <- markers_P1P2_pos[markers_P1P2_pos_PCG_ind,] # subset rows for pcgs, 7023
markers_pos_P1_PCG <- markers_P1P2_pos_PCG %>% filter(p_val_adj < 0.05, avg_log2FC > 0.25) # 6780
markers_pos_P2_PCG <- markers_P1P2_pos_PCG %>% filter(p_val_adj < 0.05, avg_log2FC <(-0.25)) # 243
