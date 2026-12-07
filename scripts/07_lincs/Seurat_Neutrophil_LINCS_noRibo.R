## Drugability analysis with LINCS database
## we use up- and down-regulated scDEGs for LINCS analysis
## we do not integrate up- and down- genes as we wang to know how these gene expression reverted by these drugs
## Neutrophil scDEGs cutoff (padj 0.05, logFC 0.25)

library(fgsea)
library(cmapR)
library(doParallel)
library(foreach)
library(tidyverse)
library(dplyr)
library(stringr)

## LINCS
PRL_gmt <- parse_gmt('LINCS_PRL_top250.gmt')

## drug annotation
pert_anno_phase1 <- read.csv(gzfile('LINCS/LINCS_Phase1/GSE92742_Broad_LINCS_pert_info.txt.gz'), sep = '\t')
pert_anno_phase2 <- read.csv(gzfile('LINCS/LINCS_Phase2/GSE70138_Broad_LINCS_pert_info_2017-03-06.txt.gz'), sep = '\t')
rownames(pert_anno_phase1) <- pert_anno_phase1$pert_id
rownames(pert_anno_phase2) <- pert_anno_phase2$pert_id

############################################################# 1. LINCS on neutrophil scDEGs, all (noRibo, minSize = 5)
## neutrophil scDEGs
neu_scDEGs <- read.csv('Genelist/Genelist_Neutrophil_scDEGs_PCG.csv', row.names = 1)
neu_scDGEs_up <- neu_scDEGs %>% filter(p_val_adj < 0.05, avg_log2FC > 0.25) # 203
neu_scDEGs_down <- neu_scDEGs %>% filter(p_val_adj < 0.05, avg_log2FC < (-0.25)) # 2581

## remove ribo/mt genes
neu_scDEGs_up_noRibo <- neu_scDGEs_up[
  !grepl("^(Rpl|Rps|Mrpl|Mrps)", rownames(neu_scDGEs_up)),
]
neu_scDEGs_down_noRibo <- neu_scDEGs_down[
  !grepl("^(Rpl|Rps|Mrpl|Mrps)", rownames(neu_scDEGs_down)),
]

## logFC as stat in fgsea and in decreasing order
neu_scDEGs_up_df <- neu_scDEGs_up_noRibo %>% arrange(desc(avg_log2FC)) # 203-->184 (no ribo)
neu_scDEGs_down_df <- neu_scDEGs_down_noRibo %>% arrange(avg_log2FC) # 2581-->2549 (no ribo)

## scDEG genelists
genelist_scDEG_up <- neu_scDEGs_up_df$avg_log2FC
names(genelist_scDEG_up) <- rownames(neu_scDEGs_up_df)
genelist_scDEG_down <- neu_scDEGs_down_df$avg_log2FC
names(genelist_scDEG_down) <- rownames(neu_scDEGs_down_df)

## gsea
cl_cores <- 32
cl <- makeCluster(cl_cores)
registerDoParallel(cl)
scDEG_fgseaRes_up <- foreach(prl=PRL_gmt, .packages = 'fgsea', .combine = 'rbind', .export = 'genelist_scDEG_up') %dopar% {
    prl_gsea <- fgsea(pathways = prl, 
                      stats    = genelist_scDEG_up,
                      minSize  = 5,
                      maxSize  = 500)
    prl_gsea$pathway <- prl$head
    return(prl_gsea)
}
scDEG_fgseaRes_down <- foreach(prl=PRL_gmt, .packages = 'fgsea', .combine = 'rbind', .export = 'genelist_scDEG_down') %dopar% {
    prl_gsea <- fgsea(pathways = prl, 
                      stats    = genelist_scDEG_down,
                      minSize  = 5,
                      maxSize  = 500)
    prl_gsea$pathway <- prl$head
    return(prl_gsea)
}
stopCluster(cl) 

scDEG_fgseaRes_up$leadingEdge <- sapply(scDEG_fgseaRes_up$leadingEdge, paste, collapse = ", ") # 36471
scDEG_fgseaRes_down$leadingEdge <- sapply(scDEG_fgseaRes_down$leadingEdge, paste, collapse = ", ") # 52381

## siginificant
scDEG_fgseaRes_up_sig <- scDEG_fgseaRes_up %>% filter(padj<0.05) %>% arrange(desc(NES)) # 1825
scDEG_fgseaRes_down_sig <- scDEG_fgseaRes_down %>% filter(padj<0.05) %>% arrange(desc(NES)) # 2101

## pert annotation
fgseaRes_up_sig_anno <- lapply(scDEG_fgseaRes_up_sig$pathway, function(pert){
    if(pert %in% pert_anno_phase1$pert_id){
        pert_anno <- pert_anno_phase1 %>% filter(pert_id==pert) %>% select(pert_iname, pert_type, pubchem_cid)
    } else if(pert %in% pert_anno_phase2$pert_id){
        pert_anno <- pert_anno_phase2 %>% filter(pert_id==pert) %>% select(pert_iname, pert_type)
        pert_anno$pubchem_cid <- NA
    } else{
        pert_anno <- data.frame(pert_iname = NA, pert_type = NA, pubchem_cid = NA)
    }
    
    return(pert_anno)
})
fgseaRes_down_sig_anno <- lapply(scDEG_fgseaRes_down_sig$pathway, function(pert){
    if(pert %in% pert_anno_phase1$pert_id){
        pert_anno <- pert_anno_phase1 %>% filter(pert_id==pert) %>% select(pert_iname, pert_type, pubchem_cid)
    } else if(pert %in% pert_anno_phase2$pert_id){
        pert_anno <- pert_anno_phase2 %>% filter(pert_id==pert) %>% select(pert_iname, pert_type)
        pert_anno$pubchem_cid <- NA
    } else{
        pert_anno <- data.frame(pert_iname = NA, pert_type = NA, pubchem_cid = NA)
    }

    return(pert_anno)
})

fgseaRes_up_sig_anno_df <- Reduce(rbind, fgseaRes_up_sig_anno)
fgseaRes_down_sig_anno_df <- Reduce(rbind, fgseaRes_down_sig_anno)

## bind to GSEA
fgseaRes_up_sig_anno_df <- cbind(data.frame(scDEG_fgseaRes_up_sig), fgseaRes_up_sig_anno_df) # 1832
fgseaRes_down_sig_anno_df <- cbind(data.frame(scDEG_fgseaRes_down_sig), fgseaRes_down_sig_anno_df) # 2077
