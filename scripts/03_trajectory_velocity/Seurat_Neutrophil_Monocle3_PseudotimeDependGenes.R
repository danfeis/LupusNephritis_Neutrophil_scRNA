## psuedotime dependent genes with Monocle3 diff expression analysis

# conda activate R_v3

library(monocle3)
library(ggplot2)

## 1. pseudotime-dependent genes
# morans_I	Moran's I statistic (how correlated gene expression is along pseudotime)
# morans_test_statistic	Test statistic for evaluating significance
# p_value	p-value for significance of Moran's I
ciliated_cds_pr_test_res_genes <- graph_test(neutrophil.cds, neighbor_graph="principal_graph", cores=16)
ciliated_cds_pr_test_res_genes_pos <- ciliated_cds_pr_test_res_genes %>% filter(q_value<0.05, morans_I > 0.1) %>% arrange(desc(morans_I)) # 18805-->457

## 2. pseudotime-dependent scDEGs in Neu
Neu_scDEGs_all <- read.table('Genelist/Genelist_Neutrophil_scDEGs_PCG.txt')
Neu_scDEGs_sig <- Neu_scDEGs_all %>% filter(p_val_adj < 0.05, abs(avg_log2FC) > 0.25) %>% mutate(Regulate = ifelse(avg_log2FC < (-0.25), 'Down', 'Up')) # 354
common_genes <- intersect(rownames(ciliated_cds_pr_test_res_genes_pos), rownames(Neu_scDEGs_sig))
Neu_scDEGs_sig_pseudotimedependent <- ciliated_cds_pr_test_res_genes_pos[common_genes,,drop = FALSE]# 354-->69

## 3. pseudotime-dependent ISGs in Neu
ISG <- read.table('Genelist/Genelist_IFN100.txt')$V1
common_genes <- intersect(rownames(ciliated_cds_pr_test_res_genes_pos), ISG)
ISG_pseudotimedependent <- ciliated_cds_pr_test_res_genes_pos[common_genes,,drop = FALSE]# 354-->24
