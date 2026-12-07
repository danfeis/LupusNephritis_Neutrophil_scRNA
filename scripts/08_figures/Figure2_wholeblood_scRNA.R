## figure2: whole blood scRNA and bulkRNA

library(Seurat)
library(ggplot2)
library(tidyverse)
library(pheatmap)
library(viridis)
library(ggpubr)
library(ggrepel)
library(cowplot)

my_color <- c('#9e0142','#e6f598', '#f46d43','#fdae61', '#fee08b', '#ffffbf','#d53e4f','#abdda4','#66c2a5','#3288bd','#5e4fa2')
my_color_disease <- c('#eed2cc','#e8998d','#6c9a8b')

######################################################### 1. scDEGs heatmap
scDEG_PCG <- read.csv('Genelist/Genelist_Immune_scDEGs_PCG.csv', row.names=1)
scDEG_PCG_upregulate <- scDEG_PCG %>% filter(p_val_adj < 0.05, avg_log2FC > 0.25) %>% arrange(p_val, desc(avg_log2FC)) # 932
scDEG_PCG_downregulate <- scDEG_PCG %>% filter(p_val_adj < 0.05, avg_log2FC <(-0.25)) %>% arrange(p_val, desc(avg_log2FC))  # 498
top20_up <- rownames(scDEG_PCG_upregulate)[1:20] # top 20 upregulated scDEGs
top20_down <- rownames(scDEG_PCG_downregulate)[1:20]
top20_all <- c(top20_up, top20_down)

scDEG_list_ave <-  AverageExpression(wholeblood_combined, features = top20_all, group.by = 'label_level2')$RNA
p1 <- pheatmap(scDEG_list_ave, scale='row', fontsize_row = 8, cluster_cols=F, col = colorRampPalette(c("navy", "white", "firebrick3"))(30), treeheight_row = 6)

ggsave('Figures/Figure2A_Immune_scDEG_Heatmap2.pdf', p1, width = 5, height = 10)


######################################################### 2. GOBP3
GO_scDEG_up <- read.csv('Genelist/GOBP3_Immune_scDEGs_UP.csv') # 233
GO_scDEG_down <- read.csv('Genelist/GOBP3_Immune_scDEGs_DOWN.csv') # 149

GO_scDEG_up_pos <- GO_scDEG_up %>% filter(FDR<0.05) # 168
GO_scDEG_down_pos <- GO_scDEG_down %>% filter(FDR<0.05) # 99

## select pathways, up
selected_terms_up <- c(
  'regulation of immune system process',
  'regulation of response to stimulus',
  "innate immune response",
  "chemotaxis",
  "response to lipid"
)

selected_terms_down <- c(
  'lymphocyte activation',
  'cell cycle process',
  'adaptive immune response',
  'programmed cell death',
  'apoptotic signaling pathway'
)

GO_scDEG_up_plot <- GO_scDEG_up_pos %>% filter(Term %in% selected_terms_up) %>% arrange(P.Value)
GO_scDEG_down_plot <- GO_scDEG_down_pos %>% filter(Term %in% selected_terms_down) %>% arrange(P.Value)

p2_1 <- ggplot(GO_scDEG_up_plot, aes(x = reorder(Term, desc(P.Value)), y = -log10(P.Value))) +
  geom_bar(stat = "identity", fill = '#E98E87') +
  coord_flip() +
  theme_classic() +
  labs(x = "GO Terms", y = "-log10(P-value)", title = "Top Biological Processes in upregulated scDEGs") +
  theme(axis.text.y = element_text(size = 10))


p2_2 <- ggplot(GO_scDEG_down_plot, aes(x = reorder(Term, desc(P.Value)), y = -log10(P.Value))) +
  geom_bar(stat = "identity",fill = '#9EBAD8') +
  coord_flip() +
  theme_classic() +
  labs(x = "GO Terms", y = "-log10(P-value)", title = "Top Biological Processes in downregulated scDEGs") +
  theme(axis.text.y = element_text(size = 10))

ggsave('Figures/Figure2B_Immune_GO.pdf', plot_grid(p2_1, p2_2, ncol = 1), width = 10, height = 8)

######################################################### 3. bulk DEGs Volcano Plot
## RNAseq DEG
bulkDEG <- read.csv('Genelist/Genelist_SLE_bulkDEG.csv', row.names = 1)
bulkDEG$gene_name <- str_to_title(bulkDEG$gene_name)
bulkDEG_upregulate <- bulkDEG %>% arrange(desc(logFC)) %>% filter(logFC > 1, FDR < 0.05) # 784
bulkDEG_downregulate <- bulkDEG %>% arrange(logFC) %>% filter(logFC < -1, FDR < 0.05) # 81

## shared genes in bulkDEG and scDEG
shared_up <- intersect(rownames(scDEG_PCG_upregulate), bulkDEG_upregulate$gene_name) # 77
shared_down <- intersect(rownames(scDEG_PCG_downregulate), bulkDEG_downregulate$gene_name) # 1

## add annotations to bulkDEG, with IFN, granules and chemokines
IFN <- read.table('Genelist/Genelist_IFN100.txt')$V1
granules <- read.table('Genelist/Genelist_Granule.txt')$V1
cytokine <- read.table('Genelist/Genelist_Cytokines.txt')$V1
bulkDEG_upregulate$type = NA
bulkDEG_upregulate$type[bulkDEG_upregulate$gene_name %in% IFN] <- 'IFN Signatures'
bulkDEG_upregulate$type[bulkDEG_upregulate$gene_name %in% c(granules,'S100a8','S100a9')] <- 'Neutrophil Signatures' # 'S100a8','Camp','Lcn2','Ltf','Mmp8'
bulkDEG_upregulate$type[bulkDEG_upregulate$gene_name %in% c(cytokine,'Il1r2','Il1rn','Il18rap','Cxcl10','Ccr1')] <- 'Chemokines and Inflammatory Factors'

## subset dataframe with shared upregulated gene 
bulkDEG_upregulate_shared <- bulkDEG_upregulate[bulkDEG_upregulate$gene_name %in% shared_up,] # subset shared genes, 71
bulkDEG_upregulate_shared <- bulkDEG_upregulate_shared[!is.na(bulkDEG_upregulate_shared$type),] # filter with annotations of IFN, neutrophil and cytokines, 34

p3 <- ggplot() +
    geom_point(data=bulkDEG, aes(x = logFC, y = -log10(PValue)), color = 'grey') +
    geom_point(data=bulkDEG_upregulate, aes(x = logFC, y = -log10(PValue)), color = '#efa9a9') +
    geom_point(data=bulkDEG_downregulate, aes(x = logFC, y = -log10(PValue)), color = '#8989ff') +
    geom_point(data=bulkDEG_upregulate_shared, aes(x = logFC, y = -log10(PValue)), color = 'firebrick3', size = 3) +
    geom_hline(yintercept = -log10(0.05), linetype="dashed", color = "black", size=0.8) +
    geom_vline(xintercept = 1, linetype="dashed", color = "black", size=0.8) +
    geom_vline(xintercept = -1, linetype="dashed", color = "black", size=0.8) +
    geom_label_repel(data=bulkDEG_upregulate_shared, aes(x = logFC, y = -log10(PValue), label = gene_name, color = type), size = 10, max.overlaps = 50) +
    scale_colour_manual(values = c('#FFAD60','#982B1C','#003092')) +
    theme_classic() +
    theme(legend.position = "bottom")

ggsave('Figures/Figure2C_SLE_bulkRNASeq_sharedDEG.pdf', p3, width = 15, height = 10)



######################################################### 4. UMAP, AUCscore of IFN and cytokine
wholeblood_combined@meta.data$UMAP1 <- wholeblood_combined@reductions$umap@cell.embeddings[,1]
wholeblood_combined@meta.data$UMAP2 <- wholeblood_combined@reductions$umap@cell.embeddings[,2]

p3_1 <- ggplot(wholeblood_combined@meta.data, aes(x = UMAP1, y = UMAP2, color = AUCell_IFN_100)) + 
            geom_point(size = 1) +
            scale_colour_viridis_c(option = "magma") +
            theme_classic() +
            theme(axis.line=element_blank(),
                    axis.ticks=element_blank(),
                    axis.text.x=element_blank(),
                    axis.text.y=element_blank()) +
            xlab(NULL) +
            ylab(NULL)

p3_2 <- ggplot(wholeblood_combined@meta.data, aes(x = UMAP1, y = UMAP2, color = AUCell_Cytokine)) + 
            geom_point(size = 1) +
            scale_colour_viridis_c(option = "magma") +
            theme_classic() +
            theme(axis.line=element_blank(),
                    axis.ticks=element_blank(),
                    axis.text.x=element_blank(),
                    axis.text.y=element_blank()) +
            xlab(NULL) +
            ylab(NULL)

ggsave('Figures/Figure2D_Immune_AUCScore_UMAP_IFN.pdf', p3_1, width = 10, height = 10)
ggsave('Figures/Figure2D_Immune_AUCScore_UMAP_Cytokine.pdf', p3_2, width = 10, height = 10)



######################################################### 5. Boxplot, AUCscore of IFN and cytokine across cell types
p4_1 <- ggplot(wholeblood_combined@meta.data, aes(x = label_level2, y = AUCell_IFN_100, fill = label_level2)) +
            geom_boxplot(outlier.size = 0, width = 0.5) +
            scale_fill_manual(values = rev(my_color)) +
            labs(x = NULL, y = 'IFN score') +
            theme_classic() +
            theme(text = element_text(size = 15), 
                    legend.position = "none")

p4_2 <- ggplot(wholeblood_combined@meta.data, aes(x = label_level2, y = AUCell_Cytokine, fill = label_level2)) +
            geom_boxplot(outlier.size = 0, width = 0.5) +
            scale_fill_manual(values = rev(my_color)) +
            labs(x = NULL, y = 'Cytokine score') +
            theme_classic() +
            theme(text = element_text(size = 15), 
                    legend.position = "none")

ggsave('Figures/Figure2E_Immune_AUCScore_VlnPlot_IFN.pdf', p4_1, width = 10, height = 6)
ggsave('Figures/Figure2E_Immune_AUCScore_VlnPlot_Cytokine.pdf', p4_2, width = 10, height = 6)


######################################################### 6. boxplot, AUCscore across disease stages, All cell types, Neutrophil, and Monocytes, wilcox test
my_comparisons <- list( c("mild", "moderate"), c("mild", "severe"), c("moderate", "severe"))
p5_1 <- ggplot(wholeblood_combined@meta.data, aes(x = stages, y = AUCell_IFN_100,  color= stages)) +
  geom_boxplot(lwd=2, outlier.size = 0) +
  scale_color_manual(values = my_color_disease) +
  stat_compare_means(comparisons = my_comparisons, method = "wilcox.test", label="p.signif", p.adjust.method = "bonferroni") +
  theme_classic() +
  theme(text = element_text(size = 15),
        axis.text.x = element_blank(),
        legend.position = "none")

p5_2 <- ggplot(wholeblood_combined@meta.data %>% filter(label=='Neutrophil'), aes(x = stages, y = AUCell_IFN_100, color = stages)) +
  geom_boxplot(lwd=2, outlier.size = 0) +
  scale_color_manual(values = my_color_disease) +
  stat_compare_means(comparisons = my_comparisons, method = "wilcox.test", label="p.signif", p.adjust.method = "bonferroni") +
  theme_classic() +
  theme(text = element_text(size = 15),
        axis.text.x = element_blank(),
        legend.position = "none")

p5_3 <- ggplot(wholeblood_combined@meta.data %>% filter(label=='Monocyte'), aes(x = stages, y = AUCell_IFN_100, color = stages)) +
  geom_boxplot(lwd=2, outlier.size = 0) +
  scale_color_manual(values = my_color_disease) +
  stat_compare_means(comparisons = my_comparisons, method = "wilcox.test", label="p.signif", p.adjust.method = "bonferroni") +
  theme_classic() +
  theme(text = element_text(size = 15),
        axis.text.x = element_blank(),
        legend.position = "none")

plot_grid(p5_1, p5_2, p5_3, ncol = 3)

ggsave('Figures/Figure2F_Immune_ISGScore_DiseaseStages_AllCelltype.pdf', p5_1, width = 4, height = 5)
ggsave('Figures/Figure2F_Immune_ISGScore_DiseaseStages_Neutrophil.pdf', p5_2, width = 4, height = 5)
ggsave('Figures/Figure2F_Immune_ISGScore_DiseaseStages_Monocytes.pdf', p5_3, width = 4, height = 5)


p5_4 <- ggplot(wholeblood_combined@meta.data, aes(x = stages, y = AUCell_Cytokine, color = stages)) +
  geom_boxplot(lwd=2, outlier.size = 0) +
  scale_color_manual(values = my_color_disease) +
  stat_compare_means(comparisons = my_comparisons, method = "wilcox.test", label="p.signif", p.adjust.method = "bonferroni") +
  theme_classic() +
  theme(text = element_text(size = 15),
        axis.text.x = element_blank(),
        legend.position = "none")

p5_5 <- ggplot(wholeblood_combined@meta.data %>% filter(label=='Neutrophil'), aes(x = stages, y = AUCell_Cytokine, color = stages)) +
  geom_boxplot(lwd=2, outlier.size = 0) +
  scale_color_manual(values = my_color_disease) +
  stat_compare_means(comparisons = my_comparisons, method = "wilcox.test", label="p.signif", p.adjust.method = "bonferroni") +
  theme_classic() +
  theme(text = element_text(size = 15),
        axis.text.x = element_blank(),
        legend.position = "none")

p5_6 <- ggplot(wholeblood_combined@meta.data %>% filter(label=='Monocyte'), aes(x = stages, y = AUCell_Cytokine, color = stages)) +
  geom_boxplot(lwd=2, outlier.size = 0) +
  scale_color_manual(values = my_color_disease) +
  stat_compare_means(comparisons = my_comparisons, method = "wilcox.test", label="p.signif", p.adjust.method = "bonferroni") +
  theme_classic() +
  theme(text = element_text(size = 15),
        axis.text.x = element_blank(),
        legend.position = "none")

plot_grid(p5_4, p5_5, p5_6, ncol = 3)


ggsave('Figures/Figure2F_Immune_CytokineScore_DiseaseStages_AllCelltype.pdf', p5_4, width = 4, height = 5)
ggsave('Figures/Figure2F_Immune_CytokineScore_DiseaseStages_Neutrophil.pdf', p5_5, width = 4, height = 5)
ggsave('Figures/Figure2F_Immune_CytokineScore_DiseaseStages_Monocytes.pdf', p5_6, width = 4, height = 5)


######################################################### 7. Heatmap, ISG
## subset mild and severe
obj_subset <- subset(wholeblood_combined, subset = stages %in% c('mild','severe'))
IFN <- read.table('Genelist/Genelist_IFN100.txt')$V1
avg_expr <- AverageExpression(obj_subset, features = IFN, group.by = 'label_level2.stages')$RNA

p6 <- pheatmap(avg_expr, scale = 'row', cluster_rows = TRUE, cluster_cols = FALSE, cutree_rows = 9, col = colorRampPalette(c("navy", "white", "firebrick3"))(30), treeheight_row = 0) # change trees from 7 to 9
ggsave('Figures/Figure2G_Immune_Heatmap_ISG.pdf', p6, width = 5, height = 10)


######################################################### 8. Heatmap, cytokine
cytokine <- read.table('Genelist/Genelist_Cytokines.txt')$V1
avg_expr <- AverageExpression(obj_subset, features = cytokine, group.by = 'label_level2.stages')$RNA
avg_expr <- avg_expr[apply(avg_expr,1,function(x) sd(x)>0),]

p7 <- pheatmap(avg_expr, scale = 'row', cluster_rows = TRUE, cluster_cols = FALSE, cutree_rows = 7, col = colorRampPalette(c("navy", "white", "firebrick3"))(30), treeheight_row = 0)

ggsave('Figures/Figure2H_Immune_Heatmap_Cytokine.pdf', p7, width = 5, height = 10)



######################################################### 9. 2I Featureplot, top ISGs
## scDEG and bulkDEG
scDEGs_wholeblood <- read.csv('Genelist/Genelist_Immune_scDEGs_PCG.csv', row.names=1)
bulkDEGs_SLE <- read.csv('Genelist/Genelist_SLE_bulkDEG.csv')
bulkDEGs_SLE$gene_name <- str_to_title(bulkDEGs_SLE$gene_name) # str to title for matching
bulkDEGs_up_genelist <- bulkDEGs_SLE$gene_name
## shared upregulated DEGs
scDEGs_up <- scDEGs_wholeblood %>% filter(p_val_adj < 0.05, avg_log2FC > 0.25)
bulkDEGs_up <- bulkDEGs_SLE %>% filter(FDR < 0.05, logFC > 1)
scDEGs_up_genelist <- rownames(scDEGs_up)
shared_up <- intersect(scDEGs_up_genelist,bulkDEGs_up_genelist)
## shared ISGs
ISG <- read.table('Genelist/Genelist_IFN100.txt')$V1
shared_ISG <- intersect(shared_up, ISG)
## top 10 ISGs
shared_ISG_df <- bulkDEGs_up %>% filter(gene_name %in% shared_ISG) %>% arrange(desc(logFC))
# shared_ISG_df <-scDEGs_up[shared_ISG,] %>% arrange(p_val)
ISG_top20 <- rownames(shared_ISG_df)[1:20]
p_list <- lapply(ISG_top20, function(isg){
  p <- FeaturePlot(wholeblood_combined, isg, pt.size=1.0, raster = TRUE) + theme_void() + theme(plot.title = element_text(size = 25, face = "bold", hjust = 0.5))
})

p8 <- plot_grid(plotlist = p_list, ncol = 5)

ggsave('Figures/Figure2I_Immune_Top10_ISGs.pdf', p8, width = 20, height = 16)



######################################################### 10. 2J Pseudobulk, BoxPlot, top ISGs
genes_select <- c("Isg15", "Stat1", "Ly6e")

meta <- cbind(
  wholeblood_combined@meta.data,
  t(as.matrix(wholeblood_combined@assays$RNA@data[genes_select, ]))
)

gene_neutrophil_sample <- meta %>%
  filter(label_level2=='Neutrophil') %>%
  group_by(orig.ident, stages) %>%
  summarise(
    across(all_of(genes_select), mean),
    .groups = "drop"
  ) %>%
  pivot_longer(cols = genes_select, names_to = 'ISG', values_to = 'Expr')

gene_monocyte_sample <- meta %>%
  filter(label_level2=='Monocyte') %>%
  group_by(orig.ident, stages) %>%
  summarise(
    across(all_of(genes_select), mean),
    .groups = "drop"
  ) %>%
  pivot_longer(cols = genes_select, names_to = 'ISG', values_to = 'Expr')

comparisons <- list(c('moderate','mild'),c('severe','moderate'),c('severe','mild'))
p9_3 <- ggplot(gene_neutrophil_sample, aes(x = stages, y = Expr, fill = stages)) +
  geom_boxplot() + 
  scale_fill_manual(values = my_color_disease) +
  stat_compare_means(comparisons = comparisons, 
                     method = "wilcox.test", 
                     label = "p.signif") +
  theme_classic() +
  ggtitle('Neutrophil') +
  facet_wrap(~ISG, ncol=8, scale = "free_y") +
  theme(axis.text.x = element_text(angle = 90, vjust = 1, hjust = 1))


p9_4 <- ggplot(gene_monocyte_sample, aes(x = stages, y = Expr, fill = stages)) +
  geom_boxplot() + 
  scale_fill_manual(values = my_color_disease) +
  stat_compare_means(comparisons = comparisons, 
                     method = "wilcox.test", 
                     label = "p.signif") +
  theme_classic() +
  ggtitle('Monocyte') +
  facet_wrap(~ISG, ncol=8, scale = "free_y") +
  theme(axis.text.x = element_text(angle = 90, vjust = 1, hjust = 1))

ggsave('Figures/Figure2J_Immune_Pseudobulk_Top10_ISGs_Neutrophil.pdf', p9_3, width = 15, height = 10)
ggsave('Figures/Figure2J_Immune_Pseudobulk_Top10_ISGs_Monocyte.pdf', p9_4, width = 15, height = 10)
