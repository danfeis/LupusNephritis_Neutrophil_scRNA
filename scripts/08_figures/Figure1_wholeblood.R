## figure 1 for whole blood scRNA

library(Seurat)
library(ggplot2)
library(tidyverse)
library(pheatmap)

my_color <- c('#9e0142','#e6f598', '#f46d43','#fdae61', '#fee08b', '#ffffbf','#d53e4f','#abdda4','#66c2a5','#3288bd','#5e4fa2')

wholeblood_combined <- subset(wholeblood_combined, subset = label!='Unknown')
##--------------------------------------------------------------------------------------- 1D. UMAP
p1_1 <- DimPlot(wholeblood_combined, label = TRUE, label.size = 6, pt.size = 1) + 
            scale_color_manual(values = my_color) +
            theme(legend.position = "none")
p1_2 <- DimPlot(wholeblood_combined, label = FALSE, pt.size = 1) + 
            scale_color_manual(values = my_color) +
            theme(legend.position = "none")
p1_3 <- DimPlot(wholeblood_combined, label = FALSE, pt.size = 1.5, split.by = 'stages') + 
            scale_color_manual(values = rev(my_color)) +
            theme(legend.position = "none")

ggsave('Figures/Figure1D_Immune_UMAP_label.pdf', p1_1, width = 10, height = 10)
ggsave('Figures/Figure1D_Immune_UMAP_nolabel.pdf', p1_2, width = 10, height = 10)
ggsave('Figures/Figure1E_Immune_UMAP_split.pdf', p1_3, width = 20, height = 8)

##--------------------------------------------------------------------------------------- Vlnplot
my_features <- c('Cd3e','Cd2','Cd4','Cd8a','Cd79a','Ms4a1','Klrb1c','Gzma','Mcpt8','Ccl3','Lcn2','Ly6g','Adgre1','Csf1r','Nrp1','Siglech','Pf4','Ppbp','Hbb-bt')
levels(wholeblood_combined) <- rev(levels(wholeblood_combined))
p2 <- VlnPlot(wholeblood_combined, features = my_features, fill.by='ident', stack = T, pt.size = 0) +
        xlab(NULL) +
        ylab(NULL) +
        scale_fill_manual(values = my_color) +
        theme(legend.position='none',
              axis.ticks.y = element_blank())

ggsave('Figures/Figure1D_Immune_VlnPlot.pdf', p2, width = 8, height = 10)

##--------------------------------------------------------------------------------------- Cell Fraction
seurat_obj <- subset(wholeblood_combined, subset = label!='DNT')
seurat_obj_color <- my_color[-length(my_color)]

# all cell types
p3_1 <- ggplot(wholeblood_combined@meta.data, aes(x = orig.ident, fill = label)) +
        geom_bar(position = 'fill') +
        scale_fill_manual(values = rev(my_color)) +
        theme_classic() +
        theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))

# leave out DNT
p3_2 <- ggplot(seurat_obj@meta.data, aes(x = orig.ident, fill = label)) +
        geom_bar(position = 'fill') +
        scale_fill_manual(values = rev(seurat_obj_color)) +
        theme_classic() +
        theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))

ggsave('Figures/Figure1F_Immune_CellFraction_AllCellType.pdf', p3_1, width = 5, height = 10)
ggsave('Figures/Figure1F_Immune_CellFraction_rmDNT.pdf', p3_2, width = 5, height = 10)

##--------------------------------------------------------------------------------------- lupus-related monogenic disorders (LRMDs)
## https://www.nature.com/articles/s41590-020-0743-0
genelist <- read.table('Genelist/Genelist_Immune_LRMD.txt')$V1

ave_expr <- AverageExpression(wholeblood_combined, features = genelist, group.by = 'label_level2')$RNA
p4 <- pheatmap(ave_expr, scale = 'row', cluster_col = FALSE, cluster_row = FALSE, col = colorRampPalette(c("navy", "white", "firebrick3"))(30))

ggsave('Figures/Figure1G_Immune_Published_Lrmd.pdf', p4, width = 10, height = 15)

##--------------------------------------------------------------------------------------- GWAS_SLE, Arizi, 2019
GWAS_SLE <- read.table('Genelist/Genelist_Immune_GWAS_2.txt')$V1
ave_expr <- AverageExpression(wholeblood_combined, features = GWAS_SLE, group.by = 'label_level2')$RNA
p5_1 <- pheatmap(ave_expr, scale = 'row', cluster_col = FALSE, col = colorRampPalette(c("navy", "white", "firebrick3"))(30), treeheight_row = 10)
p5_2 <- pheatmap(ave_expr, scale = 'row', cluster_col = FALSE, cluster_row = FALSE, col = colorRampPalette(c("navy", "white", "firebrick3"))(30), treeheight_row = 10) # non-ordered

ggsave('Figures/Figure1H_Published_GWAS_geneclustered.pdf', p5_1, width = 6, height = 12)
ggsave('Figures/Figure1H_Published_GWAS_noclustered.pdf', p5_2, width = 6, height = 12)


##--------------------------------------------------------------------------------------- GWAS_eGFR and kidney function, PNAS, Xin Sheng, with disease stages
GWAS_eGFR <- read.table('Genelist/Genelist_Immune_GWAS_eGFR.txt')$V1
GWAS_eGFR <- str_to_title(GWAS_eGFR)
ave_expr <- AverageExpression(wholeblood_combined, features = GWAS_eGFR, group.by = 'label_level2.stages')$RNA
p6_1 <- pheatmap(ave_expr, scale = 'row', cluster_col = FALSE, col = colorRampPalette(c("navy", "white", "firebrick3"))(30), treeheight_row = 10)
p6_2 <- pheatmap(ave_expr, scale = 'row', cluster_col = FALSE, cluster_row = FALSE, col = colorRampPalette(c("navy", "white", "firebrick3"))(30), treeheight_row = 10) # non-ordered

ggsave('Figures/Figure1I_Published_eGFR_geneclustered.pdf', p6_1, width = 6, height = 12)
ggsave('Figures/Figure1I_Published_eGFR_noclustered.pdf', p6_2, width = 6, height = 12)