## Figure4 for neutrophil ISGs and ISG-associated TFs

library(Seurat)
library(ggplot2)
library(tidyverse)
library(pheatmap)
library(viridis)
library(cowplot)
library(slingshot)
library(networkD3)
library(htmlwidgets)

my_color_neutrophil <- c('#f8eea4','#ecd416', ## Imm_G1, C0/C1
'#a8d1d1','#4d9393', ## Imm_G2, C2/C3
'#d66b78','#982a37', ## Mat_G3, C4/C5
'#c1c3e4', '#7b7fc4', # Mat_G4, C6/C7
'#c3c3c3','#6643B5','#0E46A3','#27548A', # C8-C11
'#2e3268', '#627a9d') ## Mat_G4, C12/C13


############################################### Figure 4A, ISG/Cytokine score
auc_cols <- c('AUCell_IFN_100','AUCell_Cytokine')
p_list <- lapply(auc_cols, function(auc){
    ## median
    auc_median <- median(neutrophil[[auc]][,1])
    p <- VlnPlot(neutrophil, auc, pt.size=0) + 
            scale_fill_manual(values = my_color_neutrophil) + 
            NoLegend() + 
            ylab(auc) +
            theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) +
            geom_hline(yintercept = auc_median, linetype = 'dashed')
})
p1 <- plot_grid(plotlist = p_list, ncol=1)

ggsave('Figures/Figure4A_Neutrophil_AUCScore.pdf', p1, width = 10, height = 10)


############################################### Figure 4B, ISG pheatmap
my_levels <-  c("Imm_G1_C0","Imm_G1_C1",
"Imm_G2_C2","Imm_G2_C3",
"Mat_G3_C4","Mat_G3_C5",
"Mat_G4_C6","Mat_G4_C7","Mat_G4_C8","Mat_G4_C9",
"Mat_G4_C10","Mat_G4_C11","Mat_G4_C12","Mat_G4_C13")

df <- expand.grid(v2 = c('mild','severe'), v1 = my_levels)
my_levels_stages <- paste0(df$v1, " (", df$v2, ")")

neutrophil$maturation_cluster <- paste(neutrophil$maturation_group, neutrophil$cluster_level2, sep = '_')
neutrophil$maturation_cluster <- factor(neutrophil$maturation_cluster, levels = my_levels)

neutrophil_subset <- subset(neutrophil, subset  = stages %in% c('mild','severe'))
neutrophil_subset$maturation_cluster.stages <- paste0(neutrophil_subset$maturation_cluster, ' (', neutrophil_subset$stages,')')
neutrophil_subset$maturation_cluster.stages <- factor(neutrophil_subset$maturation_cluster.stages, levels = my_levels_stages)

# ISG pheatmap
ISG <- read.table('Genelist/Genelist_IFN100.txt')$V1
ISG_avg <- AverageExpression(neutrophil_subset, features = ISG, group.by = 'maturation_cluster.stages')$RNA
ISG_avg <- ISG_avg[rowSums(ISG_avg)>0, ] # sort cols by levels and remove rows with all zero values
p2 <- pheatmap(ISG_avg, scale = 'row', cluster_cols = FALSE, cutree_rows = 4, gaps_col = c(4, 8, 12), color = colorRampPalette(c("navy", "white", "firebrick3"))(100), treeheight_row = 20)

ggsave('Figures/Figure4B_Neutrophil_ISG_pheatmap.pdf', p2, width = 6, height = 15)


############################################### Figure 4C, slingshot of ISG lineage
## slingshot lineage ISGs
lineages <- SlingshotDataSet(sce) 
crv <- slingCurves(lineages)
curve_df <- bind_rows(lapply(seq_along(crv), function(i){
  data.frame(
    lineage = paste0("L", i),
    UMAP_1  = crv[[i]]$s[,1],
    UMAP_2  = crv[[i]]$s[,2],
    ord     = seq_len(nrow(crv[[i]]$s))
  )
}))
curve_df_lineage_ISG <- curve_df %>% filter(lineage=='L2')

## weight
cw <- slingCurveWeights(sce)

## subset primary clusters in Lineage2, as low weights for non-backbone clusters
## C7-->Lineage3 terminal branch, low weights for L2
## C10-->Lineage1 terminal branch, low weights for L2
## C13-->Lineage4 terminal branch, low weights for L2
## Of note, C8 has a bit higher weights for L1 but also medium for L2

# cw_df <- as.data.frame(cw)
# cw_df$cluster <- sce$cluster_level2

# cw_df %>%
#   filter(cluster %in% c("C7","C8","C10","C13")) %>%
#   group_by(cluster) %>%
#   summarise(
#     L1_mean = mean(Lineage1),
#     L2_mean = mean(Lineage2),
#     L3_mean = mean(Lineage3),
#     L4_mean = mean(Lineage4),
#     L5_mean = mean(Lineage5)
#   )

# # A tibble: 4 × 6
#   cluster L1_mean L2_mean L3_mean L4_mean L5_mean
#   <fct>     <dbl>   <dbl>   <dbl>   <dbl>   <dbl>
# 1 C7       0.0125  0.0115  0.984   0.0118 0.0182 
# 2 C8       0.764   0.482   0.0363  0.0492 0.00307
# 3 C10      0.944   0.0919  0.0528  0.0554 0.0466 
# 4 C13      0.0477  0.0157  0.0346  0.939  0.00261




## dataframe to plot with UMAP, weight and cluster
df <- data.frame(
  UMAP_1 = reducedDims(sce)$UMAP[,1],
  UMAP_2 = reducedDims(sce)$UMAP[,2],
  w = cw[, "Lineage2"],
  cluster = sce$cluster_level2
)

## restrict Lineage2 visualization to backbone clusters; positive weights are plotted later
cl_lineage2 <- c("C0","C4","C5","C12","C9","C11")
df$w_lineage2 <- ifelse(df$cluster %in% cl_lineage2 & !is.na(df$w), df$w, 0)

# quantile(df$w, probs = c(0, 0.25, 0.5, 0.75, 0.9, 0.95, 0.99))
# quantile(df$w_lineage2, probs = c(0, 0.25, 0.5, 0.75, 0.9, 0.95, 0.99))

# > quantile(df$w, probs = c(0, 0.25, 0.5, 0.75, 0.9, 0.95, 0.99))
#        0%       25%       50%       75%       90%       95%       99% 
# 0.0000000 0.0000000 0.5497482 1.0000000 1.0000000 1.0000000 1.0000000 
# > quantile(df$w_lineage2, probs = c(0, 0.25, 0.5, 0.75, 0.9, 0.95, 0.99))
#        0%       25%       50%       75%       90%       95%       99% 
# 0.0000000 0.0000000 0.3590924 1.0000000 1.0000000 1.0000000 1.0000000 

## transform weights for smoother gradient display
df$w_lineage2_plot <- pmax(pmin((df$w_lineage2 - 0.05) / (0.95 - 0.05), 1), 0)
df$w_lineage2_plot <- df$w_lineage2_plot^0.7

p <- ggplot(df, aes(UMAP_1, UMAP_2)) +
  geom_point(color = "grey85", size = 0.20, alpha = 0.9) +
  geom_point(
    data = subset(df, w_lineage2_plot > 0),
    aes(alpha = w_lineage2_plot, color = w_lineage2_plot),
    size = 0.22
  ) +
  scale_alpha(range = c(0, 0.95), guide = "none") +
  scale_color_gradient(
    low = "#c7d2ff",
    high = "blue"
  ) +
  theme_classic(base_size = 14) +
  labs(
    title = "Slingshot lineage ISG",
    x = "UMAP_1",
    y = "UMAP_2"
  ) +
  theme(
    plot.title = element_text(face = "bold"),
    axis.line = element_line(color = "black"),
    axis.text = element_text(color = "black")
  )

## curve
p3 <- p +
        geom_path(
          data = curve_df_lineage_ISG,
          aes(x = UMAP_1, y = UMAP_2),
          inherit.aes = FALSE,
          linewidth = 1.2,
          color = "black"
        )


ggsave('Figures/Figure4C_Neutrophil_Slingshot.pdf', p3, width = 10, height = 10)



############################################### Figure 4C, ISG examples
ISG_to_plot <- c('Ifit1','Ifit3')
p_list <- lapply(ISG_to_plot, function(isg){
    p <- FeaturePlot(neutrophil, isg) + scale_color_viridis()
})
p3_2 <- plot_grid(plotlist = p_list, ncol=2)
ggsave('Figures/Figure4C_Neutrophil_ISG_Example.pdf', p3_2, width = 8, height = 4)
ggsave('Figures/Figure4C_Neutrophil_ISG_Example.png', p3_2, width = 8, height = 4)



############################################### Figure 4D, slingshot, pseudotime dependent ISGs along maturation pathways
## trade-seq, with-in lineages difference
startRes_sig_filtered <- read.csv('Genelist/Neutrophil_TradeSeq_WtihinLineage.csv', row.names = 1)
startRes_sig_filtered <- startRes_sig_filtered %>% rownames_to_column('gene')

## slingshot lineages, L2, C0-->C4-->C5-->C12-->C9-->C11
pt <- slingPseudotime(sce)
cw <- slingCurveWeights(sce)

meta <- data.frame(
  cell = colnames(sce),
  cluster_level2 = colData(sce)$cluster_level2,
  pt2 = pt[,2],
  w2 = cw[,2]
)
rownames(meta) <- meta$cell

## cells with high weight were kept for each lineage
## cells could be assigned to both lineage 1 and lineage 2
cl_lineage2 <- c("C0","C4","C5","C12","C9","C11")
meta_l2 <- meta %>% filter(w2 > 0.5, cluster_level2 %in% cl_lineage2, !is.na(pt2)) # 15517, C11 ISG lineages
cells_l2 <- rownames(meta_l2)


## add lineage groups to seurat obj
seu <- subset(neutrophil, subset = cluster_level2 %in% c("C1", "C2", "C3"), invert = TRUE) # only Partition kept
seu$lineage_group <- ifelse(colnames(seu) %in% cells_l2, "Lineage_ISG", "Others")
Idents(seu) <- "lineage_group"

## markers for lineage ISG
lineage_markers <- FindMarkers(seu, 
                                ident.1 = "Lineage_ISG", 
                                ident.2 = "Others", 
                                only.pos = TRUE)
lineage_markers_pos <- lineage_markers %>% filter(p_val_adj < 0.05, avg_log2FC > 0.25) %>% rownames_to_column('gene') # 446

## intersection (lineage ISG VS. trade-seq)
lineage_markers_startRes_sig <- lineage_markers_pos %>%
  filter(gene %in% startRes_sig_filtered$gene) %>%
  left_join(startRes_sig_filtered, by = "gene") # 230

## intersection (lineage ISG VS. trade-seq VS. ISG)
ISG <- read.table('Genelist/Genelist_IFN100.txt')$V1
lineage_ISG <- intersect(lineage_markers_startRes_sig$gene, ISG) # 8 ISGs

lineage_ISG_Expr <- seu@assays$RNA@data[lineage_ISG,cells_l2]
lineage_meta <- meta_l2 %>% filter(cell %in% cells_l2) %>% select(cell, cluster_level2, pt2) %>% rename(Pseudotime = pt2)
lineage_meta <- cbind(lineage_meta, t(as.matrix(lineage_ISG_Expr))) %>%  pivot_longer(cols = lineage_ISG, names_to = 'ISG', values_to = "ISGExpr")

my_color <- c('#f8eea4', ## Imm_G1, C0
'#d66b78','#982a37', ## Mat_G3, C4/C5
'#6643B5','#27548A', # C9/C11
'#2e3268') ## Mat_G4, C12

## cell cluster density
density_plot <- ggplot(lineage_meta, aes(x = Pseudotime, color = cluster_level2, fill = cluster_level2)) +
  geom_density(alpha = 0.5) +
  scale_color_manual(values = my_color) +
  scale_fill_manual(values = my_color) +
  theme_minimal() +
  theme(plot.margin = margin(0, 0, 0, 0))

p8 <- ggplot(lineage_meta, aes(x = Pseudotime, y = ISGExpr, color = ISG)) +
        geom_smooth(se=F, linewidth=2) +
        ylim(0,max(lineage_meta$ISGExpr)) +
        scale_color_brewer(palette = 'Paired') +
        theme_classic()

combined_plot <- plot_grid(density_plot, p8, ncol = 1, rel_heights = c(0.3, 0.7), align = "v",axis = "lr")

ggsave('Figures/Figure4D_Neutrophil_Pseudotime_ISG.pdf',combined_plot, width = 10, height = 8)

############################################### Figure 4F, TFs regulating ISGs
# TF_ISG_mat is computed by scripts/04_scenic_regulon/Seurat_Neutrophil_SCENIC_NeuEnrichTF_ISG.R
TF_ISG_mat <- read.csv('Genelist/Genelist_Neutrophil_SCENIC_ISGTF_score.csv')
rownames(TF_ISG_mat) <- TF_ISG_mat$X
TF_ISG_mat <- TF_ISG_mat[,-1]

p6 <- pheatmap(TF_ISG_mat, scale = 'row', cluster_rows = TRUE, cluster_cols = FALSE, show_rownames = TRUE, col =  colorRampPalette(colors = c("navy","white","firebrick3"))(100))
ggsave('Figures/Figure4F_Neutrophil_SCENIC_ISGTF.pdf', p6, width = 10, height = 8)

############################################### Figure 4G, Sankey
## Neutrophil ISG enrichment TFs
TF_ISG <- rownames(TF_ISG_mat)

## SCENIC
TF_target <- read_tsv('Genelist/SCENIC_TFTarget_Neutrophil_Select.tsv.gz')
Neu_TF_target <- TF_target %>% 
  filter(TF %in% TF_ISG, Coef>0.1) %>%
  select(TF,TargetGene,Coef) %>% 
  group_by(TF) %>% 
  arrange(desc(TargetGene)) %>% 
  unique()

## ISG as Target gene
ISG <- read.table('Genelist/Genelist_IFN100.txt')$V1
Neu_TF_ISGs <- Neu_TF_target %>% filter(TargetGene %in% union(ISG,TF_ISG)) # 34 TFs
Neu_TF_ISGs[!(Neu_TF_ISGs$TargetGene %in% TF_ISG),'TargetGene'] <- 'ISGs'

TF_edges <- Neu_TF_ISGs %>% ungroup() %>% rename(weight = Coef)
nodes <- data.frame(
  label = unique(c(as.character(TF_edges$TF), as.character(TF_edges$TargetGene)))
) %>%
  mutate(id = 0:(n() - 1))

# (a) Join nodes id for source column
edges <- TF_edges %>% left_join(nodes, by = c("TF" = "label")) %>% rename(from = id)
# (b) Join nodes id for destination column
edges <- edges %>% left_join(nodes, by = c("TargetGene" = "label")) %>% rename(to = id)
# (c) Select/keep only the columns from, to, and weight
edges <- edges %>% select(from, to, weight) %>% as.data.frame()

## Sankey diagram
p7 <- sankeyNetwork(Links = edges, Nodes = nodes, Source = "from",
                    Target = "to", Value = "weight", NodeID = "label",
                    units = "", fontSize = 15, nodeWidth = 20, height = 800, width = 1200)

saveWidget(p7, "Figures/Figure4G_Neutrophil_Sankey.html", selfcontained = TRUE)
