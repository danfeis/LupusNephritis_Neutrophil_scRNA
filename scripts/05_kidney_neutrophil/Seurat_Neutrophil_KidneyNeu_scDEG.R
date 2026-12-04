## Compare Kidney and Blood neutrophil subclusters

library(Seurat)
library(dplyr)
library(pheatmap)
library(RColorBrewer)

## 1. prepare blood and kidney neutrophils
blood_neutrophil <- neutrophil
blood_neutrophil$tissue <- "blood"
blood_neutrophil$joint_cluster <- as.character(blood_neutrophil$cluster_level2)

kidney_neutrophil$tissue <- "kidney"
kidney_neutrophil$joint_cluster <- as.character(kidney_neutrophil$predicted.celltype)

## 2. merge blood and kidney neutrophils
KB_neutrophil <- merge(kidney_neutrophil, y = blood_neutrophil, add.cell.ids = c("kidney", "blood"))
DefaultAssay(KB_neutrophil) <- "RNA"
KB_neutrophil <- NormalizeData(KB_neutrophil)

## 3. shared cluster of kidney and blood
common_clusters <- intersect(
  unique(KB_neutrophil@meta.data$joint_cluster[KB_neutrophil$tissue == "kidney"]),
  unique(KB_neutrophil@meta.data$joint_cluster[KB_neutrophil$tissue == "blood"])
)

## 4. filter cell clusters not in kidney
KB_subset <- subset(KB_neutrophil, subset = joint_cluster %in% common_clusters)

############################################################################### 5. DE analysis (Kidney enriched)
KB_subset$de_group <- paste(KB_subset$joint_cluster, KB_subset$tissue, sep = "_")
Idents(KB_subset) <- "de_group"

de_results_list <- list()

for (cluster in common_clusters) {
  ident_1 <- paste0(cluster, "_kidney")
  ident_2 <- paste0(cluster, "_blood")
  
  message("Comparing: ", ident_1, " vs ", ident_2)
  
  if (sum(Idents(KB_subset) == ident_1) > 3 & sum(Idents(KB_subset) == ident_2) > 3) {
    try({
      de_res <- FindMarkers(
        KB_subset, 
        ident.1 = ident_1, # kidney VS. blood
        ident.2 = ident_2,
        logfc.threshold = 0.25,
        only.pos = FALSE
      )
      de_res$cluster <- cluster
      de_res$gene <- rownames(de_res)
      de_results_list[[cluster]] <- de_res
    })
  } else {
    warning("Not enough cells for cluster: ", cluster)
  }
}

final_de_df <- do.call(rbind, de_results_list)

# Warning messages:
# 1: Not enough cells for cluster: C3
# 2: Not enough cells for cluster: C7


## 6. filter
final_de_df_pos <- final_de_df %>% 
        filter(p_val_adj < 0.05, abs(avg_log2FC) > 0.25) %>% # 2784-->994
        group_by(cluster) %>%
        arrange(desc(avg_log2FC), .by_group = TRUE) %>%
        ungroup()

# # A tibble: 9 × 2
#   cluster     n
#   <chr>   <int>
# 1 C1        185
# 2 C10       201
# 3 C11        63
# 4 C13        81
# 5 C2        174
# 6 C4          2
# 7 C5        150
# 8 C8         75
# 9 C9         64

############################################################################### 6. DE analysis (blood enriched)
KB_subset$de_group <- paste(KB_subset$joint_cluster, KB_subset$tissue, sep = "_")
Idents(KB_subset) <- "de_group"

de_results_list2 <- list()

for (cluster in common_clusters) {
  ident_1 <- paste0(cluster, "_blood")
  ident_2 <- paste0(cluster, "_kidney")
  
  message("Comparing: ", ident_1, " vs ", ident_2)
  
  if (sum(Idents(KB_subset) == ident_1) > 3 & sum(Idents(KB_subset) == ident_2) > 3) {
    try({
      de_res <- FindMarkers(
        KB_subset, 
        ident.1 = ident_1, # blood VS. kidney
        ident.2 = ident_2,
        logfc.threshold = 0.25,
        only.pos = FALSE
      )
      de_res$cluster <- cluster
      de_res$gene <- rownames(de_res)
      de_results_list2[[cluster]] <- de_res
    })
  } else {
    warning("Not enough cells for cluster: ", cluster)
  }
}

final_de_df2 <- do.call(rbind, de_results_list2)

# Warning messages:
# 1: Not enough cells for cluster: C3
# 2: Not enough cells for cluster: C7


## 6. filter
final_de_df_pos2 <- final_de_df2 %>% 
        filter(p_val_adj < 0.05, abs(avg_log2FC) > 0.25) %>% # 2784-->994
        group_by(cluster) %>%
        arrange(desc(avg_log2FC), .by_group = TRUE) %>%
        ungroup()

######################################################## pheatmap
## genes to plot
## 1. ISG / IFN baseline
module_isg_main <- c(
  "Gbp4", "Zbp1", "Ifit2", "Ifit3", "Ifit1"
)

## 5. Tissue remodeling / phagolysosome
module_tissue_main <- c(
  "Marco", "Ifi30", "Cd68","Lgals3",  "Ctsb", "Lgmn"
)

## 4. Stress / metabolic adaptation
module_stress_main <- c(
  "Apoe", "Ass1", "Mt1", "Gpx3", "Hmox1", "Gpx8", "Fabp4"
)

## 2. Transition / checkpoint / antigen-presentation
module_transition_main <- c(
  "Havcr2", "Pdcd1", "Tmem176a", "H2-Aa", "H2-Ab1"
)

## 3. Inflammation / effector
module_inflam_main <- c(
  "Ccl3", "Ccl4", "Cxcl2", "Cxcl9", "Spp1", "Ccl5", "Il1b"
)




heatmap_genes_main <- c(
  module_isg_main,
  module_tissue_main,
  module_stress_main,
  module_transition_main,
  module_inflam_main
)

## avg matrix
avg_mat <- as.matrix(AverageExpression(KB_subset, features = heatmap_genes_main)$RNA)
colnames(avg_mat) <- sub("-","_", colnames(avg_mat))

## avg matrix to plot
cl_to_plot <- c("C9","C10","C11","C13")
ordered_colnames <- as.vector(sapply(cl_to_plot, function(x) paste0(x, c('_blood','_kidney'))))
plot_matrix <- avg_mat[, ordered_colnames, drop = FALSE]

## row anno
row_anno <- data.frame(
  Module = c(
    rep("ISG_IFN", length(module_isg_main)),
    rep("Tissue_Remodeling", length(module_tissue_main)),
    rep("Metabolism_Stress", length(module_stress_main)),
    rep("Transition_AP", length(module_transition_main)),
    rep("Inflammation", length(module_inflam_main))
  )
)

rownames(row_anno) <- heatmap_genes_main

## col anno
col_anno_ordered <- data.frame(
  Cluster = as.vector(sapply(cl_to_plot, function(x) rep(x,2))),
  Tissue  = c("blood","kidney")
)

rownames(col_anno_ordered) <- paste(col_anno_ordered$Cluster, col_anno_ordered$Tissue, sep = '_')
col_anno_ordered$Cluster <- factor(col_anno_ordered$Cluster, levels = cl_to_plot)
col_anno_ordered$Tissue <- factor(col_anno_ordered$Tissue, levels = c("blood","kidney"))

## anno colors
ann_colors <- list(
  Cluster = c(
    C9  = "#1b9e77",
    C10 = "#d95f02",
    C11 = "#7570b3",
    C13 = "#e7298a"
  ),
  Tissue = c(
    blood  = "#4575b4",
    kidney = "#d73027"
  ),
  Module = c(
    ISG_IFN = "#377eb8",
    Transition_AP = "#984ea3",
    Inflammation = "#e41a1c",
    Metabolism_Stress = "#4daf4a",
    Tissue_Remodeling = "#ff7f00"
  )
)

genes_present <- heatmap_genes_main[heatmap_genes_main %in% rownames(plot_matrix)]
plot_matrix_ordered <- plot_matrix[genes_present, ordered_colnames, drop = FALSE]
row_anno <- row_anno[genes_present, , drop = FALSE]

pheatmap(
  plot_matrix_ordered,
  scale = "row",
  cluster_rows = F,
  cluster_cols = FALSE,
  annotation_row = row_anno,
  annotation_col = col_anno_ordered,
  annotation_colors = ann_colors,
  color = colorRampPalette(c("navy", "white", "firebrick3"))(100),
  main = "LN Neutrophil: Paired Blood vs Kidney Analysis",
  show_colnames = TRUE,
  show_rownames = TRUE,
  gaps_col = seq(2, ncol(plot_matrix_ordered) - 1, by = 2),
  cellwidth = 35,
  cellheight = 12,
  border_color = "white"
)