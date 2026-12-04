## Monocle for neutrophil trajectory

library(monocle3)
library(Seurat)
library(SeuratWrappers)
library(viridis)
library(future)

options(browser="firefox")

plan("multicore", workers = 16)
#options(mc.cores = 16)
neutrophil.cds <- as.cell_data_set(neutrophil)
neutrophil.cds <- cluster_cells(cds = neutrophil.cds, reduction_method = "UMAP", k = 5, resolution = 0.7, cores = 8)
neutrophil.cds <- learn_graph(neutrophil.cds, use_partition = TRUE, learn_graph_control = list(minimal_branch_len = 10, nn.cores = 8, ncenter = 2000)) # minimal_branch_len = 8
neutrophil.cds <- order_cells(neutrophil.cds, reduction_method = "UMAP")


plot_cells(neutrophil.cds, color_cells_by = "cluster_level2", graph_label_size = 3, label_leaves = FALSE, label_branch_points = FALSE, label_groups_by_cluster = FALSE)
plot_cells(neutrophil.cds, color_cells_by = "seurat_clusters", graph_label_size = 3, label_leaves = FALSE, label_branch_points = FALSE, label_groups_by_cluster = FALSE)
plot_cells(neutrophil.cds, color_cells_by = "pseudotime", graph_label_size = 3, label_leaves = FALSE, label_branch_points = FALSE, label_groups_by_cluster = FALSE)
plot_cells(neutrophil.cds, color_cells_by = "pseudotime", graph_label_size = 1.5, label_leaves = FALSE, label_branch_points = FALSE, graph_label_size=1.5, label_cell_groups=FALSE)
