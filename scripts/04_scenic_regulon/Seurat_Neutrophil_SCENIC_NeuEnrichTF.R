## select Neutrophil enriched TFs

library(Seurat)
library(pheatmap)
library(tidyverse)

#################################################### 1. TF activity, maturation groups
## TFs
TFs <- colnames(neutrophil_SCENIC@meta.data)[startsWith(colnames(neutrophil_SCENIC@meta.data), 'AUC')]

meta <- neutrophil_SCENIC@meta.data
meta_prop <- meta %>% 
                select(maturation_group, cluster_level2, TFs) %>%
                pivot_longer(cols = TFs, names_to = 'TF', values_to = 'TFActivity') %>%
                group_by(maturation_group, TF) %>%
                summarise(m = median(TFActivity), .groups = 'drop') %>% # proportion
                mutate(TF = gsub("AUC_","",TF))
meta_prop2 <- meta_prop %>% 
    filter(m > 0.05)  %>% # filter out TFs in low activity
    pivot_wider(names_from = maturation_group, values_from = m, values_fill = 0) %>%
    rowwise() %>%
    mutate( # add diff of Mat and Imm
        Imm_mean = (Imm_G1 + Imm_G2) / 2,
        Mat_mean = (Mat_G3 + Mat_G4) / 2,
        ration1 = Mat_G3/Imm_G1, ration2 = Mat_G4/Imm_G1,
        Mean4 = mean(c(Imm_G1, Imm_G2, Mat_G3, Mat_G4)),
        Sd = sd(c(Imm_G1, Imm_G2, Mat_G3, Mat_G4)),
        Deviation = mean(abs(c(Imm_G1, Imm_G2, Mat_G3, Mat_G4) - Mean4)),
        Diff = Mat_mean - Imm_mean,
        FC = Mat_mean / pmax(Imm_mean, 1e-6),
        Range = pmax(Imm_G1, Imm_G2, Mat_G3, Mat_G4) - pmin(Imm_G1, Imm_G2, Mat_G3, Mat_G4)
    )

mat <- meta_prop2 %>%
    select(TF, Imm_G1, Imm_G2, Mat_G3, Mat_G4) %>%
    tibble::column_to_rownames("TF") %>%
    as.matrix()
dim(mat)


pheatmap(mat, cluster_cols = FALSE, treeheight_row = 10)
pheatmap(mat, scale = 'row', cluster_cols = FALSE, color = colorRampPalette(c("navy", "white", "firebrick3"))(50), treeheight_row = 10)

## Imm_G1
TF1 <- meta_prop2 %>% filter(Imm_G1 > 0.07, Imm_G2 == 0, Mat_G3 == 0, Mat_G4 == 0)
pheatmap(mat[TF1$TF,])

## Imm_G2
TF2 <- meta_prop2 %>% filter(Imm_G1 == 0, Mat_G3 == 0, Mat_G4 == 0)
pheatmap(mat[TF2$TF,])

## Mat
## TFs were kept if they have
## 1. have low Imm_G1/Imm_G2
## 2. have high Mat_G3/Mat_G4
## 3. large ration of Mat/Imm for the diff evaluation
TF3 <- meta_prop2 %>%
  filter(
    Imm_G1 < 0.2, # 0.2-->0.15
    Imm_G2 < 0.35, # 0.35-->0.25
    Mat_G3 >= 0.15,
    Mat_G4 >= 0.15,
    Mat_mean >= 0.15,
    FC >= 1.25,
    #Sd < 0.02
  ) %>%
  data.frame()
pheatmap(mat[TF3$TF,])


## Common
TF4 <- meta_prop2 %>% mutate(ration1 = Mat_G3/Imm_G1, ration2 = Mat_G4/Imm_G1) %>%
  filter(
    Imm_G1 >= 0.075,
    Imm_G2 >=0.075,
    Mat_G3 >= 0.075,
    Mat_G4 >= 0.075,,
    FC >= 1.0, FC < 1.25,
    ration1 > 1.18, ration1 < 1.5,
    ration2 > 1.11, ration2 < 1.4
  ) %>%
  data.frame()
pheatmap(mat[TF4$TF,])


TF_all <- rbind(TF1 %>% mutate(Module = 'TF_M1', Group = 'Imm_G1'),
                TF2 %>% mutate(Module = 'TF_M2', Group = 'Imm_G2'),
                TF3 %>% mutate(Module = 'TF_M3', Group = 'Mat'),
                TF4 %>% mutate(Module = 'TF_M4', Group = 'Common'))

#write.csv(TF_all, file = 'Genelist/Genelist_SCENIC_NeuTF.csv')


pheatmap(mat[TF_all$TF,], cluster_cols = FALSE, cluster_rows = FALSE, color = colorRampPalette(c("navy", "white", "firebrick3"))(50), treeheight_row = 10)
pheatmap(mat[TF_all$TF,], scale = 'row', cluster_cols = FALSE, cluster_rows = FALSE, color = colorRampPalette(c("navy", "white", "firebrick3"))(50), treeheight_row = 10)


############################################## 1.1 row scale with quantile truncted
TF_group <- TF_all %>% group_by(Group, Module) %>% summarise(n = n()) %>% arrange(Module)
anno_df_row <- data.frame(TFGroup = c(rep(TF_group$Group[1],TF_group$n[1]),rep(TF_group$Group[2],TF_group$n[2]),rep(TF_group$Group[3],TF_group$n[3]),rep(TF_group$Group[4],TF_group$n[4])))
rownames(anno_df_row) <- TF_all$TF
anno_df_row <- anno_df_row %>% mutate(TFGroup = factor(TFGroup, levels = rev(TF_group$Group))) # factor

## col annotation
anno_df_col <- neutrophil_SCENIC@meta.data %>% select(stages, cluster_level2, maturation_group)
colnames(anno_df_col) <- c('DiseaseStages','MatureClusters','MatureGroups')
my_color_TFgroup <- c('#16423C','#6A9C89','#C4DAD2','#E9EFEC')
my_color_diseasestages <- c('#eed2cc','#e8998d','#6c9a8b')
my_color_maturegroup <- c('#f8eea4','#a8d1d1','#d66b78','#7b7fc4')
my_color_matureclusters <- c('#f8eea4','#ecd416', ## Imm_G1, C0/C1
'#a8d1d1','#4d9393', ## Imm_G2, C2/C3
'#d66b78','#982a37', ## Mat_G3, C4/C5
'#c1c3e4', '#7b7fc4', # Mat_G4, C6/C7
'#c3c3c3','#6643B5','#0E46A3','#27548A', # C8-C11
'#2e3268', '#627a9d') ## Mat_G4, C12/C13
names(my_color_TFgroup) <- levels(anno_df_row$TFGroup)
names(my_color_diseasestages) <- levels(neutrophil_SCENIC$stages)
names(my_color_maturegroup) <- levels(neutrophil_SCENIC$maturation_group)
names(my_color_matureclusters) <- levels(neutrophil_SCENIC$cluster_level2)
## colors
anno_colors <- list(MatureGroups = my_color_maturegroup,
                    MatureClusters = my_color_matureclusters,
                    DiseaseStages = my_color_diseasestages,
                    TFGroup = my_color_TFgroup)
## matrix
TFRegulon <- paste0('AUC_',TF_all$TF)
TFRegulon_mat <- neutrophil_SCENIC@meta.data[,TFRegulon]
colnames(TFRegulon_mat) <- gsub("AUC_","",colnames(TFRegulon_mat))


mat2 <- TFRegulon_mat
bk <- seq(min(mat2, na.rm = TRUE), max(mat2, na.rm = TRUE), length.out = 101) # breaks

p <- pheatmap(t(mat2), 
                show_colnames = F,
                cluster_rows = T,
                scale = 'row',
                treeheight_row = 10,
                treeheight_col = 0,
                fontsize = 12,
                fontsize_row = 8,
                breaks = bk,
                color = colorRampPalette(c("white", "#c7cae8", "#363a7a"))(100),
                annotation_row = anno_df_row,
                annotation_col = anno_df_col,
                annotation_colors = anno_colors)



ggsave('Images/Neutrophil_SCENIC_rowscale.pdf', p, height = 20, width = 15)

############################################## 1.2 non row scale but quantile truncted
## sorted TF
TF_all <- read.csv('Genelist/Genelist_SCENIC_NeuTF.csv')

anno_df_row <- TF_all %>% select(Module) %>% data.frame()
rownames(anno_df_row) <- TF_all$TF

## col annotation
anno_df_col <- neutrophil_SCENIC@meta.data %>% select(stages, cluster_level2, maturation_group)
colnames(anno_df_col) <- c('DiseaseStages','MatureClusters','MatureGroups')
my_color_TFModule <- c('#16423C','#6A9C89','#C4DAD2','#E9EFEC')
my_color_diseasestages <- c('#eed2cc','#e8998d','#6c9a8b')
my_color_maturegroup <- c('#f8eea4','#a8d1d1','#d66b78','#7b7fc4')
my_color_matureclusters <- c('#f8eea4','#ecd416', ## Imm_G1, C0/C1
'#a8d1d1','#4d9393', ## Imm_G2, C2/C3
'#d66b78','#982a37', ## Mat_G3, C4/C5
'#c1c3e4', '#7b7fc4', # Mat_G4, C6/C7
'#c3c3c3','#6643B5','#0E46A3','#27548A', # C8-C11
'#2e3268', '#627a9d') ## Mat_G4, C12/C13
names(my_color_TFModule) <- levels(anno_df_row$TFModule)
names(my_color_diseasestages) <- levels(neutrophil_SCENIC$stages)
names(my_color_maturegroup) <- levels(neutrophil_SCENIC$maturation_group)
names(my_color_matureclusters) <- levels(neutrophil_SCENIC$cluster_level2)
## colors
anno_colors <- list(MatureGroups = my_color_maturegroup,
                    MatureClusters = my_color_matureclusters,
                    DiseaseStages = my_color_diseasestages,
                    TFGroup = my_color_TFModule)
## matrix
TFRegulon <- paste0('AUC_',TF_all$TF)
TFRegulon_mat <- neutrophil_SCENIC@meta.data[,TFRegulon]
colnames(TFRegulon_mat) <- gsub("AUC_","",colnames(TFRegulon_mat))

## quantile for clip
mat2 <- TFRegulon_mat
q10 <- quantile(mat2, 0.10, na.rm = TRUE)
q90 <- quantile(mat2, 0.9, na.rm = TRUE)
mat2[mat2 < q10] <- q10
mat2[mat2 > q90] <- q90

bk <- seq(min(mat2, na.rm = TRUE), max(mat2, na.rm = TRUE), length.out = 101) # breaks

p <- pheatmap(t(mat2), 
                show_colnames = F,
                cluster_rows = F, # TFs has been pre-ordered, not cluster here
                #scale = 'row',
                treeheight_row = 10,
                treeheight_col = 0,
                fontsize = 12,
                fontsize_row = 8,
                breaks = bk,
                color = colorRampPalette(c("white", "#c7cae8", "#363a7a"))(100),
                annotation_row = anno_df_row,
                annotation_col = anno_df_col,
                annotation_colors = anno_colors)



ggsave('Images/Neutrophil_SCENIC.pdf', p, height = 20, width = 15)
