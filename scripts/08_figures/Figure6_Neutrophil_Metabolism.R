## Figure 6, neutrophil metabolism

library(Seurat)
library(tidyverse)

######################################### Fig6A. (1) metabolism of maturation groups
############### KEGG metabolism information
kegg_metabolism <- read_tsv('Genelist/KEGG_hsa_metabolism2.tsv')

## 82 metabolism pathways
cols <- colnames(neutrophil@meta.data)
KEGG_metabolism_list <- cols[startsWith(cols, 'hsa')] # 82

## maturation groups
KEGG_metabolism_maturation_median <- neutrophil@meta.data %>% 
    group_by(maturation_group) %>% 
    summarise(across(.cols = all_of(KEGG_metabolism_list), .fns = median, na.rm = TRUE)) %>%
    pivot_longer(cols = KEGG_metabolism_list, names_to = 'Description', values_to  = 'Score') %>%
    ungroup() %>%
    left_join(kegg_metabolism %>% select(Class, Description) %>% unique(), by = "Description")

## lollipop plot of carbohydrate, energy and amino acid metabolism across maturation groups
metabolism_select <- KEGG_metabolism_maturation_median %>% rename(Median = Score)
metabolism_select <- metabolism_select %>% filter(Class %in% c('Carbohydrate metabolism','Lipid metabolism','Amino acid metabolism','Energy metabolism','Nucleotide metabolism'))
metabolism_select$Class <- factor(metabolism_select$Class, levels = c('Carbohydrate metabolism','Lipid metabolism','Amino acid metabolism','Energy metabolism','Nucleotide metabolism'))
my_color_maturecondition <- c('#f8eea4','#a8d1d1','#d66b78','#7b7fc4')

p1 <- ggplot(metabolism_select, aes(x = Description, y = Median, color = maturation_group)) + 
        geom_segment(aes(x = Description, xend = Description, y = 0, yend = Median)) +
        geom_point(size = 5) +
        scale_color_manual(values = my_color_maturecondition) +
        facet_wrap(~Class, ncol = 5, scales = "free") +
        theme_classic() +
        theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))


ggsave('Figures/Figure6A_Neutrophil_Metabolism_MaturationGroups.pdf', p1, height = 6, width = 20)

######################################### Fig6A. (2) metabolism of stages
## disease stages
KEGG_metabolism_stages_median <- neutrophil@meta.data %>% 
    group_by(stages) %>% 
    summarise(across(.cols = all_of(KEGG_metabolism_list), .fns = median, na.rm = TRUE)) %>%
    pivot_longer(cols = KEGG_metabolism_list, names_to = 'Description', values_to  = 'Score') %>%
    ungroup() %>%
    left_join(kegg_metabolism %>% select(Class, Description) %>% unique(), by = "Description")

## lollipop plot of carbohydrate, energy and amino acid metabolism across disease stages
metabolism_select <- KEGG_metabolism_stages_median %>% rename(Median = Score)
metabolism_select <- metabolism_select %>% filter(Class %in% c('Carbohydrate metabolism','Lipid metabolism','Amino acid metabolism','Energy metabolism','Nucleotide metabolism'))
metabolism_select$Class <- factor(metabolism_select$Class, levels = c('Carbohydrate metabolism','Lipid metabolism','Amino acid metabolism','Energy metabolism','Nucleotide metabolism'))
my_color_disease <- c('#eed2cc','#e8998d','#6c9a8b')

p2 <- ggplot(metabolism_select, aes(x = Description, y = Median, color = stages)) + 
        geom_segment(aes(x = Description, xend = Description, y = 0, yend = Median)) +
        geom_point(size = 5) +
        scale_color_manual(values = my_color_disease) +
        facet_wrap(~Class, ncol = 5, scales = "free") +
        theme_classic() +
        theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))

ggsave('Figures/Figure6A_Neutrophil_Metabolism_Stages.pdf', p2, height = 6, width = 20)



######################################### Fig6B. MAGMA, urine and blood

magma_urine_metabolists <- read_tsv('MAGMA/magmaResForUrineMeta.Neutrophil.lpr.txt')
magma_blood_metabolists <- read_tsv('MAGMA/magmaResForBloodMeta.Neutrophil.lpr.txt')

meta_urine_sig <- magma_urine_metabolists %>% filter(Pval < 0.05)
meta_blood_sig <- magma_blood_metabolists %>% filter(Pval < 0.05)

meta_urine_sig_lists <- unique(meta_urine_sig$Metabolites)
meta_blood_sig_lists <- unique(meta_blood_sig$Metabolites)

## extract all rows if urine metabolites significant in one condition
meta_urine_sig_df <- magma_urine_metabolists %>% filter(Metabolites %in% meta_urine_sig_lists)
meta_blood_sig_df <- magma_blood_metabolists %>% filter(Metabolites %in% meta_blood_sig_lists)

## sort by pval
meta_urine_sig_df <- meta_urine_sig_df %>%
    group_by(Metabolites) %>%
    mutate(min_p_severe = Pval[Stage == "severe"], min_p_mild = Pval[Stage == "mild"]) %>%        # Get min p-value per metabolite
    arrange(min_p_severe, min_p_mild, Stage)         # Sort by min pvalue across groups

meta_blood_sig_df <- meta_blood_sig_df %>%
    group_by(Metabolites) %>%
    mutate(min_p_severe = Pval[Stage == "severe"], min_p_mild = Pval[Stage == "mild"]) %>%        # Get min p-value per metabolite
    arrange(min_p_severe, min_p_mild, Stage)         # Sort by min pvalue across groups

## levels
meta_urine_levels <- unique(meta_urine_sig_df$Metabolites)
meta_blood_levels <- unique(meta_blood_sig_df$Metabolites)

meta_urine_sig_df$Metabolites <- factor(meta_urine_sig_df$Metabolites, levels = rev(meta_urine_levels))
meta_blood_sig_df$Metabolites <- factor(meta_blood_sig_df$Metabolites, levels = rev(meta_blood_levels))

## color for p-value
meta_urine_sig_df <- meta_urine_sig_df %>% mutate(p_sig = ifelse(Pval < 0.05, "Significant", "Not Significant"))
meta_blood_sig_df <- meta_blood_sig_df %>% mutate(p_sig = ifelse(Pval < 0.05, "Significant", "Not Significant"))


## x range limit
x_limit <- c(0, ceiling(max(-log10(meta_urine_sig_df$Pval), -log10(meta_blood_sig_df$Pval))))

# Plot
p3 <- ggplot(meta_urine_sig_df, aes(x = -log10(Pval), y = Metabolites, fill = p_sig)) +
  geom_bar(stat = "identity", position = "dodge", width=0.4) +
  scale_x_continuous(limits = x_limit) +
  facet_wrap(~ Stage, ncol = 3, scales = "free_y") +
  scale_fill_manual(values = c("Significant" = "#143D60", "Not Significant" = "grey")) +
  geom_vline(xintercept = -log10(0.05), linetype = "dashed", color = "black") +
  theme_classic() +
  labs(title = "Urine metabolite levels across LN stages")

p4 <- ggplot(meta_blood_sig_df, aes(x = -log10(Pval), y = Metabolites, fill = p_sig)) +
  geom_bar(stat = "identity", position = "dodge", width=0.4) +
  scale_x_continuous(limits = x_limit) +
  facet_wrap(~ Stage, ncol = 3, scales = "free_y") +
  scale_fill_manual(values = c("Significant" = "#7D0A0A", "Not Significant" = "grey")) +
  geom_vline(xintercept = -log10(0.05), linetype = "dashed", color = "black") +
  theme_classic() +
  labs(title = "Blood metabolite levels across LN stages")

ggsave('Figures/Figure6B_Neutrophil_MAGMA_Urine.pdf', p3, width = 20, height = 4)
ggsave('Figures/Figure6C_Neutrophil_MAGMA_Blood.pdf', p4, width = 20, height = 4)