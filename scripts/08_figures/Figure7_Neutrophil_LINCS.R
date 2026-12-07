## Figure 7: LINCS drug repurposing analysis for neutrophil scDEGs

library(Seurat)
library(tidyverse)
library(ggrepel)
library(viridis)
library(pheatmap)

################################################### Fig7B. LINCS drug Volcano Plot
## LINCS
## already pval filter; NES select; 'BRD' filter; keep 'trt_cp' and 'trt_lig'; Drugs in upper case; FDA approved labeled
## upregulated genes --> NES < 0
## downregulated genes --> NES > 0
LINCS_Neu_up_all <- read.csv('Genelist/Druglist_LINCS_Neutrophil_UP_All.csv') # 12532
LINCS_Neu_up_sig <- read.csv('Genelist/Druglist_LINCS_FDAApproved_Neu_noRibo_minSize5_UP_Coumpound.csv') 
LINCS_Neu_up_sig <- LINCS_Neu_up_sig %>% arrange(NES) %>% filter(padj < 0.05, NES < 0, pert_type=='trt_cp', !startsWith(pert_iname,'BRD')) # 23


## top 10 drugs && FDA approved drugs in LINCS analysis
top10_df <- LINCS_Neu_up_sig %>%
  arrange(NES) %>%
  slice_head(n = 10)

fda_df <- LINCS_Neu_up_sig %>%
  filter(FDA == "Approved")

LINCS_Neu_up_sig2 <- bind_rows(top10_df, fda_df) %>% distinct(pert_iname, .keep_all = TRUE)



p1 <- ggplot() + 
            geom_point(data = LINCS_Neu_up_all, aes(x = NES, y = -log10(pval)), color = 'grey') + 
            geom_point(data = LINCS_Neu_up_sig, aes(x = NES, y = -log10(pval)), color = '#5F99AE') + 
            geom_text_repel(data = LINCS_Neu_up_sig2, aes(x = NES, y = -log10(pval), label = pert_iname, color = FDA), size = 8, max.overlaps = 100) + 
            scale_color_manual(values = c("not Approved" = "black", "Approved" = "#8E1616")) +
            ggtitle('LINCS drugs targeting up-regulated scDEGs') +
            theme_classic()

ggsave('Figures/Figure7B_Neutrophil_LINCS_NeuscDEGs_Volcano.pdf', p1, width = 10, height = 10)


################################################### Fig7D. GO for FDA-approved drug leading genes
GO_LINCS_files <- list.files(path = "Genelist", pattern = "^GOBP3_LINCS_", full.names = TRUE)
GO_LINCS_df <- lapply(GO_LINCS_files, function(file){
    drug_name <- sub("\\.csv$", "", sub("^GOBP3_LINCS_", "", basename(file)))
    file_df <- read.csv(file) %>% mutate(Drug = drug_name)
})
GO_LINCS_df_combine <- Reduce(rbind, GO_LINCS_df)
GO_LINCS_df_combine_sig <- GO_LINCS_df_combine %>% filter(P.Value<0.05)


GO_LINCS_df_combine_sig2 <- GO_LINCS_df_combine_sig %>%
  mutate(
    Term = str_replace_all(Term, "_", " "),
    Drug = toupper(Drug),
    logP = -log10(pmax(P.Value, .Machine$double.xmin))
  )

term_order <- GO_LINCS_df_combine_sig2 %>%
  group_by(Drug) %>%
  arrange(P.Value, .by_group = TRUE) %>%
  ungroup() %>%
  pull(Term) %>%
  unique()

GO_LINCS_df_combine_sig2 <- GO_LINCS_df_combine_sig2 %>%
  mutate(
    Term = factor(Term, levels = rev(term_order)),
    Drug = factor(Drug, levels = unique(Drug))
  )

p_GO_LINCS <- ggplot(GO_LINCS_df_combine_sig2, aes(x = Drug, y = Term, fill = logP)) +
  geom_tile(width = 0.95, height = 0.95) +
  scale_fill_viridis_c(
    option = "plasma",
    name = expression(-log[10](Pvalue))
  ) +
  theme_classic(base_size = 12) +
  theme(
    axis.title = element_blank(),
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
    axis.text.y = element_text(size = 9),
    plot.title = element_text(hjust = 0.5)
  ) +
  labs(title = "GO Term Enrichment Across Drugs")

ggsave('Figures/Figure7D_Neutrophil_LINCS_GOAnalysis.pdf', p_GO_LINCS, width = 8, height = 10)

################################################### Fig7F. Heatmap of median AUC score of drugs across Neu subpopulations
## drugs
drugs_up <- LINCS_Neu_up_sig$pert_iname
col_drugs_up <- paste0('LINCS_Neu_',drugs_up)

## avg score
avg_score_up <- neutrophil_LINCS_minSize5_noRibo@meta.data %>% 
                    select(cluster_level2, all_of(col_drugs_up)) %>% 
                    pivot_longer(cols = all_of(col_drugs_up), names_to = 'LINCS', values_to = 'Score') %>% 
                    group_by(cluster_level2, LINCS) %>% 
                    summarise(Median = median(Score), .groups = "drop") %>%
                    pivot_wider(names_from = 'LINCS', values_from = 'Median') %>%
                    data.frame(check.names = FALSE) # avoid name to be revised
rownames(avg_score_up) <- avg_score_up$cluster_level2
colnames(avg_score_up) <- gsub('LINCS_Neu_','',colnames(avg_score_up))
avg_score_up <- avg_score_up[,-1]


## pheatmap
p3 <- pheatmap(t(avg_score_up), scale = 'row', cluster_cols = FALSE, col = colorRampPalette(c("navy", "white", "firebrick3"))(30), treeheight_row = 10)

ggsave('Figures/Figure7F_Neutrophil_LINCS_ScoreUp_Heatmap.pdf', p3, height = 10, width = 6)
