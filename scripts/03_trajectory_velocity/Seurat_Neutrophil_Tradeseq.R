## Gene DE analysis for pseudotime with slingshot+trade-seq

library(Seurat)
library(SingleCellExperiment)
library(slingshot)
library(pheatmap)
library(tradeSeq)
library(BiocParallel)
library(viridis)
library(grid)
library(cowplot)
library(rtracklayer)


library(RhpcBLASctl)
blas_set_num_threads(1)
omp_set_num_threads(1)

Sys.setenv(OMP_NUM_THREADS = 1)
Sys.setenv(MKL_NUM_THREADS = 1)
Sys.setenv(OPENBLAS_NUM_THREADS = 1)


################################################ 1. tradeseq, genes within-lineage
## select hvg counts for knots for time saving
top_hvg <- VariableFeatures(neutrophil) # top 3000
mat_hvg <- counts(sce)[top_hvg, ]

# 1. evaluate the number of knots
# bp_param <- MulticoreParam(workers = 16) # cores
# icMat <- evaluateK(counts = mat_hvg, sds = SlingshotDataSet(sce), k = 3:8, parallel = TRUE, BPPARAM = bp_param)

ic_matrix <- as.matrix(icMat)
k_values <- as.numeric(sub("k: ", "", colnames(ic_matrix)))

# --- 1. Deviation from genewise average AIC ---
# rowmeans for each gene (each row) and compute diff with mean
row_means <- rowMeans(ic_matrix)
dev_mat <- ic_matrix - row_means

df_dev <- as.data.frame(dev_mat) %>%
  mutate(gene = row_number()) %>%
  pivot_longer(-gene, names_to = "K", values_to = "Deviation") %>%
  mutate(K = as.numeric(sub("k: ", "", K)))

p1 <- ggplot(df_dev, aes(x = factor(K), y = Deviation)) +
  geom_boxplot(outlier.size = 0.5) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "red") +
  labs(x = "Number of knots", y = "Deviation from genewise average AIC") +
  theme_bw()

# --- 2. AIC ---
avg_aic <- colMeans(ic_matrix)
df_avg <- data.frame(K = k_values, Average_AIC = avg_aic)

p2 <- ggplot(df_avg, aes(x = K, y = Average_AIC)) +
  geom_line() +
  geom_point(shape = 21, fill = "white", size = 2) +
  labs(x = "Number of knots", y = "Average AIC") +
  theme_bw()

# --- 3. Relative AIC ---
# scaling AIC to [0, 1] interval, (AIC / max(AIC))
# choose knots=6/7 as relative AIC decrease less than 0.001 from knot=7 to knot=8
rel_aic <- avg_aic / max(avg_aic)
df_rel <- data.frame(K = k_values, Relative_AIC = rel_aic)

p3 <- ggplot(df_rel, aes(x = K, y = Relative_AIC)) +
  geom_line() +
  geom_point(shape = 21, fill = "white", size = 2) +
  labs(x = "Number of knots", y = "Relative AIC") +
  theme_bw()

p <- p1 + p2 + p3


################################################ 2. GLM model
sce_gam <- fitGAM(
  counts = mat_hvg,
  sds = SlingshotDataSet(sce),
  nknots = 6,
  verbose = TRUE,
  parallel = TRUE, 
  BPPARAM = bp_param
)

table(rowData(sce_gam)$tradeSeq$converged) ## 3000 TRUE

################################################ 3. within lineage comparison

## uses a Wald test to assess the null hypothesis that 
## the average expression at the starting point of the smoother (progenitor population) is equal to 
## the average expression at the end point of the smoother (differentiated population).
## filter significant genes with fdr
startRes <- startVsEndTest(sce_gam)

## filter 1. filter:adjust with fdr
fdr <- p.adjust(startRes$pvalue)
startRes_sig <- startRes %>% mutate(fdr = fdr) %>% filter(fdr<0.05) %>% arrange(pvalue) # 988

## filter 2. PCG
## extract pcg from mm10 gtf file
gtf_file <- 'Reference/mouse/mm10/refdata-gex-mm10-2020-A/genes/genes.gtf'
gtf <- import(gtf_file)
pcg <- gtf[gtf$type == "gene" & gtf$gene_type == "protein_coding"] # protein coding genes: 21700
pcg_symbol <- pcg %>% data.frame() %>% select(gene_id, gene_name)
pcg_ind <- rownames(startRes_sig) %in% pcg_symbol$gene_name
startRes_sig_pcg <- startRes_sig[pcg_ind,] # 965

## filter 3. remove Rpl/Rps
to_remove <- grep("^Rpl|^Rps|mt-", rownames(startRes_sig_pcg), ignore.case = TRUE)
startRes_sig_filtered <- startRes_sig_pcg[-to_remove, ] # 886

################################################ 4.Between-lineage comparisons
endRes_pairwise <- diffEndTest(sce_gam, pairwise = TRUE)
## lineage 1 and lineage 2
l1_vs_l2_end <- endRes_pairwise %>% select(waldStat_1vs2, pvalue_1vs2)
fdr <- p.adjust(l1_vs_l2_end$pvalue_1vs2, method = "fdr")
l1_vs_l2_sig <- l1_vs_l2_end %>% mutate(fdr = fdr) %>% filter(fdr<0.05) %>% arrange(pvalue_1vs2, desc(waldStat_1vs2))
l1_vs_l2_sig  # 434

## Look for genes whose curves have inconsistent shapes throughout development (not just at the endpoint).
patternRes_pairwise <- patternTest(sce_gam, pairwise = TRUE)
l1_vs_l2_pattern <- patternRes_pairwise %>% select(waldStat_1vs2, pvalue_1vs2)
fdr <- p.adjust(l1_vs_l2_pattern$pvalue_1vs2, method = "fdr")
l1_vs_l2_pattern_sig <- l1_vs_l2_pattern %>% mutate(fdr = fdr) %>% filter(fdr<0.05) %>% arrange(pvalue_1vs2, desc(waldStat_1vs2))
l1_vs_l2_pattern_sig # 788
