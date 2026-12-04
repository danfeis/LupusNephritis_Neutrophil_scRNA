library(Seurat)
library(ggplot2)
library(pheatmap)
library(GenomicFeatures)
library(GenomicRanges)
library(org.Mm.eg.db)
library(edgeR)

############################################################################################################### TPM

#################### 3.1 exon length, 14390 genes
## gene length
gtf <- "Reference/mouse/mm10/refdata-gex-mm10-2020-A/genes/genes.gtf"
txdb <- makeTxDbFromGFF(gtf, format = "gtf")
ex_by_gene <- exonsBy(txdb, by = "gene")
gene_len <- sapply(ex_by_gene, function(gr) {
  sum(width(reduce(gr)))
})
names(gene_len) <- names(ex_by_gene)

## gene symbol convert
entrez <- names(ex_by_gene)
sym <- mapIds(
  org.Mm.eg.db,
  keys = entrez,
  keytype = "ENSEMBL",
  column = "SYMBOL",
  multiVals = "first"   # select the first if multiple
)
keep <- !is.na(sym)
sym_select <- sym[keep]
gene_len_select <- gene_len[keep] # 24364
if(identical(names(sym_select), names(gene_len_select))){
    names(gene_len_select) <- sym_select
}

## count
DefaultAssay(wholeblood_combined) <- "RNA"
pb <- AggregateExpression(
  wholeblood_combined,
  group.by = c("orig.ident"),
  assays = "RNA",
  slot = "counts",
  return.seurat = FALSE
)
mat_counts <- pb$RNA # 18805*12
keep <- rowSums(mat_counts > 0) >= 3 # filter low expressed genes
mat_counts <- mat_counts[keep, ] # 16902
keep2 <- sapply(rownames(mat_counts), function(x) x %in% names(gene_len_select))
mat_counts <- mat_counts[keep2, ] # 14390

# RPKM
obj <- DGEList(counts = mat_counts)
genelen <- gene_len_select[rownames(mat_counts)]
obj$genes <- data.frame(GeneID = rownames(mat_counts), Length = genelen)
obj_rpmk <- rpkm(obj)
lib <- colSums(obj_rpmk)

# TPM
tpm <- t(t(obj_rpmk)/lib)*1000000

# pca
X <- t(tpm)   # rows(groups) * cols(genes)
pca <- prcomp(X, center = TRUE, scale. = TRUE)

# variance explained by PCA
var_explained <- (pca$sdev^2) / sum(pca$sdev^2)
cum_var <- cumsum(var_explained)
names(cum_var) <- paste0('PC',1:12)
barplot(cum_var)

df_pca <- data.frame(
  sample = rownames(pca$x),
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2]
)

p <- ggplot(df_pca, aes(PC1, PC2)) +
  geom_point(size = 2) +
  ggrepel::geom_text_repel(
    aes(label = sample),
    size = 5,
    box.padding = 0.5,
    point.padding = 0.3,
    min.segment.length = 0,
    segment.alpha = 0.6,
    max.overlaps = Inf,
    force = 2,
    seed = 1
  ) +
  labs(x = "PC1", y = "PC2") +
  theme_classic() + 
  ggtitle("PCA for TPM with gene exon length")

ggsave('Images/PCA_Sample_counts_TPM_Exon.pdf', p, width = 10, height = 10)


#################### 3.2 gene_end - gene_start, 14390 genes
gr_gene <- genes(txdb)
gene_span_len <- width(gr_gene)
names(gene_span_len) <- gr_gene$gene_id

## gene symbol convert
entrez <- names(gene_span_len)
sym <- mapIds(
  org.Mm.eg.db,
  keys = entrez,
  keytype = "ENSEMBL",
  column = "SYMBOL",
  multiVals = "first"   # select the first if multiple
)
keep <- !is.na(sym)
sym_select <- sym[keep]
gene_span_len_select <- gene_span_len[keep] # 24364
if(identical(names(sym_select), names(gene_span_len_select))){
    names(gene_span_len_select) <- sym_select
}


## count
DefaultAssay(wholeblood_combined) <- "RNA"
pb <- AggregateExpression(
  wholeblood_combined,
  group.by = c("orig.ident"),
  assays = "RNA",
  slot = "counts",
  return.seurat = FALSE
)
mat_counts <- pb$RNA # 18805*12
keep <- rowSums(mat_counts > 0) >= 3 # filter low expressed genes
mat_counts <- mat_counts[keep, ] # 16902
keep2 <- sapply(rownames(mat_counts), function(x) x %in% names(gene_span_len_select))
mat_counts <- mat_counts[keep2, ] # 14390

# RPKM
obj <- DGEList(counts = mat_counts)
genelen <- gene_span_len_select[rownames(mat_counts)]
obj$genes <- data.frame(GeneID = rownames(mat_counts), Length = genelen)
obj_rpmk <- rpkm(obj)
lib <- colSums(obj_rpmk)

# TPM
tpm <- t(t(obj_rpmk)/lib*1000000)

# pca
X <- t(tpm)   # rows(groups) * cols(genes)
pca <- prcomp(X, center = TRUE, scale. = TRUE)

df_pca <- data.frame(
  sample = rownames(pca$x),
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2]
)

p <- ggplot(df_pca, aes(PC1, PC2)) +
  geom_point(size = 2) +
  ggrepel::geom_text_repel(
    aes(label = sample),
    size = 5,
    box.padding = 0.5,
    point.padding = 0.3,
    min.segment.length = 0,
    segment.alpha = 0.6,
    max.overlaps = Inf,
    force = 2,
    seed = 1
  ) +
  labs(x = "PC1", y = "PC2") +
  theme_classic() + 
  ggtitle("PCA for TPM with full gene length")

ggsave('Images/PCA_Sample_counts_TPM_Fulllength.pdf', p, width = 10, height = 10)


#################### 3.3 exon length, hvg 2000 genes
## gene symbol convert
entrez <- names(ex_by_gene)
sym <- mapIds(
  org.Mm.eg.db,
  keys = entrez,
  keytype = "ENSEMBL",
  column = "SYMBOL",
  multiVals = "first"   # select the first if multiple
)
keep <- !is.na(sym)
sym_select <- sym[keep]
gene_len_select <- gene_len[keep] # 24364
if(identical(names(sym_select), names(gene_len_select))){
    names(gene_len_select) <- sym_select
}

## count
DefaultAssay(wholeblood_combined) <- "RNA"
pb <- AggregateExpression(
  wholeblood_combined,
  group.by = c("orig.ident"),
  assays = "RNA",
  slot = "counts",
  return.seurat = FALSE
)
mat_counts <- pb$RNA # 18805*12
keep <- rowSums(mat_counts > 0) >= 3 # filter low expressed genes
mat_counts <- mat_counts[keep, ] # 16902
keep2 <- sapply(rownames(mat_counts), function(x) x %in% names(gene_len_select))
mat_counts <- mat_counts[keep2, ] # 14390

# RPKM
obj <- DGEList(counts = mat_counts)
genelen <- gene_len_select[rownames(mat_counts)]
obj$genes <- data.frame(GeneID = rownames(mat_counts), Length = genelen)
obj_rpmk <- rpkm(obj)
lib <- colSums(obj_rpmk)

# TPM
tpm <- t(t(obj_rpmk)/lib)*1000000

# hvg 2000
vars <- apply(tpm, 1, var)
top_genes <- names(sort(vars, decreasing = TRUE))[1:2000]

# pca
X <- t(tpm[top_genes,])   # rows(groups) * cols(genes)
pca <- prcomp(X, center = TRUE, scale. = TRUE)

df_pca <- data.frame(
  sample = rownames(pca$x),
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2]
)

p <- ggplot(df_pca, aes(PC1, PC2)) +
  geom_point(size = 2) +
  ggrepel::geom_text_repel(
    aes(label = sample),
    size = 5,
    box.padding = 0.5,
    point.padding = 0.3,
    min.segment.length = 0,
    segment.alpha = 0.6,
    max.overlaps = Inf,
    force = 2,
    seed = 1
  ) +
  labs(x = "PC1", y = "PC2") +
  theme_classic() + 
  ggtitle("PCA for TPM with hvg2000 gene exon length")

ggsave('Images/PCA_Sample_counts_TPM_hvg2000_Exon.pdf', p, width = 10, height = 10)


#################### 3.4 gene_end - gene_start, hvg 2000 genes
gr_gene <- genes(txdb)
gene_span_len <- width(gr_gene)
names(gene_span_len) <- gr_gene$gene_id

## gene symbol convert
entrez <- names(gene_span_len)
sym <- mapIds(
  org.Mm.eg.db,
  keys = entrez,
  keytype = "ENSEMBL",
  column = "SYMBOL",
  multiVals = "first"   # select the first if multiple
)
keep <- !is.na(sym)
sym_select <- sym[keep]
gene_span_len_select <- gene_span_len[keep] # 24364
if(identical(names(sym_select), names(gene_span_len_select))){
    names(gene_span_len_select) <- sym_select
}


## count
DefaultAssay(wholeblood_combined) <- "RNA"
pb <- AggregateExpression(
  wholeblood_combined,
  group.by = c("orig.ident"),
  assays = "RNA",
  slot = "counts",
  return.seurat = FALSE
)
mat_counts <- pb$RNA # 18805*12
keep <- rowSums(mat_counts > 0) >= 3 # filter low expressed genes
mat_counts <- mat_counts[keep, ] # 16902
keep2 <- sapply(rownames(mat_counts), function(x) x %in% names(gene_span_len_select))
mat_counts <- mat_counts[keep2, ] # 14390

# RPKM
obj <- DGEList(counts = mat_counts)
genelen <- gene_span_len_select[rownames(mat_counts)]
obj$genes <- data.frame(GeneID = rownames(mat_counts), Length = genelen)
obj_rpmk <- rpkm(obj)
lib <- colSums(obj_rpmk)

# TPM
tpm <- t(t(obj_rpmk)/lib*1000000)

# hvg 2000
vars <- apply(tpm, 1, var)
top_genes <- names(sort(vars, decreasing = TRUE))[1:2000]
top_genes <- top_genes[!startsWith(top_genes, 'Rp')]

# pca
X <- t(tpm[top_genes,])   # rows(groups) * cols(genes)
pca <- prcomp(X, center = TRUE, scale. = TRUE)

df_pca <- data.frame(
  sample = rownames(pca$x),
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2]
)

p <- ggplot(df_pca, aes(PC1, PC2)) +
  geom_point(size = 2) +
  ggrepel::geom_text_repel(
    aes(label = sample),
    size = 5,
    box.padding = 0.5,
    point.padding = 0.3,
    min.segment.length = 0,
    segment.alpha = 0.6,
    max.overlaps = Inf,
    force = 2,
    seed = 1
  ) +
  labs(x = "PC1", y = "PC2") +
  theme_classic() + 
  ggtitle("PCA for TPM with hvg2000 full gene length")

ggsave('Images/PCA_Sample_counts_TPM_hvg2000_Fulllength.pdf', p, width = 10, height = 10)
