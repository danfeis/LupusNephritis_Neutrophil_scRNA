#### functions of combining loom files from velocity

SeuratObjBarcode <- function(seuratobj, orig_ident){
#  '''
#  get barcode of seurat object to subset barcode from velocity
#  @input: SeuratObj and sample orig.ident
#  @output: SeuratObj barcode of the sample
#  '''
  seuratobj_meta <- seuratobj@meta.data %>% filter(orig.ident==orig_ident)
  seuratobj_barcode_colname <- rownames(seuratobj_meta)
  seuratobj_barcode <- unname(sapply(seuratobj_barcode_colname, function(x){strsplit(x, '-')[[1]][1]}))
  
  return(list(barcode_colname = seuratobj_barcode_colname,
              barcode = seuratobj_barcode))
}

VelocityBarcode <- function(velo_mat){
#  '''
#  get barcode and modify to match seurat object
#  @input: matrix of velocity
#  @output: Velocity barcode of the sample
#  '''
  velo_barcode <- sapply(colnames(velo_mat), function(x) strsplit(x, ':')[[1]][2])
  velo_barcode <- unname(gsub('x', '', velo_barcode))
  
  return(velo_barcode)
}

BarcodeMatching <- function(velo_mat, velo_barcode, seuratobj_barcode, seuratobj_colname){
#  '''
#  subset velocity matrix with barcodes of Seurat Object
#  @input: matrix of velocity, either spliced, unspliced and ambiguous matrix
#  @output: matrix of velocity, subset of intersection of barcodes of Seurat Object
#  '''
  barcode_intersect <- match(seuratobj_barcode, velo_barcode)
  velo_mat_intersect <- velo_mat[,barcode_intersect]
  
  colnames(velo_mat_intersect) <- seuratobj_colname
  
  return(velo_mat_intersect)
}

GeneMatching <- function(velo_mat, velo_gene, seuratobj_gene){
#  '''
#  subset velocity matrix with genes of Seurat Object
#  @input: matrix of velocity, either spliced, unspliced and ambiguous matrix
#  @output: matrix of velocity, subset of intersection of genes of Seurat Object
#  '''
  gene_intersect <- intersect(seuratobj_gene, velo_gene)
  velo_mat_intersect <- velo_mat[gene_intersect,]
  
  return(velo_mat_intersect)
}

VeloMatSubset <- function(velo_mat, seuratobj, orig_ident){
#  '''
#  subset and sort barcode and gene of velocity matrix by matching to seurat object
#  @input: velo_mat, matrix of velocity, either spliced, unspliced and ambiguous matrix
#          seuratobj and orig_ident sample
#  @output: subset of matrix of velocity by intersecting with barcodes of Seurat Object
#  '''

  # barcode
  velo_barcode <- VelocityBarcode(velo_mat)
  seuratobj_barcode <- SeuratObjBarcode(seuratobj, orig_ident)
  velo_subset <- BarcodeMatching(velo_mat, velo_barcode, seuratobj_barcode$barcode, seuratobj_barcode$barcode_colname)
  
  # gene
  velo_gene <- rownames(velo_mat)
  seuratobj_gene <- rownames(seuratobj@assays$RNA@counts)
  velo_subset <- GeneMatching(velo_subset, velo_gene, seuratobj_gene)
  
  return(velo_subset)
}

