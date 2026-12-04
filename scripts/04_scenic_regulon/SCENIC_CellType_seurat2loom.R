## whole blood seurat obj to loom format

library(Seurat)
library(SeuratDisk)
library(future)
library(future.apply)

################################################ Seurat to .loom file
## 2000 genes
## this will lose a lot of connections of TF and targets as all TF and targets could only be found in these 2000 hvg genes
# loomfile <- as.loom(wholeblood_combined, filename = 'Result/wholeblood_combined.loom')
# loomfile
# loomfile$close_all() # loom file

## all genes, for each cell type
DefaultAssay(wholeblood_combined) <- 'RNA'

## each celltype
celltype_list <- levels(wholeblood_combined)
celltype_loom_filename <- paste0('Result/Wholeblood_',celltype_list,'.loom')
celltype_loom_filename <- gsub("\\+", "_", celltype_loom_filename)
n <- length(celltype_list)


## multiple cores in parallel
dir.create("Result", showWarnings = FALSE, recursive = TRUE)
plan(multisession, workers = 16)
options(future.globals.maxSize = 50 * 1024^3) 

future_lapply(seq_along(celltype_list), future.seed = TRUE, function(i) {
  
  ct <- celltype_list[i]
  ct_filename <- celltype_loom_filename[i]
  
  message("Processing loom file for cell type: ", ct)
  
  obj_subset <- subset(wholeblood_combined, ident = ct)
  
  loomfile <- as.loom(obj_subset, filename = ct_filename)
  loomfile$close_all()
  
  return(
    data.frame(
      celltype = ct,
      filename = ct_filename,
      ncell = ncol(obj_subset),
      ngene = nrow(obj_subset)
    )
  )
})


for(i in 1:n){ 
    ## celltype 
    ct <- celltype_list[i] 
    ct_filename <- celltype_loom_filename[i] 
    
    message("Processing loom file for cell type: ", ct) 
    
    ## seurat obj-->loom 
    obj_subset <- subset(wholeblood_combined, ident = ct) 

    loomfile <- as.loom(obj_subset, filename = ct_filename) # save 'data' slot 
    loomfile 
    loomfile$close_all() # loom file 
}