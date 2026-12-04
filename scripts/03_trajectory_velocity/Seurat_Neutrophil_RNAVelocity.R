#### combined loom file to Seurat Object

library(velocyto.R)
library(dplyr)
library(Seurat)


source('RNAVelocity_Func_CombineLoom.R')

velocity_dirs <- 'cellranger_scRNA_blood/'
velocity_samples <- list.files(velocity_dirs)

for(f in velocity_samples){
    f_dir <- paste0(velocity_dirs, f, '/velocyto/')
    f_velo <- paste0(f_dir, list.files(f_dir))
    
    # spliced mat
    f_loom <- read.loom.matrices(f_velo, engine = "hdf5r")
    
    # orig.ident
    orig_ident <- f
    orig_ident_spliced <- paste(orig_ident, 'spliced', sep = '_')
    orig_ident_unspliced <- paste(orig_ident, 'unspliced', sep = '_')
    orig_ident_ambiguous <- paste(orig_ident, 'ambiguous', sep = '_')
    
    # subset veloity matrix
    f_intersect_spliced <- VeloMatSubset(f_loom$spliced, neutrophil, orig_ident)
    f_intersect_unspliced <- VeloMatSubset(f_loom$unspliced, neutrophil, orig_ident)
    f_intersect_ambiguous <- VeloMatSubset(f_loom$ambiguous, neutrophil, orig_ident)
    
    assign(orig_ident_spliced, f_intersect_spliced)
    assign(orig_ident_unspliced, f_intersect_unspliced)
    assign(orig_ident_ambiguous, f_intersect_ambiguous)
    
    print(paste('The velocity of sample:',orig_ident, 'cell count is', ncol(f_intersect_spliced)))
}

## append to list for spliced, unspliced and ambiguous, then concatenent
velocity_spliced <- paste0(velocity_samples, "_spliced")
velocity_unspliced <- paste0(velocity_samples, "_unspliced")
velocity_ambiguous <- paste0(velocity_samples, "_ambiguous")
velocity_spliced_list <- do.call(cbind, mget(velocity_spliced)) # mget for list, than combine
velocity_unspliced_list <- do.call(cbind, mget(velocity_unspliced))
velocity_ambiguous_list <- do.call(cbind, mget(velocity_ambiguous))


#----------------------------------------------------------------- integrate to seurat
identical(colnames(velocity_spliced_list), colnames(neutrophil))
identical(colnames(velocity_unspliced_list), colnames(neutrophil))
identical(colnames(velocity_ambiguous_list), colnames(neutrophil))
neutrophil[['spliced']] <- CreateAssayObject(counts = as.matrix(velocity_spliced_list))
neutrophil[['unspliced']] <- CreateAssayObject(counts = as.matrix(velocity_unspliced_list))
neutrophil[['ambiguous']] <- CreateAssayObject(counts = as.matrix(velocity_ambiguous_list))
