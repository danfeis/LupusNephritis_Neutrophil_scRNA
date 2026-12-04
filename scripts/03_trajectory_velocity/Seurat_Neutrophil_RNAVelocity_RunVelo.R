## RNA Velocity plot
## Run R velocity to combined neutrophil Object


library(Seurat)
library(velocyto.R)
library(SeuratWrappers)
library(ggplot2)
library(gridGraphics)
library(ggplotify)
library(RhpcBLASctl)

## set BLAS and OpenMP num=1 to avoid conflict
blas_set_num_threads(1)
omp_set_num_threads(1)
blas_get_num_procs()

neutrophil <- RunVelocity(object = neutrophil, deltaT = 1, kCells = 25, fit.quantile = 0.02, ncores = 16)

my_color_neutrophil <- c('#f8eea4','#ecd416', ## Imm_G1, C0/C1
'#a8d1d1','#4d9393', ## Imm_G2, C2/C3
'#d66b78','#982a37', ## Mat_G3, C4/C5
'#c1c3e4', '#7b7fc4', # Mat_G4, C6/C7
'#c3c3c3','#6643B5','#0E46A3','#27548A', # C8-C11
'#2e3268', '#627a9d') ## Mat_G4, C12/C13
names(my_color_neutrophil) <- levels(neutrophil)
cell.colors <- my_color_neutrophil[Idents(neutrophil)]
names(cell.colors) <- colnames(neutrophil)


p <- show.velocity.on.embedding.cor(emb = Embeddings(object = neutrophil, reduction = "umap"), 
                               vel = Tool(object = neutrophil, slot = "RunVelocity"), 
                               n = 200, 
                               scale = "sqrt", 
                               cell.colors = ac(x = cell.colors, alpha = 0.5), 
                               cex = 1.2, 
                               arrow.scale = 3, 
                               show.grid.flow = TRUE, 
                               min.grid.cell.mass = 1.0, 
                               grid.n = 30, 
                               arrow.lwd = 1.5, 
                               do.par = FALSE, 
                               cell.border.alpha = 0.1)


## velo to ggplot
GrabGrob <- function(){
  grid.echo()
  grid.grab()
}
p_velo <- GrabGrob()
p_velo <- as.ggplot(p_velo)

ggsave('../Images/Neutrophil_RNAVelocity.pdf', p_velo, width = 10, height =10)
ggsave('../Images/Neutrophil_RNAVelocity.png', p_velo, width = 10, height =10)
