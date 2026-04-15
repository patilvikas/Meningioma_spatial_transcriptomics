library(Seurat)
library(SeuratData)
library(harmony)
library(ggplot2)
library(dplyr)
library(patchwork)
library(arrow)
library(SeuratWrappers)
library(Banksy)
library(spacexr)
library(schard)


####################################################################################################################
###INITIALIZE OBJECTS
##############################################################################################################


bin2cell_list <- list()
for (i in ids){
  cat("Loading ",i,"\n")
  bin2cell_list[[i]] <- schard::h5ad2seurat_spatial(paste0(i,'/stardist/b2c.h5ad'))
}

#normalize, find variable, scale
bin2cell_list <- lapply(bin2cell_list,NormalizeData)
bin2cell_list <- lapply(bin2cell_list,FindVariableFeatures)
bin2cell_list <- lapply(bin2cell_list,ScaleData)


##use single cell RNA reference to label the cell types 
ref <- readRDS("seurat_filtered.rds")
Idents(ref) <- "cell_type"
counts <- ref[["RNA"]]$counts
cell_label <- ref$cell_type
cell_label[which(cell_label == "T/NK cells")] = "T cells"
cluster <- as.factor(cell_label)
nUMI <- ref$nCount_RNA
cluster <- droplevels(cluster)
# create the RCTD reference object
reference <- Reference(counts, cluster, nUMI)

for (a in names(bin2cell_list)){
  counts_hd <- round(bin2cell_list[[a]]@assays$Spatial$counts)
  
  cells_hd <- colnames(counts_hd)
  coords <- GetTissueCoordinates(bin2cell_list[[a]])[cells_hd, 1:2]

  # create the RCTD query object
  query <- SpatialRNA(coords, counts_hd, colSums(counts_hd))
  
  # run RCTD
  RCTD <- create.RCTD(query, reference, max_cores = 16, UMI_min_sigma = 100)
  RCTD <- run.RCTD(RCTD, doublet_mode = "doublet")
  # add results back to Seurat object
  bin2cell_list[[a]] <- AddMetaData(bin2cell_list[[a]], metadata = RCTD@results$results_df)
}


