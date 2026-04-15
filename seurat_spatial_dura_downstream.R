###IN THIS CODE, SELECT CASES WITH BOTH TUMOUR AND DURA AVAILBLE
####CAN BATCH CORRECT PER PATIENT GIVEN MULTIPLE DIFFERENT SAMPLES PER PATIENT

library(ggplot2)
library(dplyr)
library(Seurat)
library(reshape2)
library(hdf5r)
library(scDblFinder)

options(future.globals.maxSize = 100 * 1024^3)

########################################################################################
####for each cell type, batch-integrate by patient ID 
########################################################################################
seurat_spatial_filtered <- readRDS("seurat_spatial.rds")


seurat_spatial_celltype <- list()
for (cell in unique(seurat_spatial_filtered$cell_type)){
  cat("starting ", cell, "\n")
  #pre-batch correction
  seurat_spatial_celltype[[cell]] <- seurat_spatial_filtered[,which(seurat_spatial_filtered$cell_type == cell)]
  seurat_spatial_celltype[[cell]] <- NormalizeData(object = seurat_spatial_celltype[[cell]], normalization.method = "LogNormalize")
  seurat_spatial_celltype[[cell]] <- FindVariableFeatures(object = seurat_spatial_celltype[[cell]])
  seurat_spatial_celltype[[cell]] <- ScaleData(object = seurat_spatial_celltype[[cell]])
  seurat_spatial_celltype[[cell]] <- RunPCA(object = seurat_spatial_celltype[[cell]], npcs = 10) 
  seurat_spatial_celltype[[cell]] <- FindNeighbors(object = seurat_spatial_celltype[[cell]], dims = 1:10) #choose number of dims based on elbow plot
  seurat_spatial_celltype[[cell]] <- FindClusters(object = seurat_spatial_celltype[[cell]], resolution = 0.4)
  seurat_spatial_celltype[[cell]] <- RunUMAP(seurat_spatial_celltype[[cell]], dims = 1:10)

  #now  batch correcting by sample ID
  seurat_spatial_celltype[[cell]][["RNA"]] <- split(seurat_spatial_celltype[[cell]][["RNA"]], f = seurat_spatial_celltype[[cell]]$pt_id2)
  seurat_spatial_celltype[[cell]] <- IntegrateLayers(
    object = seurat_spatial_celltype[[cell]], method = RPCAIntegration,
    orig.reduction = "pca", new.reduction = "RPCA",
    verbose = TRUE
  )
  
  seurat_spatial_celltype[[cell]] <- FindNeighbors(seurat_spatial_celltype[[cell]], reduction = "RPCA", dims = 1:10)
  seurat_spatial_celltype[[cell]] <- FindClusters(seurat_spatial_celltype[[cell]], resolution = 0.2, cluster.name = "RPCA_clusters")
  seurat_spatial_celltype[[cell]] <- RunUMAP(seurat_spatial_celltype[[cell]], reduction = "RPCA", dims = 1:10, reduction.name = "umap.rpca")
}  


###stacked barplot of cell proportions by location and by pt_id
df <- data.frame(cell = seurat_spatial_filtered$cell_type, location = seurat_spatial_filtered$location, id = as.factor(seurat_spatial_filtered$pt_id2))


# Calculate the proportions
df_proportions <- df %>%
  group_by(location, cell) %>%
  tally() %>%
  group_by(location) %>%
  mutate(proportion = n / sum(n)) %>%
  ungroup()

df_proportions$location <- factor(df_proportions$location)


# Create the summary stacked barplot 
ggplot(df_proportions2, aes(x = location, y = proportion, fill = cell)) +
  geom_bar(stat = "identity", position = "stack") +
  theme_minimal() +
  labs(title = "Cell Type Proportions Stratified by Location",
       x = "Location",
       y = "Proportion")# +


