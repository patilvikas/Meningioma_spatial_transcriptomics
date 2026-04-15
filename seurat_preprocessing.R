library(ggplot2)
library(dplyr)
library(Seurat)
library(reshape2)
library(scDblFinder)
library(BiocParallel)

options(future.globals.maxSize = 9999999999999999999999999999999)


ids <- list.files("Data/Cellranger_out/")

#read in cellranger data (raw)
d10x.data <- lapply(ids, function(i){
  d10x <- Read10X_h5(paste0("Data/CellRanger_out/",i,"/raw_feature_bc_matrix.h5"))
  colnames(d10x) <- paste(i,sapply(strsplit(colnames(d10x),split="-"),'[[',1L),sep="_")
  d10x
})
names(d10x.data) <- ids
# Find the common rownames across all elements in d10x.data
common_rownames <- Reduce(intersect, lapply(d10x.data, rownames))
# Subset each element of d10x.data by the common rownames
d10x.data_subset <- lapply(d10x.data, function(x) x[common_rownames, , drop = FALSE])
# Now bind the columns
data_subset1 <- do.call("cbind", d10x.data_subset)

rm(d10x.data_subset, d10x.data)
gc()


#create seurat object and filter 
seurat_filtered <- CreateSeuratObject(
  data_subset1,
  min.cells = 0,
  min.features = 1000,
  names.field = 2,
  names.delim = "_")


#filter by mitochondrial genes 
seurat_filtered <- PercentageFeatureSet(seurat_filtered, "^MT-", col.name = "percent_mito")
seurat_filtered <- subset(seurat_filtered, subset = percent_mito < 3)
FeatureScatter(seurat_filtered, "nCount_RNA", "nFeature_RNA", group.by = "orig.ident", pt.size = 0.5, raster = F)


#find doublets and remove
sce <- scDblFinder(seurat_filtered@assays$RNA$counts, samples=seurat_filtered$pt_id, clusters = TRUE)
doublets <- colnames(sce)[sce$scDblFinder.class == "doublet"]

seurat_filtered <- seurat_filtered[,-which(colnames(seurat_filtered) %in% doublets)]


#normalize, cluster etc
seurat_filtered <- NormalizeData(object = seurat_filtered, normalization.method = "LogNormalize")
seurat_filtered <- FindVariableFeatures(object = seurat_filtered)
seurat_filtered <- ScaleData(object = seurat_filtered)
seurat_filtered <- RunPCA(object = seurat_filtered, npcs = 30) #memory-intensive with 100PCs can use 50 loadings instead
ElbowPlot(seurat_filtered, ndims = 30)

seurat_filtered <- FindNeighbors(object = seurat_filtered, dims = 1:10) #choose number of dims based on elbow plot
seurat_filtered <- FindClusters(object = seurat_filtered, resolution = 0.4)
seurat_filtered <- RunUMAP(seurat_filtered, dims = 1:10)



