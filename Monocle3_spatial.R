library(monocle3)
library(ggplot2)
library(dplyr)
library(Seurat)
library(reshape2)
library(SeuratWrappers)
library(patchwork)


seurat <- readRDS("seurat_spatial_bycelltype_batchintegrated.rds")
seurat_myeloid <- seurat[["myeloid"]]

#convert seurat to monocle object
seurat_myeloid <- JoinLayers(seurat_myeloid)
cds <- as.cell_data_set(seurat_myeloid)

#Preprocessing (includes batch integration by patient ID)
cds <- preprocess_cds(cds, method = "LSI")
cds <- preprocess_cds(cds, method = "PCA")
plot_pc_variance_explained(cds)
cds <- align_cds(cds, preprocess_method = "LSI", alignment_group = "pt_id2") #batch correction by patient ID (not sample ID)
cds <- reduce_dimension(cds, max_components = 3) #adjust the number of dimensions based on the graph
plot_cells(cds, reduction_method = "UMAP", label_cell_groups = F, show_trajectory_graph = T, color_cells_by = "location")
plot_cells(cds, reduction_method = "UMAP", label_cell_groups = F, show_trajectory_graph = T, color_cells_by = "pt_id2")

#now add cluster assignments to get partitions which can be used to filter
cds <- cluster_cells(cds) #tune k to get useful partitions as needed. default 20
plot_cells(cds, reduction_method = "UMAP", label_cell_groups = F, show_trajectory_graph = T, color_cells_by = "partition")

#now learn the graph
cds <- learn_graph(cds, use_partition = T, close_loop = F) 
rowData(cds)$gene_name <- rownames(cds)
rowData(cds)$gene_short_name <- rowData(cds)$gene_name

#subset in this case to partition 1
cds_subset <- cds[, partitions(cds) == 1]


#gene modules that vary along the graph
gt <- graph_test(cds_subset, neighbor_graph="principal_graph", cores=12) 
gt_ts = gt$morans_I[which(gt$q_value < 0.001)]
names(gt_ts) = rownames(gt)[which(gt$q_value < 0.001)]
cds_subset2 <- cds_subset[names(gt_ts),] 
gene_modules <- find_gene_modules(cds_subset2)

plot_cells(cds_subset, 
           genes=gene_modules,
           label_cell_groups = F,
           show_trajectory_graph = F)  




gene_list_by_module <- split(gene_modules$id, gene_modules$module)

seurat_myeloid <- AddModuleScore(seurat_myeloid, features = gene_list_by_module, name = "gene_module")
cols <- grep("^gene_module", colnames(seurat_myeloid@meta.data), value = TRUE)

FeaturePlot(seurat_myeloid, reduction = "umap.rpca", features = cols, raster = F, pt.size = 0.001)
DimPlot(seurat_myeloid, reduction = "umap.rpca", group.by = "location", raster = F)


