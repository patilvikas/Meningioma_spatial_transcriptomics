suppressPackageStartupMessages({
  library(SingleCellExperiment)
  library(Seurat)
})

seurat_filtered <- readRDS("seurat_bycelltype.rds")

for (type in names(seurat_filtered)){
  expr_CAM <- list()
  TumorSamples <- unique(seurat_filtered[[type]]@meta.data$pt_id)
  for (file in TumorSamples){
    Rawdata <- as.matrix(seurat_filtered@assays$RNA$counts[,which(seurat_filtered$pt_id == file & seurat_filtered$cell_type == type)])
    
    # transform UMI counta into CPM 
    exprCPM <- t(t(Rawdata)/colSums(Rawdata))*1000000
  
    expr_CAM[[file]] <- exprCPM
    
    print(file)
  }
  saveRDS(expr_CAM, paste0("scRNAseq_CPM_",type,".rds"))
}



