library(Seurat)
library(AUCell)
load("genesets_aucellobjects_all.rda", verbose = T)

aucell.label <- function(aucell,seurat,type){
  auc <- aucell@assays@data$AUC
  for(i in 1:nrow(auc)){
    name <- paste0("aucell_",type,"_",rownames(auc)[i])
    seurat <- AddMetaData(seurat, auc[i,], col.name = name)
  }
  return(seurat)
}


thefunction <- function(bin2cell_tmp,i){
  
  #read in CCC object, include only colnames in bin2cell object which are present in CCC object
  ccc_all <- read.csv(paste0("Cellnest/",i,"/CellNEST_",i,"_top20percent.csv"))
  ids <- unique(c(ccc_all$from_cell, ccc_all$to_cell))
  colnames(bin2cell_tmp) <- paste0("cell_",colnames(bin2cell_tmp))
  bin2cell_tmp2 <- bin2cell_tmp[,which(colnames(bin2cell_tmp) %in% ids)]
  
  ##add AUCell MP scores
  aucell_myeloid <- AUCell_run(bin2cell_tmp2@assays$Spatial$counts,genesets_myeloid[-1])
  bin2cell_tmp2 <- aucell.label(aucell_myeloid,bin2cell_tmp2,"myeloid")
  myeloid_features <- grep("^aucell_myeloid", colnames(bin2cell_tmp2@meta.data), value = TRUE)
  
  aucell_neoplastic <- AUCell_run(bin2cell_tmp2@assays$Spatial$counts,genesets_neoplastic)
  bin2cell_tmp2 <- aucell.label(aucell_neoplastic,bin2cell_tmp2,"neoplastic")
  neoplastic_features <- grep("^aucell_neoplastic", colnames(bin2cell_tmp2@meta.data), value = TRUE)
  
  ##initialize cell type matrices
  neoplastic_from <- paste0(neoplastic_features, "_from")
  neoplastic_to <- paste0(neoplastic_features, "_to")
  myeloid_from <- paste0(myeloid_features, "_from")
  myeloid_to <- paste0(myeloid_features, "_to")
  
  from_cells <- colnames(bin2cell_tmp2)[colnames(bin2cell_tmp2) %in% ccc_all$from_cell]
  to_cells   <- colnames(bin2cell_tmp2)[colnames(bin2cell_tmp2) %in% ccc_all$to_cell]
  
  #initialize columns
  ccc_all$cell_type_to <- NA
  ccc_all$cell_type_from <- NA
  ccc_all[neoplastic_to] <- NA
  ccc_all[neoplastic_from] <- NA
  ccc_all[myeloid_to] <- NA
  ccc_all[myeloid_from] <- NA
  
  ##map FROM cells
  cat("mapping from cells \n")
  for (cell in from_cells) {
    rows <- which(ccc_all$from_cell == cell)
    # Cell type
    ccc_all$cell_type_from[rows] <- as.character(bin2cell_tmp2@meta.data[cell, "first_type"])
    # Neoplastic
    ccc_all[rows, neoplastic_from] <- bin2cell_tmp2@meta.data[cell, neoplastic_features]
    # Myeloid
    ccc_all[rows, myeloid_from] <- bin2cell_tmp2@meta.data[cell, myeloid_features]
  }
  
  ##map TO cells
  cat("mapping to cells \n")
  for (cell in to_cells) {
    rows <- which(ccc_all$to_cell == cell)
    ccc_all$cell_type_to[rows] <- as.character(bin2cell_tmp2@meta.data[cell, "first_type"])
    ccc_all[rows, neoplastic_to] <- bin2cell_tmp2@meta.data[cell, neoplastic_features]
    ccc_all[rows, myeloid_to] <- bin2cell_tmp2@meta.data[cell, myeloid_features]
  }
  
  
  return(ccc_all)
}



ccc_all <- list()
for(i in names(bin2cell_list)){
    cat("starting ",i,"\n")
    bin2cell_tmp <- bin2cell_list[[i]][,bin2cell_list[[i]]$spot_class == "singlet"]
    
    ccc_all[[i]] <- thefunction(bin2cell_tmp,i)
    
    saveRDS(ccc_all[[i]], file = paste0("Cellnest/outs_top20percent/ccc_20percent_",i,".rds"))
    
    rm(bin2cell_tmp)
    gc()
}

  
##combine into single object
files <- list.files("Cellnest/outs_top20percent/")
ccc_all <- list()
for (i in 1:length(files)){
  ccc_all[[i]] <- readRDS(paste0("Cellnest/outs_top20percent/",files[i]))
}
names <- gsub("ccc_top20percent_","",files)
names <- gsub(".rds","",names)
names(ccc_all) <- names
  
saveRDS(ccc_all, file = "Cellnest/ccc_top20percent.rds")


