##generate a neighborhood of predefined size for each myeloid cell
## take all neoplastic cells in that neighborhood and average their expression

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
library(distances)
library(readbitmap)
library(FNN)
library(patchwork)
library(scCustomize)
library(ggpubr)
library(gridExtra)
library(AUCell)
library(RANN)

# needs to be set for large dataset analysis
options(future.globals.maxSize = 1e11)

distance <- as.numeric(commandArgs(trailing = T))


source("R_Codes/custom_distance_functions.R")
source("R_Codes/utilities_bin2cell_receptorligand_distances.R")

geneset <- genesets_myeloid[-1]
names(geneset) <- c("cycling","IFN","EMT","TNF","JAK","MYC")


for(i in names(bin2cell_list)){
  cat("starting ",i,"\n")
  bin2cell_tmp <- bin2cell_list[[i]][,bin2cell_list[[i]]$spot_class == "singlet"]
  out <- full_monty_optimized(bin2cell_tmp, geneset, distance)
  saveRDS(out, file = paste0(dir,"/output_",i,".rds"))
  rm(bin2cell_tmp, out)
  gc()
}
rm(bin2cell_list)
gc()
