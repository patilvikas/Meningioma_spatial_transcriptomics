library(reticulate)
library(Rmagic)
library(scATOMIC)
library(plyr)
library(dplyr)
library(data.table)
library(randomForest)
library(caret)
library(parallel)
library(reticulate)
library(Rmagic)
library(Matrix)
library(Seurat)
library(agrmt)
library(cutoff.scATOMIC)
library(copykat)
library(ggplot2)


##loop over each patient ID
for (id in unique(seurat_spatial$pt_id)){
  cat("starting sample ",id,"\n")
  seurat_sub <- seurat_spatial[,which(seurat_spatial$pt_id == id)]
  sparse_matrix <- seurat_sub@assays$RNA$counts
  cell_predictions <- run_scATOMIC(sparse_matrix)
  results <- create_summary_matrix(prediction_list = cell_predictions, use_CNVs = F, modify_results = T, mc.cores = 16, raw_counts = sparse_matrix, min_prop = 0.5)
  saveRDS(results, file = paste0("scatomic_out_",id,".rds"))
}



##join the all together
rds_files <- list.files("")
data_list <- list()

# Loop through each .rds file and read it into R
for (file in rds_files) {
  data <- readRDS(file)  # Read the RDS file
  data_list[[length(data_list) + 1]] <- data  # Store the data in the list
}

# Combine all the data frames in the list into one using rbind
common_columns <- Reduce(intersect, lapply(data_list, colnames))
data_list <- lapply(data_list, function(df) {
  df[,common_columns]  # Keep only the columns that are in common
})
combined_data <- do.call(rbind, data_list)
combined_data <- combined_data[colnames(seurat_spatial),]
