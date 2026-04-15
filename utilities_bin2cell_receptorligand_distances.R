

source("~/Documents/Research/Meningioma/Visium/R_Codes/custom_distance_functions.R")


# Optimized full_monty function
full_monty_optimized <- function(bin2cell_list, geneset, distance) {
  bin2cell_myeloid <- bin2cell_list[, bin2cell_list$first_type == "myeloid"]
  bin2cell_neoplastic <- bin2cell_list[, bin2cell_list$first_type == "neoplastic"]
  
  # Run AUCell on myeloid cells
  test <- AUCell_run(bin2cell_myeloid@assays$Spatial$counts, geneset)
  mdata <- t(test@assays@data$AUC)
  bin2cell_myeloid <- AddMetaData(bin2cell_myeloid, metadata = mdata)
  
  # Get coordinates of myeloid cells (scaled by 2 µm)
  myeloid_coords <- cbind(bin2cell_myeloid$array_row * 2, bin2cell_myeloid$array_col * 2)
  
  # Find all neighbors for all myeloid cells in one call
  neighbor_indices <- get_neighbours_fast(bin2cell_neoplastic, myeloid_coords, distance)
  
  # Filter out myeloid cells with no valid neighbors (those with length(valid_neighbors) == 0)
  valid_rows <- sapply(1:nrow(neighbor_indices), function(i) {
    neighbor_ids <- neighbor_indices[i, ][neighbor_indices[i, ] != 0]
    # Return TRUE for myeloid cells that have valid neighbors (more than 1)
    return(length(neighbor_ids) > 0)
  })
  
  neighbor_indices <- neighbor_indices[valid_rows,]
  
  # Extract myeloid metadata
  myeloid_mps <- bin2cell_myeloid@meta.data[valid_rows, c("cycling", "IFN", "EMT", "TNF", "JAK", "MYC")]
  
  # Get the expression data for neoplastic cells
  neoplastic_expr_data <- bin2cell_neoplastic@assays$Spatial$data
  
  # Efficiently calculate the mean expression of neoplastic cells for each myeloid cell
  mean_expr_matrix <- matrix(NA, nrow = nrow(bin2cell_neoplastic@assays$Spatial$data), ncol = nrow(neighbor_indices))
 
  for (i in 1:nrow(neighbor_indices)) {
    # Extract the column names (neoplastic cell IDs) that correspond to non-zero entries in the i-th row (myeloid cell)
    neighbor_ids <- neighbor_indices[i,][neighbor_indices[i, ] != 0]
    
    # Ensure that valid neighbors are in the neoplastic expression data
    valid_neighbors <- colnames(neoplastic_expr_data)[neighbor_ids]
    
    if (length(valid_neighbors) > 1) {
    mean_expr_matrix[, i] <- rowMeans(neoplastic_expr_data[, valid_neighbors, drop = FALSE])
    } else if (length(valid_neighbors) == 1) {
      mean_expr_matrix[, i] <- neoplastic_expr_data[, valid_neighbors]
    }
    if (i %% 1000 == 0) { #add gc otherwise it crashes when being run via Rscript
      cat("Processed", i, "rows\n")
      gc()
    }
  }
  
  # Set the row names of the mean expression matrix to match the neoplastic expression data
  rownames(mean_expr_matrix) <- rownames(bin2cell_neoplastic@assays$Spatial$data)
  
  # Return results
  obj_out <- list(neoplastic_expr_matrix = mean_expr_matrix, myeloid_MPs = myeloid_mps)
  return(obj_out)
}