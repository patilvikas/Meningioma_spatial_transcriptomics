
# Optimized function to get neighbors for each myeloid cell (using RANN for fast nearest neighbor search)
get_neighbours_fast <- function(input, coordinates, distance) {
  # Convert coordinates into a matrix (x, y), applying the scaling factor of 2 (since 1 spot = 2 µm)
  coords_matrix <- cbind(input$array_row * 2, input$array_col * 2)
  
  # Use RANN's nn2 to find the nearest neighbors within the distance threshold (up to 1000 neighbours)
  nn_result <- nn2(coords_matrix, coordinates, k = 1000, searchtype = "radius", radius = distance)
  
  # Return the indices of the neighbors
  return(nn_result$nn.idx)
}



get_dura_interface_bin2cell <-function(input, distance=50)
{
  x_values <- input$array_row*2 #2um
  y_values <- input$array_col*2 #2um
  dura <- input$is_dura
  
  df <- data.frame(x = x_values, y = y_values, isdura = dura)
  
  df_dura <- df[df$isdura == "yes",]
  #same some time by trimming the matrix
  df_subset <- df[df$x > (min(df_dura$x)-distance) &
                    df$x < (max(df_dura$x)+distance) &
                    df$y > (min(df_dura$y)-distance) &
                    df$y < (max(df_dura$y)+distance),]
  
  yes_dura <- df_subset[df_subset$isdura == "yes", c("x", "y")]
  not_dura <- df_subset[df_subset$isdura == "no", c("x", "y")]
  
  knn_result <- get.knnx(yes_dura, not_dura, 
                         k = 1, algorithm = "kd_tree")
  
  index <- which(knn_result$nn.dist < distance)
  
  name_ids <- rownames(not_dura)[index]
  
  return(name_ids)
  
}

