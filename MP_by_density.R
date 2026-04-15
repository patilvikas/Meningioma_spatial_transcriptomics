library(igraph)
library(Seurat)
library(SeuratData)
library(patchwork)
library(arrow)
library(SeuratWrappers)
library(Banksy)
library(spacexr)
library(Rfast2)
library(dplyr)
library(spdep)
library(raster)
library(spatstat)
library(spatstat.geom)
library(purrr)
library(AUCell)
library(MASS)
library(fields)
library(pheatmap)



########################################################################################################################
## CONTINUED FROM OUTPUTS OF MORAN'S STATISTIC
########################################################################################################################


# first compute density of myeloid & neoplastic cells for each sample using grid kernel approach
##will be adding myeloid & neoplastic density values to both df_neoplastic and df_myeloid
for (name in names(df_neoplastic)){
    print(name)
    df1 <- df_myeloid[[name]]
    df2 <- df_neoplastic[[name]]
    
    dens1 <- kde2d(df1$x, df1$y, n = 100)  # n = grid resolution. myeloid
    dens2 <- kde2d(df2$x, df2$y, n = 100)  # n = grid resolution. neoplastic
    
    # Density of myeloid evaluated at the coordinates of neoplastic
    df_neoplastic[[name]]$density_myeloid <- interp.surface(dens1, df2[, c("x", "y")])
    
    # Density of neoplastic evaluated at the coordinates of myeloid
    df_myeloid[[name]]$density_neoplastic <- interp.surface(dens2, df1[, c("x", "y")])
    
    # Density of myeloid evaluated at the coordinates of myeloid
    df_myeloid[[name]]$density_myeloid <- interp.surface(dens1, df1[, c("x", "y")])
    
    # Density of neoplastic evaluated at the coordinates of neoplastic
    df_neoplastic[[name]]$density_neoplastic <- interp.surface(dens2, df2[, c("x", "y")])
    
}
  

combined_neoplastic <- do.call(rbind, df_neoplastic)
combined_myeloid <- do.call(rbind, df_myeloid)

cor_mat_neoplastic <- cor(combined_neoplastic[,c(3:13)], combined_neoplastic[,c(14,15)], use = "pairwise.complete.obs", method = "pearson")
cor_mat_myeloid <- cor(combined_myeloid[,c(3:8)], combined_myeloid[,c(9,10)], use = "pairwise.complete.obs", method = "pearson")


pheatmap(cor_mat_neoplastic, 
              cluster_rows = FALSE, cluster_cols = FALSE, 
              display_numbers = F, 
              main = "Gene Expression Overlap Heatmap",
              legend = TRUE, 
              color = colorRampPalette(c("blue","white", "red"))(100),
              breaks = seq(-0.1, 0.1, length.out = 101))  # sets min/max legend range)


