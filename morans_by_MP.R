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
library(ggplot2)


########################################################################################################################
##FIRST CREATE ONE OBJECT PER CELLTYPE
##FOR ALL CELLS INCLUDE SAMPLENAME, COORDS, AND EXPRESSION OF EACH METAPROGRAM
########################################################################################################################

#initialize lists (one element per sample)
df_neoplastic <- list()
df_myeloid <- list()

  for (file in files){ #bin2cell output objects
    cat("reading ", file, "\n")
    data <- readRDS(file)
    
      #take only singlets, remove dura & brain regions
      data <- data[,data$spot_class == "singlet"]
      if (any(colnames(data@meta.data) == "is_brain")){
        data <- data[,which(data$is_brain == "no")]
      }
      if (any(colnames(data@meta.data) == "is_dura")){
        data <- data[,which(data$is_dura == "no")]
      }
      #subset by cell type
      data_neoplastic <- data[,data$first_type == "neoplastic"]
      data_myeloid <- data[,data$first_type == "myeloid"]
      
      #score metaprograms
      test1 <- AUCell_run(data_neoplastic@assays$Spatial$counts, genesets_neoplastic)
      test2 <- AUCell_run(data_myeloid@assays$Spatial$counts, genesets_myeloid[-1])
      mdata1 <- t(test1@assays@data$AUC)
      mdata2 <- t(test2@assays@data$AUC)
      
      
      #add MP values & coordinates to list
      df_neoplastic[[names(data)[i]]] <- data.frame(x = data_neoplastic$array_col*2,
                                                    y = data_neoplastic$array_row*2,
                                                    mp = mdata1)
      
      df_myeloid[[names(data)[i]]] <- data.frame(x = data_myeloid$array_col*2,
                                                 y = data_myeloid$array_row*2,
                                                 mp = mdata2)
        
}


########################################################################################################################
##NEXT RUN MORAN'S STATISTIC
########################################################################################################################

###first neoplastic
cat("Starting neoplastic \n")
morans_neoplastic <- data.frame()
for (name in names(df_neoplastic)){
  df <- df_neoplastic[[name]]
  coords <- as.matrix(df[, c("x", "y")])
  nb <- knn2nb(knearneigh(coords, k = 8))
  lw <- nb2listw(nb, style = "W")
  program_cols <- setdiff(colnames(df), c("x", "y"))

  for (program in program_cols) {
    values <- df[,program]
  # Skip if constant (Moran's I undefined)
    if (var(values, na.rm = TRUE) == 0) next
  
    moran <- moran.test(values, lw, zero.policy = TRUE)  # zero.policy=TRUE handles isolated points
    
    morans_neoplastic <- rbind(morans_neoplastic, data.frame(
      sample = name,
      program = program,
      moran_I = moran$estimate[["Moran I statistic"]],
      p_value = moran$p.value
    ))
  }
}


###now myeloid
cat("Starting myeloid \n")
morans_myeloid <- data.frame()
for (name in names(df_myeloid)){
  df <- df_myeloid[[name]]
  coords <- as.matrix(df[, c("x", "y")])
  nb <- knn2nb(knearneigh(coords, k = 8))
  lw <- nb2listw(nb, style = "W")
  program_cols <- setdiff(colnames(df), c("x", "y"))
  
  for (program in program_cols) {
    values <- df[,program]
    # Skip if constant (Moran's I undefined)
    if (var(values, na.rm = TRUE) == 0) next
    
    moran <- moran.test(values, lw, zero.policy = TRUE)  # zero.policy=TRUE handles isolated points
    
    
    morans_myeloid <- rbind(morans_myeloid, data.frame(
      sample = name,
      program = program,
      moran_I = moran$estimate[["Moran I statistic"]],
      p_value = moran$p.value
    ))
  }
}



########################################################################################################################
##FINALLY RUN DOWNSTREAM ANALYSIS 
########################################################################################################################

ggplot(morans_neoplastic, aes(x = program, y = moran_I)) + 
  geom_boxplot(outliers = F) + geom_jitter(width = 0.2, size = 0.5) + theme_bw()

ggplot(morans_myeloid, aes(x = program, y = moran_I)) + 
  geom_boxplot(outliers = F) + geom_jitter(width = 0.2, size = 0.5) + theme_bw()


##combine with CNV calls (1p and 22q loss)
df <- morans_neoplastic %>%
  left_join(pheno, by = c("sample" = "pathID"))

df$chr1ploss <- ifelse(df$chr1ploss == 1, "loss", "neutral")
df$chr22loss <- ifelse(df$chr22loss == 1, "loss", "neutral")


ggplot(df, aes(x = program, y = moran_I, fill = chr1ploss)) + 
  geom_boxplot(position = position_dodge(width = 0.8), outlier.shape = NA) +  
  geom_jitter(aes(color = chr22loss), 
              position = position_jitterdodge(jitter.width = 0.1, dodge.width = 0.8),
              size = 0.5, color = "black") + theme_bw()
ggplot(df, aes(x = program, y = moran_I, fill = chr22loss)) + 
  geom_boxplot(position = position_dodge(width = 0.8), outlier.shape = NA) +  
  geom_jitter(aes(color = chr22loss), 
              position = position_jitterdodge(jitter.width = 0.1, dodge.width = 0.8),
              size = 0.5, color = "black") + theme_bw()

