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

source("R_Codes/custom_distance_functions.R")

#define  distance to dura for each cell 
for (i in names(bin2cell_dura)){
  dist <- get_dura_distance_bin2cell(bin2cell_dura[[i]])
  bin2cell_dura[[i]]$dist_to_dura <- NA
  bin2cell_dura[[i]]$dist_to_dura[which(bin2cell_dura[[i]]$is_dura == "no")] <- dist
}


##now get MP expression
bin2cell_myeloid <- lapply(bin2cell_dura, function(seurat_obj) {
  subset(seurat_obj, subset = (first_type == "myeloid" & spot_class == "singlet" & is_dura == "no"))
})


for (a in 1:length(bin2cell_myeloid)){
  cat("Starting ", a, "\n")
  test <- AUCell_run(bin2cell_myeloid[[a]]@assays$Spatial$counts,genesets_myeloid)
  identical(colnames(test),colnames(bin2cell_myeloid[[a]]))
  mdata <- t(test@assays@data$AUC)
  bin2cell_myeloid[[a]] <- AddMetaData(bin2cell_myeloid[[a]], metadata = mdata)
}


##plot each MP vs distance
df <- data.frame(distance = c(bin2cell_myeloid[[1]]$dist_to_dura,
                              bin2cell_myeloid[[2]]$dist_to_dura,
                              bin2cell_myeloid[[3]]$dist_to_dura), 
                 mp1 = c(bin2cell_myeloid[[1]]$'4_25',bin2cell_myeloid[[2]]$'4_25',bin2cell_myeloid[[3]]$'4_25'),
                 mp2 = c(bin2cell_myeloid[[1]]$'26_38', bin2cell_myeloid[[2]]$'26_38',bin2cell_myeloid[[3]]$'26_38'),
                 mp3 = c(bin2cell_myeloid[[1]]$'39_41',bin2cell_myeloid[[2]]$'39_41', bin2cell_myeloid[[3]]$'39_41'),
                 mp4 = c(bin2cell_myeloid[[1]]$'42_48',bin2cell_myeloid[[2]]$'42_48', bin2cell_myeloid[[3]]$'42_48'),
                 mp5 = c(bin2cell_myeloid[[1]]$'49_64', bin2cell_myeloid[[2]]$'49_64', bin2cell_myeloid[[3]]$'49_64'),
                 mp6 = c(bin2cell_myeloid[[1]]$'65_105', bin2cell_myeloid[[2]]$'65_105', bin2cell_myeloid[[3]]$'65_105'),
                 sample = c(rep("1", ncol(bin2cell_myeloid[[1]])), rep("2", ncol(bin2cell_myeloid[[2]])), rep("3", ncol(bin2cell_myeloid[[3]]))))

ggplot(df, aes(x = distance, y = mp6)) + geom_point(size = 0.1) + theme_bw() 

######NOW REPEAT BUT BY SAMPLE
step_size = 100
df1 <- df[df$sample == "1",]
df1 <- df1[-8]
df2 <- df[df$sample == "2",]
df2 <- df2[-8]
df3 <- df[df$sample == "3",]
df3 <- df3[-8]

df_count1 <- df1 %>%
  mutate(
    bin = floor(distance / step_size) * step_size
  ) %>%
  dplyr::count(bin)

df_count2 <- df2 %>%
  mutate(
    bin = floor(distance / step_size) * step_size
  ) %>%
  dplyr::count(bin)

df_count3 <- df3 %>%
  mutate(
    bin = floor(distance / step_size) * step_size
  ) %>%
  dplyr::count(bin)


df_binned1 <- df1 %>%
  mutate(distance_bin = floor(distance / step_size) * step_size) %>%
  group_by(distance_bin) %>%
  summarise(across(-distance, ~ median(.x, na.rm = TRUE)), .groups = "drop")
df_binned1$sample = "1"
df_binned1$count = df_count1$n

df_binned2 <- df2 %>%
  mutate(distance_bin = floor(distance / step_size) * step_size) %>%
  group_by(distance_bin) %>%
  summarise(across(-distance, ~ median(.x, na.rm = TRUE)), .groups = "drop")
df_binned2$sample = "2"
df_binned2$count = df_count2$n

df_binned3 <- df3 %>%
  mutate(distance_bin = floor(distance / step_size) * step_size) %>%
  group_by(distance_bin) %>%
  summarise(across(-distance, ~ median(.x, na.rm = TRUE)), .groups = "drop")
df_binned3$sample = "3"
df_binned3$count = df_count3$n


#plot
df_tmp <- df_binned1
ggplot(df_tmp[-which(df_tmp$count < 50),], aes(x = distance_bin, y = mp4)) +
  geom_point() +
  labs(x = "Distance bin (µm)", y = NULL) +
  theme_bw() + geom_smooth(data = subset(df_tmp, distance_bin < 2000), method = "lm", color = "blue", fill = "lightblue") 


