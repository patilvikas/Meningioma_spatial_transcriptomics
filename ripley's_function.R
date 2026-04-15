library(Seurat)
library(spatstat)
library(spatstat.geom)
library(dplyr)
library(ggplot2)
library(future)
library(purrr)


df <- list()
for (file in files){
  data <- readRDS(file)
  x = y = types = samplename =  NULL
  for (i in 1:length(data)){
    tmp <- data[[i]]
    tmp <- tmp[,tmp$spot_class == "singlet"]
    if (any(colnames(tmp@meta.data) == "is_brain")){
      tmp <- tmp[,which(tmp$is_brain == "no")]
    }
    if (any(colnames(tmp@meta.data) == "is_dura")){
      tmp <- tmp[,which(tmp$is_dura == "no")]
    }
    x = c(x,tmp$array_col*2)
    y = c(y,tmp$array_row*2)
    types <- c(types,as.character(tmp$first_type))
    samplename <- c(samplename,rep(names(data)[i],ncol(tmp)))
    print(i)
  }
  df[[file]] <- data.frame(x = x, y = y, types = types, sample = samplename)
  rm(data)
  gc()
}

df_combined <- do.call(rbind, df)


cell1 = "myeloid" ##this is the reference cell 
cell2 = "neoplastic"


# Define radii for analysis
r_vals <- seq(0, 1000, by = 10)  # adjust based on Visium spot distances

#subset to the celltypes of interest
df_sub <- df_combined[df_combined$types %in% c(cell1,cell2),]

L_out <- list()
for(sample in unique(df_sub$sample)){
  
  cat("starting sample_",sample,"\n")
  df_sub2 <- df_sub[df_sub$sample == sample,]
  
  # Define observation window
  win <- owin(
    xrange = range(df_sub2$x),
    yrange = range(df_sub2$y)
  )
  
  # Create a multitype ppp object
  p <- ppp(
    x = df_sub2$x,
    y = df_sub2$y,
    marks = factor(df_sub2$types),
    window = win
  )
  
  #Lcross_res <- Lcross(p, i = cell1, j = cell2, r = r_vals, correction = "Ripley")
  Lcross_res <- Lcross.inhom(p, i = cell1, j = cell2, r = r_vals, correction = "Ripley")
  
  L_out[[sample]] <- data.frame(
    r = Lcross_res$r,
    L_iso = Lcross_res$iso,
    L_cross = Lcross_res$iso - Lcross_res$r)
    
}

#combined together as df
L_all <- L_out %>%
  imap_dfr(~ mutate(.x, sample = .y))  # combine list → data frame
  
#summarize
L_summary <- L_all %>%
  group_by(r) %>%
  summarise(
    mean_iso = mean(L_iso, na.rm = TRUE),
    sd_iso   = sd(L_iso, na.rm = TRUE),
    mean_cross = mean(L_cross, na.rm = TRUE),
    sd_cross   = sd(L_cross, na.rm = TRUE),
    n = sum(!is.na(L_cross))
  )


#plot
ggplot() +
  geom_line(data = L_summary, aes(x = r, y = mean_cross), color = "black", linewidth = 1.1) +
  geom_ribbon(data = L_summary,
              aes(x = r, ymin = mean_cross - sd_cross, ymax = mean_cross + sd_cross),
              fill = "gray70", alpha = 0.3) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "red") +
  theme_classic() +
  labs(
    x = "Distance r",
    y = "L_cross(Myeloid→Neoplastic) - r",
    title = "Cross-type Ripley’s L-function across samples",
    subtitle = "Black = mean; gray = ±1 SD"
  )
dev.off()



