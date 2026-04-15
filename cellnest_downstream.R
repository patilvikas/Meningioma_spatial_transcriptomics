library(dplyr)
library(tidyr)
library(ggplot2)
library(pheatmap)
library(CellChat)


ccc_all <- readRDS("Cellnest/ccc_top20percent.rds")
ccc_all <- do.call(rbind, ccc_all) #join into a large group

##include only myeloid to/from neoplastic interactions
ccc_myeloid_to_neoplastic <- ccc_all[ccc_all$cell_type_from %in% c("myeloid") & ccc_all$cell_type_to %in% c("neoplastic"),]
ccc_neoplastic_to_myeloid <- ccc_all[ccc_all$cell_type_from %in% c("neoplastic") & ccc_all$cell_type_to %in% c("myeloid"),]

myeloid_from_cols <- grep("^aucell_myeloid_.*_from$", colnames(ccc_myeloid_to_neoplastic), value = TRUE)
myeloid_to_cols   <- grep("^aucell_myeloid_.*_to$",   colnames(ccc_neoplastic_to_myeloid), value = TRUE)

##first subset data to include only R/L interactions present in n>50
ccc_myeloid_to_neoplastic$interaction <- paste0(ccc_myeloid_to_neoplastic$ligand, "_", ccc_myeloid_to_neoplastic$receptor)
unique_interactions1 <- names(table(ccc_myeloid_to_neoplastic$interaction))[table(ccc_myeloid_to_neoplastic$interaction) > 50]
ccc_filtered1 <- ccc_myeloid_to_neoplastic[ccc_myeloid_to_neoplastic$interaction %in% unique_interactions1,]

#z score normalize
ccc_norm_filtered1 <- ccc_filtered1
ccc_norm_filtered1[myeloid_from_cols] <- scale(ccc_norm_filtered1[,myeloid_from_cols])
boxplot(ccc_norm_filtered1[,myeloid_from_cols]) #scaled MEAN of 0


###REPEAT WHERE MYELOID = RECEPTORS
ccc_neoplastic_to_myeloid$interaction <- paste0(ccc_neoplastic_to_myeloid$ligand, "_", ccc_neoplastic_to_myeloid$receptor)
unique_interactions2 <- names(table(ccc_neoplastic_to_myeloid$interaction))[table(ccc_neoplastic_to_myeloid$interaction) > 50]
ccc_filtered2 <- ccc_neoplastic_to_myeloid[ccc_neoplastic_to_myeloid$interaction %in% unique_interactions2,]
ccc_norm_filtered2 <- ccc_filtered2
ccc_norm_filtered2[myeloid_to_cols] <- scale(ccc_norm_filtered2[,myeloid_to_cols])

rm(ccc_all)
gc()


ccc_norm_filtered <- ccc_norm_filtered2 #to or from
unique_interactions <- unique_interactions2
myeloid_cols <- myeloid_to_cols

results_list <- list()

for (int in unique_interactions) {
  cat("starting interaction ", int, "\n")
  df_test <- ccc_norm_filtered
  df_test$group <- ifelse(df_test$interaction == int, int, "other")
  
  for (mp in myeloid_cols) {
    w <- wilcox.test(df_test[[mp]] ~ df_test$group)
    
    results_list[[length(results_list)+1]] <- data.frame(
      interaction = int,
      mp = mp,
      p_val = w$p.value,
      mean_int = mean(df_test[df_test$group == int, mp], na.rm = TRUE),
      mean_other = mean(df_test[df_test$group == "other", mp], na.rm = TRUE),
      delta = mean(df_test[df_test$group == int, mp], na.rm = TRUE) -
        mean(df_test[df_test$group == "other", mp], na.rm = TRUE)
    )
  }
}

results_df <- bind_rows(results_list) %>%
  mutate(p_adj = p.adjust(p_val, method = "BH")) %>%
  arrange(p_adj)


sig_hits <- results_df %>% filter(p_adj < 0.05) ## interactions with significance in at least one myeloid population

results_df <- results_df[results_df$interaction %in% sig_hits$interaction,]
results_df$delta[which(results_df$p_adj > 0.05)] <- NA

df_out <- matrix(ncol = 6, nrow = length(unique(sig_hits$interaction)))
for(i in 1:length(unique(results_df$interaction))){
  for(j in 1:length(unique(results_df$mp))){
    int <- unique(results_df$interaction)[i]
    mp <- unique(results_df$mp)[j]
    df_out[i,j] <- results_df[which(results_df$interaction == int & results_df$mp == mp),]$delta
  }
}
rownames(df_out) <- unique(sig_hits$interaction)
colnames(df_out) <- unique(results_df$mp)

##top n interactions per MP 
keep <- vector()
n = 3
for(mp in 1:6){
  tmp <- names(rev(sort(df_out[,mp]))[1:n])
  keep <- c(keep,tmp)
}

pheatmap(df_out[unique(keep),], 
         cluster_rows = FALSE, cluster_cols = FALSE, 
         display_numbers = F, 
         main = "Gene Expression Overlap Heatmap",
         legend = TRUE, na_col = "white",
         color = colorRampPalette(c("blue","white", "red"))(100),
         breaks = seq(-2, 2, length.out = 101), border_color= "black")  # sets min/max legend range)

