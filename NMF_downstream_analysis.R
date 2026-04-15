########################################################################
#initialize functions
#########################################################################

# read heterogeneity programs identified using NMF (i.e. discrete + continuous heterogeneity)
#this function will take in file path and generate meta programs
make.programs <- function(filepath,intra_min,intra_max,inter_min){
  files <- list.files(filepath)
  #files <- gsub("_.rds",".rds",files)
  
  files_h <- files[substr(files,5,5) == "h"]
  files_w <- files[substr(files,5,5) == "w"]
  
  nmf_programs_genes = nmf_programs_cells = list()
  #files_tmp <- gsub("_.rds",".rds",files_h)
  names <- substr(files_h,nchar(files_h)-7,nchar(files_h)-4)
  cat("Reading in files.. \n")
  for (i in 1:length(files_h)){
    nmf_programs_genes[[i]] = readRDS(paste0(filepath,files_w[i]))
    nmf_programs_cells[[i]] = readRDS(paste0(filepath,files_h[i]))
    colnames(nmf_programs_genes[[i]]) = paste0(names[i],"_",colnames(nmf_programs_genes[[i]]))
    colnames(nmf_programs_cells[[i]]) = paste0(names[i],"_",colnames(nmf_programs_cells[[i]]))
  }
  
  names(nmf_programs_genes) <- substr(files_h,nchar(files_h)-7,nchar(files_h)-4)
  names(nmf_programs_cells) <- substr(files_w,nchar(files_w)-7,nchar(files_w)-4)
  
  #take all genes that are present in at least one sample (give all 0s to the others)
  rwnames <- lapply(nmf_programs_genes,rownames)
  rwnames <- unique(unlist(rwnames))
  tmp <- matrix(0,nrow = length(rwnames),ncol = 30)
  rownames(tmp) <- rwnames
  for (i in names(nmf_programs_genes)){
    tmp2 <- tmp
    colnames(tmp2) <- colnames(nmf_programs_genes[[i]])
    tmp2[rownames(nmf_programs_genes[[i]]),] = nmf_programs_genes[[i]]
    nmf_programs_genes[[i]] <- tmp2
  }
  
  # get gene programs (top 50 genes by NMF score)
  cat("Finding programs .. \n")
  nmf_programs_sig <- lapply(nmf_programs_genes, function(x) apply(x, 2, function(y) names(sort(y, decreasing = T))[1:50]))
  
  # for each cell line, select robust NMF programs (i.e. obseved using different ranks in the same cell line), remove redundancy due to multiple ranks, and apply a filter based on the similarity to programs from other cell lines. 
  cat("Filtering programs .. \n")
  nmf_filter <- robust_nmf_programs(nmf_programs_sig, intra_min = intra_min, intra_max = intra_max, inter_filter=T, inter_min = inter_min)
  nmf_programs_sig <- lapply(nmf_programs_sig, function(x) x[, is.element(colnames(x), nmf_filter),drop=F])
  nmf_programs_sig <- do.call(cbind, nmf_programs_sig)
  
  # calculate similarity between programs
  nmf_intersect <- apply(nmf_programs_sig , 2, function(x) apply(nmf_programs_sig , 2, function(y) length(intersect(x,y))))
  
  # hierarchical clustering of the similarity matrix 
  cat("Clustering .. \n")
  nmf_intersect_hc <- hclust(as.dist(50-nmf_intersect), method="average") 
  nmf_intersect_hc <- reorder(as.dendrogram(nmf_intersect_hc), colMeans(nmf_intersect))
  nmf_intersect <- nmf_intersect[order.dendrogram(nmf_intersect_hc), order.dendrogram(nmf_intersect_hc)]
  
  #plot
  cat("Making plot \n")
  nmf_intersect_meltI <- reshape2::melt(nmf_intersect) 
  p2.1 <- ggplot(data = nmf_intersect_meltI, aes(x=Var1, y=Var2, 
                                                 fill=100*value/(100-value), 
                                                 color=100*value/(100-value))) + 
    geom_tile() + 
    scale_color_gradient2(limits=c(2,25), 
                          low=custom_magma[1:111],  
                          mid =custom_magma[112:222], 
                          high = custom_magma[223:333], 
                          midpoint = 13.5, 
                          oob=squish, 
                          name="Similarity\n(Jaccard index)") +                                
    scale_fill_gradient2(limits=c(2,25), 
                         low=custom_magma[1:111],  
                         mid =custom_magma[112:222], 
                         high = custom_magma[223:333], 
                         midpoint = 13.5, 
                         oob=squish, 
                         name="Similarity\n(Jaccard index)")  +
    theme( axis.ticks = element_blank(), 
           panel.border = element_rect(fill=F), 
           panel.background = element_blank(),  
           axis.line = element_blank(),
           axis.text = element_text(size = 11), 
           axis.title = element_text(size = 12), 
           legend.title = element_text(size=11), 
           legend.text = element_text(size = 10), 
           legend.text.align = 0.5, 
           legend.justification = "bottom") + 
    scale_x_discrete(name="\nPrograms", 
                     breaks=unique(nmf_intersect_meltI$Var1)[seq(1, length(unique(nmf_intersect_meltI$Var1)), by=3)], 
                     labels= seq(1, length(unique(nmf_intersect_meltI$Var1)), by=3)) + 
    scale_y_discrete(name="\nPrograms", 
                     breaks=unique(nmf_intersect_meltI$Var2)[seq(1, length(unique(nmf_intersect_meltI$Var2)), by=3)], 
                     labels= seq(1, length(unique(nmf_intersect_meltI$Var2)), by=3))  +
    guides(fill = guide_colourbar(barheight = 4, barwidth = 1))
  
  
  return(list(nmf_intersect,nmf_programs_sig, p2.1))
}  


aucell.label <- function(aucell,seurat,type){
  auc <- aucell@assays@data$AUC
  for(i in 1:nrow(auc)){
    name <- paste0("aucell_",type,"_",rownames(auc)[i])
    seurat <- AddMetaData(seurat, auc[i,], col.name = name)
  }
  return(seurat)
}

#function to make genesets for each metaprogram, omit genes that are present in only a single program
make.genesets <- function(output,labels,prop){
  genes <- list(length = length(labels))
  for (i in 1:(length(labels)-1)){
    start <- labels[i]
    end <- labels[i+1]-1
    nmf_meta <- table(output[[2]][,colnames(output[[1]])[start:end]])/length(start:end)
    genes[[i]] <- names(nmf_meta)[which(nmf_meta > prop)]
    names(genes)[i] <- paste0(start,"_",end)
  }
  i = length(labels)
  start <- labels[i]
  end <- ncol(output[[2]])
  nmf_meta <- table(output[[2]][,colnames(output[[1]])[start:end]])/length(start:end)
  genes[[i]] <- names(nmf_meta)[which(nmf_meta > prop)]
  names(genes)[i] <- paste0(start,"_",end)
  return(genes)
}


# load necessary R packages and functions
library(reshape2)
library(ggplot2)
library(scales)
library(egg)
library(data.table)
library(plyr)
library(tidyverse)
library(ComplexHeatmap)
library(circlize)
library(cowplot)
library(Seurat)
library(AUCell)
library(tidyr)
library(edgeR)
library(GSVA)


source("custom_magma.R")
source("robust_nmf_programs.R")
source("nmf_cell_class.R")


OutputPath <- ""
setwd(OutputPath)

########################################################################
#make the objects, define MPs
#########################################################################
###take out samples from the directory with fewer than 50 cells 
output_lymphoid <- make.programs("../Module1_output_lymphoid/",40,10,25)
output_endothelial <- make.programs("../Module1_output_endothelial/",40,10,20)
output_myeloid <- make.programs("../Module1_output_myeloid/",40,10,30)
output_neoplastic <- make.programs("../Module1_output_neoplastic/",40,10,25)

#plot
output_lymphoid[[3]]
output_endothelial[[3]]
output_myeloid[[3]]
output_neoplastic[[3]]

#----------------------------------------------------------------------------------------------------------
# manually define metaprograms based on FIRST defining program. Need to inspect the NMF heatmap
#labels_lymphoid <- c(1,13,17,20,28,31) 
#labels_endothelial <- c(1,12,18,26) 
#labels_myeloid <- c(1,4,26,39,42,49,65) 
#labels_neoplastic <- c(1,26,30,32,34,41,45,49,51,54,61) 

genesets_lymphoid <- make.genesets(output_lymphoid,labels_lymphoid,0.25)
genesets_endothelial <- make.genesets(output_endothelial,labels_endothelial,0.25)
genesets_myeloid <- make.genesets(output_myeloid,labels_myeloid,0.25)
genesets_neoplastic <- make.genesets(output_neoplastic,labels_neoplastic,0.25)



########################################################################
#apply the genesets back to the scRNA data, check expression by MG
#########################################################################
seurat <- readRDS("seurat_bycelltype.rds")
seurat_lymphoid <- seurat[["lymphoid"]]
seurat_endothelial <- seurat[["endothelial"]]
seurat_myeloid <- seurat[["myeloid"]]
seurat_neoplastic <- seurat[["neoplastic"]]


####################################################################################
######LYMPHOID
#####################################################################################
aucell_lymphoid <- AUCell_run(seurat_lymphoid@assays$RNA$counts,genesets_lymphoid)
seurat_lymphoid <- aucell.label(aucell_lymphoid,seurat_lymphoid,"lymphoid")
aucell_features <- grep("^aucell_lymphoid", colnames(seurat_lymphoid@meta.data), value = TRUE)
plot_list <- lapply(aucell_features, function(feature) {
  p <- FeaturePlot(seurat_lymphoid, features = feature)
  p + NoAxes() + NoLegend() + ggtitle(NULL)
})
combined_plot <- CombinePlots(plots = plot_list, ncol = 3, legend = 'none')


##check expression by MG in the single cell data
expression_data <- FetchData(seurat_lymphoid, vars = aucell_features)
expression_data$MG <- seurat_lymphoid$MG 
expression_data <- expression_data[which(expression_data$MG %in% c(1,2,3,4)),]
expression_data_long <- expression_data %>%
  gather(key = "feature", value = "expression", -MG)  # Reshape data to long format

ggplot(expression_data_long, aes(x = MG, y = expression, color = MG)) +
  geom_boxplot(outlier.shape = NA) +  # You can also use geom_violin() for violin plots
  facet_wrap(~ feature, scales = "free_y") +  # Create a separate plot for each feature
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +  # Rotate x-axis labels if needed
  labs(x = "MG", y = "Expression", title = "AUCELL") +
  theme_minimal()


##################################################################################################
######ENDOTHELIAL
###################################################################################################
aucell_endothelial <- AUCell_run(seurat_endothelial@assays$RNA$counts,genesets_endothelial)
seurat_endothelial <- aucell.label(aucell_endothelial,seurat_endothelial,"endothelial")
aucell_features <- grep("^aucell_endothelial", colnames(seurat_endothelial@meta.data), value = TRUE)
plot_list <- lapply(aucell_features, function(feature) {
  p <- FeaturePlot(seurat_endothelial, features = feature)
  p + NoAxes() + NoLegend() + ggtitle(NULL)
})
combined_plot <- CombinePlots(plots = plot_list, ncol = 4, legend = 'none')


expression_data <- FetchData(seurat_endothelial, vars = aucell_features)
expression_data$MG <- seurat_endothelial$MG 
expression_data <- expression_data[which(expression_data$MG %in% c(1,2,3,4)),]
expression_data_long <- expression_data %>%
  gather(key = "feature", value = "expression", -MG)  # Reshape data to long format

ggplot(expression_data_long, aes(x = MG, y = expression, color = MG)) +
  geom_boxplot(outlier.shape = NA) +  
  facet_wrap(~ feature, scales = "free_y") +  # Create a separate plot for each feature
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +  # Rotate x-axis labels if needed
  labs(x = "MG", y = "Expression", title = "AUCELL") +
  theme_minimal()


##################################################################################################
######MYELOID
###################################################################################################
aucell_myeloid <- AUCell_run(seurat_myeloid@assays$RNA$counts,genesets_myeloid)
seurat_myeloid <- aucell.label(aucell_myeloid,seurat_myeloid,"myeloid")
aucell_features <- grep("^aucell_myeloid", colnames(seurat_myeloid@meta.data), value = TRUE)

expression_data <- FetchData(seurat_myeloid, vars = aucell_features[-1])
expression_data$MG <- seurat_myeloid$MG 
expression_data <- expression_data[which(expression_data$MG %in% c(1,2,3,4)),]
expression_data_long <- expression_data %>%
  gather(key = "feature", value = "expression", -MG)  # Reshape data to long format

ggplot(expression_data_long, aes(x = MG, y = expression, fill = MG)) +
  geom_boxplot(outlier.shape = NA) +  #
  facet_wrap(~ feature, scales = "free_y") +  # Create a separate plot for each feature
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +  # Rotate x-axis labels if needed
  labs(x = "MG", y = "Expression", title = "AUCELL") +
  theme_minimal()



##################################################################################################
######MYELOID PSEUDOBULK
###################################################################################################
myeloid_pseudobulk <- AggregateExpression(seurat_myeloid, group.by = "pt_id")
dge <- DGEList(counts = myeloid_pseudobulk$RNA)
dge <- calcNormFactors(dge)  # TMM normalization
log2cpm <- edgeR::cpm(dge, log = TRUE, prior.count = 1)  # Prior count stabilizes low counts

myeloid_pseudobulk_z <- ssgseaParam(log2cpm, genesets_myeloid[-1])
myeloid_pseudobulk_z <- gsva(myeloid_pseudobulk_z)
myeloid_pseudobulk_z <- as.data.frame(t(myeloid_pseudobulk_z))
rownames(myeloid_pseudobulk_z) <- gsub("g","",rownames(myeloid_pseudobulk_z))
rownames(myeloid_pseudobulk_z) <- gsub("-","_",rownames(myeloid_pseudobulk_z))


myeloid_pseudobulk_z$mg = data$MG
myeloid_pseudobulk_z_mg <- myeloid_pseudobulk_z[which(myeloid_pseudobulk_z$mg %in% c(1,2,3,4)),]
myeloid_pseudobulk_z_mg_long <- myeloid_pseudobulk_z_mg %>%
  gather(key = "feature", value = "expression", -mg)  # Reshape data to long format
myeloid_pseudobulk_z_mg_long$expression <- as.numeric(myeloid_pseudobulk_z_mg_long$expression)
myeloid_pseudobulk_z_mg_long$feature <- factor(myeloid_pseudobulk_z_mg_long$feature, levels = names(genesets_myeloid)[-1])


ggplot(myeloid_pseudobulk_z_mg_long, aes(x = mg, y = expression, fill = mg)) +
  geom_boxplot(outlier.shape = NA) +  #
  facet_wrap(~ feature, scales = "free_y") +  # Create a separate plot for each feature
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +  # Rotate x-axis labels if needed
  labs(x = "MG", y = "Expression", title = "AUCELL") +
  scale_fill_manual(values = c("red2","dodgerblue3","forestgreen","orange2")) +
  theme_bw()


###or grade
myeloid_pseudobulk_z$grade = data$WHO.grade
myeloid_pseudobulk_z_long <- myeloid_pseudobulk_z %>%
  gather(key = "feature", value = "expression", -grade, -mg)  # Reshape data to long format
myeloid_pseudobulk_z_long$expression <- as.numeric(myeloid_pseudobulk_z_long$expression)
myeloid_pseudobulk_z_long$feature <- factor(myeloid_pseudobulk_z_long$feature, levels = names(genesets_myeloid)[-1])


ggplot(myeloid_pseudobulk_z_long, aes(x = grade, y = expression, fill = grade)) +
  geom_boxplot(outlier.shape = NA) +  # You can also use geom_violin() for violin plots
  facet_wrap(~ feature, scales = "free_y") +  # Create a separate plot for each feature
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +  # Rotate x-axis labels if needed
  labs(x = "MG", y = "Expression", title = "AUCELL") +
  scale_fill_manual(values = c("#1973BB","#EDC01C","#868686")) +
  theme_bw()



##################################################################################################
######NEOPLASTIC
###################################################################################################
aucell_neoplastic <- AUCell_run(seurat_neoplastic@assays$RNA$counts,genesets_neoplastic)
seurat_neoplastic <- aucell.label(aucell_neoplastic,seurat_neoplastic,"neoplastic")
aucell_features <- grep("^aucell_neoplastic", colnames(seurat_neoplastic@meta.data), value = TRUE)
plot_list <- lapply(aucell_features, function(feature) {
  p <- FeaturePlot(seurat_neoplastic, features = feature, raster = F)
  p + NoAxes() + NoLegend() + ggtitle(NULL)
})
combined_plot <- CombinePlots(plots = plot_list, ncol = 4, legend = 'none')


expression_data <- FetchData(seurat_neoplastic, vars = aucell_features)
expression_data$MG <- seurat_neoplastic$MG 
expression_data <- expression_data[which(expression_data$MG %in% c(1,2,3,4)),]
expression_data_long <- expression_data %>%
  gather(key = "feature", value = "expression", -MG)  # Reshape data to long format

ggplot(expression_data_long, aes(x = MG, y = expression, color = MG)) +
  geom_boxplot(outlier.shape = NA) +  # You can also use geom_violin() for violin plots
  facet_wrap(~ feature, scales = "free_y") +  # Create a separate plot for each feature
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +  # Rotate x-axis labels if needed
  labs(x = "MG", y = "Expression", title = "AUCELL") +
  theme_minimal()


####################################################################################
####now define each cell based on the maximum expression module
####################################################################################
#neoplastic
aucell_cols <- grep("^aucell_", colnames(seurat_neoplastic@meta.data), value = TRUE)
tmp <- do.call(rbind, lapply(aucell_cols, function(col) seurat_neoplastic@meta.data[[col]]))
index <- apply(tmp, 2, which.max)
seurat_neoplastic$index <- index

df <- data.frame(x = as.factor(seurat_neoplastic$index), y = seurat_neoplastic@assays$RNA$data["SPP1",])
ggplot(df, aes(x = x, y = y, fill = x)) + geom_boxplot(outlier.shape = NA) + theme_bw() + ylim(0,3)



#myeloid
aucell_cols <- grep("^aucell_myeloid", colnames(seurat_myeloid@meta.data), value = TRUE)
aucell_cols <- aucell_cols[-1]
tmp <- do.call(rbind, lapply(aucell_cols, function(col) seurat_myeloid@meta.data[[col]]))

index <- apply(tmp, 2, which.max)
seurat_myeloid$index <- index
DimPlot(seurat_myeloid, group.by = "index", raster = F)

df <- data.frame(x = as.factor(seurat_myeloid$index), y = seurat_myeloid@assays$RNA$data["LIPA",]) #WNT2B, SPP1
ggplot(df, aes(x = x, y = y, fill = x)) + geom_boxplot(outlier.shape =NA) + theme_bw() + ylim(0,2.5)


#pie chart
data <- data.frame(category = names(table(seurat_myeloid$index)), 
                   value = as.numeric(table(seurat_myeloid$index)))
data$fraction = data$value / sum(data$value)
data$percent = paste0(round(data$fraction * 100), "%")

# Create the pie chart with percentages
ggplot(data, aes(x = "", y = value, fill = category)) +
  geom_bar(stat = "identity", width = 1) +  # Create the bars
  coord_polar(theta = "y") +  # Convert to polar (pie chart)
  theme_void() +  # Remove axis and background
  #geom_text(aes(label = percent), position = position_stack(vjust = 0.5)) +  # Add the percentage labels
  labs(title = "Pie Chart with Percentages")  # Optional title

#rename
seurat_myeloid$subtype <- seurat_myeloid$index
seurat_myeloid$subtype[seurat_myeloid$index == 1] <- "cycling"
seurat_myeloid$subtype[seurat_myeloid$index == 2] <- "IFN"
seurat_myeloid$subtype[seurat_myeloid$index == 3] <- "EMT"
seurat_myeloid$subtype[seurat_myeloid$index == 4] <- "TNF"
seurat_myeloid$subtype[seurat_myeloid$index == 5] <- "JAK"
seurat_myeloid$subtype[seurat_myeloid$index == 6] <- "MYC"

###plot composition of myeloid cells by MG
data <- data.frame(index = as.factor(seurat_myeloid$index), mg = seurat_myeloid$MG)
data <- data[data$mg %in% c(1,2,3,4),]


data_summary <- data %>%
  group_by(mg, index) %>%
  tally() %>%
  ungroup() %>%
  group_by(mg) %>%
  mutate(proportion = n / sum(n))  # Calculate proportion for each index

# Plot stacked barplot with proportions
ggplot(data_summary, aes(x = mg, y = proportion, fill = index)) +
  geom_bar(stat = "identity") +  # Stacked bar plot
  scale_y_continuous(labels = scales::percent) +  # Show y-axis as percentages
  labs(x = "MG", y = "Proportion", title = "Stacked Barplot by MG and Index") +
  #scale_fill_brewer(palette = "Set3") +  # Use a nice color palette
  theme_bw()


################################################################################################################
####now apply each MP to the regional/dura data to see how they vary in each region/dura
################################################################################################################

seurat_spatial <- readRDS("seurat_spatial_bycelltype_withnormaldura.rds")
seurat_spatial_lymphoid <- seurat_spatial[["lymphoid"]]
seurat_spatial_endothelial <- seurat_spatial[["endothelial"]]
seurat_spatial_myeloid <- seurat_spatial[["myeloid"]]
seurat_spatial_neoplastic <- seurat_spatial[["neoplastic"]]


aucell_spatial_lymphoid <- AUCell_run(seurat_spatial_lymphoid@assays$RNA$counts,genesets_lymphoid)
seurat_spatial_lymphoid <- aucell.label(aucell_spatial_lymphoid,seurat_spatial_lymphoid,"lymphoid")

aucell_spatial_endothelial <- AUCell_run(seurat_spatial_endothelial@assays$RNA$counts,genesets_endothelial)
seurat_spatial_endothelial <- aucell.label(aucell_spatial_endothelial,seurat_spatial_endothelial,"endothelial")

aucell_spatial_myeloid <- AUCell_run(seurat_spatial_myeloid@assays$RNA$counts,genesets_myeloid)
seurat_spatial_myeloid <- aucell.label(aucell_spatial_myeloid,seurat_spatial_myeloid,"myeloid")

aucell_spatial_neoplastic <- AUCell_run(seurat_spatial_neoplastic@assays$RNA$counts,genesets_neoplastic)
seurat_spatial_neoplastic <- aucell.label(aucell_spatial_neoplastic,seurat_spatial_neoplastic,"neoplastic")

#plot MP expression by location
seurat_tmp <- seurat_spatial_myeloid
aucell_features <- grep("^aucell_", colnames(seurat_tmp@meta.data), value = TRUE)
expression_data <- FetchData(seurat_tmp, vars = aucell_features[-1])
expression_data$location <- seurat_tmp$location 
expression_data$location <- substr(expression_data$location,1,1)
expression_data$location <- factor(expression_data$location, levels = c("t","o","p","1","2","n"))

###pseudobulk analysis
myeloid_spatial_pseudobulk <- AggregateExpression(seurat_spatial_myeloid, group.by = "pt_id")
dge <- DGEList(counts = myeloid_spatial_pseudobulk$RNA)
dge <- calcNormFactors(dge)  # TMM normalization
log2cpm2 <- edgeR::cpm(dge, log = TRUE, prior.count = 1)  # Prior count stabilizes low counts

myeloid_spatial_pseudobulk_z <- ssgseaParam(log2cpm2, genesets_myeloid[-1])
myeloid_spatial_pseudobulk_z <- gsva(myeloid_spatial_pseudobulk_z)
myeloid_spatial_pseudobulk_z <- as.data.frame(t(myeloid_spatial_pseudobulk_z))
rownames(myeloid_spatial_pseudobulk_z) <- gsub("g","",rownames(myeloid_spatial_pseudobulk_z))
rownames(myeloid_spatial_pseudobulk_z) <- gsub("-","_",rownames(myeloid_spatial_pseudobulk_z))


myeloid_spatial_pseudobulk_z$location <- factor(myeloid_spatial_pseudobulk_z$location,
                                                levels = c("tumour","overlying dura","peripheral dura","1cm dura", "2cm dura", "GBM"))

myeloid_spatial_pseudobulk_z_long <- myeloid_spatial_pseudobulk_z %>%
  gather(key = "feature", value = "expression", -location)  # Reshape data to long format

ggplot(myeloid_spatial_pseudobulk_z_long, aes(x = location, y = expression, fill = location)) +
  geom_boxplot(outlier.shape = NA) +  
  facet_wrap(~ feature, scales = "free_y") +  # Create a separate plot for each feature
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +  # Rotate x-axis labels if needed
  labs(x = "Location", y = "Expression", title = "AUCELL") +
  theme_bw()

#### now reassign cells based on top expression, see how the cell assignments vary by location
tmp_spatial <- rbind(seurat_spatial_myeloid$aucell_myeloid_4_25, #cycling
                     seurat_spatial_myeloid$aucell_myeloid_26_38, #IFN
                     seurat_spatial_myeloid$aucell_myeloid_39_41, #EMT
                     seurat_spatial_myeloid$aucell_myeloid_42_48, #tnf
                     seurat_spatial_myeloid$aucell_myeloid_49_64, #il/jakstat
                     seurat_spatial_myeloid$aucell_myeloid_65_105) #myc
index_spatial <- apply(tmp_spatial, 2, which.max)
seurat_spatial_myeloid$index <- index_spatial
DimPlot(seurat_spatial_myeloid, group.by = "index", raster = F)


###plot composition of  cell subtypes by LOCATION
seurat <- seurat_spatial_myeloid
data <- data.frame(index = as.factor(seurat$index), location = seurat$location)
data$location <- substr(data$location,1,1)
data$location <- factor(data$location, levels = c("t","o","p","1","2","n"))

data_summary <- data %>%
  group_by(location, index) %>%
  tally() %>%
  ungroup() %>%
  group_by(location) %>%
  mutate(proportion = n / sum(n))  # Calculate proportion for each index

# Plot stacked barplot with proportions
ggplot(data_summary, aes(x = location, y = proportion, fill = index)) +
  geom_bar(stat = "identity") +  # Stacked bar plot
  scale_y_continuous(labels = scales::percent) +  # Show y-axis as percentages
  labs(x = "Location", y = "Proportion", title = NULL) +
  #scale_fill_brewer(palette = "Set3") +  # Use a nice color palette
  theme_minimal()


################################################################################################################
####FINALLY APPLY EACH MP TO THE INTERNAL REGIONAL DATA TO SEE IF THEY VARY BY SAMPLE REGION
################################################################################################################

seurat_intregional <- readRDS("seurat_internal_regional_bycelltype.rds")

seurat_intregional_lymphoid <- seurat_intregional[["lymphoid"]]
seurat_intregional_endothelial <- seurat_intregional[["endothelial"]]
seurat_intregional_myeloid <- seurat_intregional[["myeloid"]]
seurat_intregional_neoplastic <- seurat_intregional[["neoplastic"]]

aucell_intregional_lymphoid <- AUCell_run(seurat_intregional_lymphoid@assays$RNA$counts,genesets_lymphoid)
seurat_intregional_lymphoid <- aucell.label(aucell_intregional_lymphoid,seurat_intregional_lymphoid,"lymphoid")

aucell_intregional_endothelial <- AUCell_run(seurat_intregional_endothelial@assays$RNA$counts,genesets_endothelial)
seurat_intregional_endothelial <- aucell.label(aucell_intregional_endothelial,seurat_intregional_endothelial,"endothelial")

aucell_intregional_myeloid <- AUCell_run(seurat_intregional_myeloid@assays$RNA$counts,genesets_myeloid)
seurat_intregional_myeloid <- aucell.label(aucell_intregional_myeloid,seurat_intregional_myeloid,"myeloid")

aucell_intregional_neoplastic <- AUCell_run(seurat_intregional_neoplastic@assays$RNA$counts,genesets_neoplastic)
seurat_intregional_neoplastic <- aucell.label(aucell_intregional_neoplastic,seurat_intregional_neoplastic,"neoplastic")


seurat_tmp <- seurat_intregional_myeloid
aucell_features <- grep("^aucell_", colnames(seurat_tmp@meta.data), value = TRUE)
expression_data <- FetchData(seurat_tmp, vars = aucell_features)
expression_data$pt_id <- seurat_tmp$pt_id
expression_data$pt_id2 <- seurat_tmp$pt_id2

p <- list()
f_stat <- list()
for (id in unique(expression_data$pt_id2)){
# Reshape the data for plotting (long format)
  expression_data2 <- expression_data[expression_data$pt_id2 == id,]
  expression_data2 <- expression_data2[,-which(colnames(expression_data2) == "pt_id2")]
  
  f_stat[[id]] <- NULL
  for (mps in colnames(expression_data2)[!colnames(expression_data2) == "pt_id"]){
    fit <- aov(expression_data2[,mps] ~ expression_data2$pt_id)
    f_stat[[id]] <- c(f_stat[[id]], summary(fit)[[1]]$`F value`[1])
  }
  names(f_stat[[id]]) <- colnames(expression_data2)[!colnames(expression_data2) == "pt_id"]
  expression_data_long <- expression_data2 %>%
  gather(key = "feature", value = "expression", -pt_id)  # Reshape data to long format

  expression_data_long$feature <- factor(expression_data_long$feature, levels = aucell_features)
# Step 5: Create a plot for each feature
p[[id]] <- ggplot(expression_data_long, aes(x = pt_id, y = expression, fill = pt_id)) +
  geom_boxplot(outlier.shape = NA) +  # You can also use geom_violin() for violin plots
  facet_wrap(~ feature, scales = "free_y") +  # Create a separate plot for each feature
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +  # Rotate x-axis labels if needed
  labs(x = NULL, y = NULL, title = NULL) +
  theme_minimal() +
  theme(
    axis.text.x = element_blank(),
    legend.position = "none",         #  Removes the legend
    plot.title = element_blank(),
    strip.text = element_blank() #  Removes main title
  )
}


#example plots
ggplot(expression_data_long[which(expression_data_long$feature == "aucell_neoplastic_32_33"),], aes(x = pt_id, y = expression, fill = pt_id)) +
  geom_boxplot() +  # You can also use geom_violin() for violin plots
  theme_bw() + 
  scale_fill_manual(values = c("#12537F","#1f77b4", "#5E9FDC"))


###F statistic
f_stat2 <- as.data.frame(f_stat)
f_stat2$mps <- rownames(f_stat2)
df_long <- f_stat2 %>%
  pivot_longer(
    cols = -mps,
    names_to = "patient",
    values_to = "value"
  )

ggplot(df_long, aes(x = mps, y = value, fill = patient)) +
  geom_bar(stat = "identity", position = "dodge") +
  labs(x = "Gene Program", y = "Expression", title = "Grouped Barplot by Patient") +
  theme_minimal()


base_colors <- c("#1f77b4", "#ff7f0e", "#2ca02c", "#d62728")
ggplot(df_long, aes(x = patient, y = value, fill = patient)) +
  geom_boxplot() + geom_jitter() + theme_bw() +
  labs(x = "Sample", y = "F-Statistic", title = NULL) + scale_fill_manual(values = base_colors)



##################################################################################################
##compare genes from different genesets
##################################################################################################
# Initialize result matrix
list1 <- genesets_myeloid[-1]
list2 <- genesets_lymphoid
result_matrix <- matrix(
  nrow = length(list1),
  ncol = length(list2),
  dimnames = list(names(list1), names(list2))
)

# Loop through all combinations
for (i in seq_along(list1)) {
  for (j in seq_along(list2)) {
    genes_i <- list1[[i]]
    genes_j <- list2[[j]]
    intersect_len <- length(intersect(genes_i, genes_j))
    union_len <- length(union(genes_i, genes_j))
    result_matrix[i, j] <- intersect_len / union_len
  }
}
result_matrix
pheatmap(result_matrix,
         border_color = "black",
         number_color = "black",
         cluster_rows = F,
         cluster_cols = F,
         display_numbers = F)


##get specific p values
library(jaccard)
vec1 = list1[[1]]
vec2 = list2[[2]]
all_items <- unique(c(vec1, vec2))

# Convert character vectors to binary format
bin_vec1 <- as.integer(all_items %in% vec1)
bin_vec2 <- as.integer(all_items %in% vec2)

# Perform the Jaccard test get p values
jaccard.test(bin_vec1, bin_vec2, method = "exact", verbose = T)