library(CellChat)
library(Seurat)
library(patchwork)
library(future)
library(NMF)
library(ggalluvial)
library(reticulate)


cellchat <- createCellChat(object = seurat_filtered, group.by = "cell_type2")

#bring in RL database (can subset or use all, here using all)
CellChatDB <- CellChatDB.human # use CellChatDB.mouse if running on mouse data

cellchat <- subsetData(cellchat) 

cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)

#find interactions and networks
cellchat <- computeCommunProb(cellchat) 
cellchat <- filterCommunication(cellchat, min.cells = 50)
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)


pathways1 <- c("SPP1","FN1", "ADGRE", "GALECTIN", "Prostaglandin","Cholesterol","IGF","GRN","WNT","ncWNT")
pathways2 <- c("APP","COLLAGEN", "LAMININ", "FN1","BMP")

cellchat@net$LRs
cd44_lrs <- cellchat@net$LRs[grepl("_CD44$", cellchat@net$LRs)]
cd44_lrs <- c(cd44_lrs, "APP_CD74","APP_SORL1")
cd44_lrs <- data.frame(cd44_lrs)
colnames(cd44_lrs) <- "interaction_name"

netVisual_bubble(cellchat, remove.isolate = F, signaling = pathways.show, thresh = 0.01, sources.use = c("myeloid_1","myeloid_2","myeloid_3","myeloid_4","myeloid_5","myeloid_6"), targets.use = "neoplastic", dot.size.min = 2, dot.size.max = 5)
netVisual_bubble(cellchat, remove.isolate = F, thresh = 0.01, targets.use = c("myeloid_1","myeloid_2","myeloid_3","myeloid_4","myeloid_5","myeloid_6"), sources.use = c("neoplastic"), pairLR.use = cd44_lrs, dot.size.min = 2, dot.size.max = 5)

