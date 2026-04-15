library(infercnv)
data(infercnv_genes_example)
library(Seurat)

cat("loading in the data \n")
dura <- readRDS("Seurat_dura_control.rds")
seurat <- readRDS("seurat_filtered.rds")

cat("preparing objects \n")
int <- intersect(rownames(dura@assays$RNA$counts),rownames(seurat@assays$RNA$counts))
rawGAll <- cbind(seurat@assays$RNA$counts[int,],dura@assays$RNA$counts[int,])

#prepare the data frame in required format
ano1 = data.frame("CellName" = c(colnames(seurat),colnames(dura)), 
                  "Sample" =  c(seurat$pt_id,dura$pt_id), 
                  "Cell" = c(sapply(strsplit(colnames(seurat), "_"), "[[", 2),
                             sapply(strsplit(colnames(dura), "_"), "[[", 2)),
                  "Cluster" =  c(seurat$seurat_clusters,rep("dura",ncol(dura))))
  

ano2<-cbind(paste0(ano1[,2],"_",ano1[,4]),ano1[,4])
rownames(ano2)<-as.character(ano1[,1])

if(ncol(seurat) > 10000){ #downsample if needed
s1<-sample(1:nrow(ano2),round(nrow(ano2)/5),replace = F)
ano2<-ano2[s1,]
}
rawGAll<-rawGAll[,match(rownames(ano2),colnames(rawGAll))]

n1<-names(table(ano2[,2]))
ano4<-as.matrix(ano2[,2]) 
r1 <- "dura"

dir <- "InferCNVs_dura_control"
infercnv_obj = CreateInfercnvObject(
  raw_counts_matrix = rawGAll,
  annotations_file=as.data.frame(ano4),
  gene_order_file=infercnv_genes_example,
  ref_group_names=r1)
dir.create(dir)
write.table(r1,paste0("./",dir,"/ReferenceClusters.txt"),sep = "\t",row.names = F)

cat("starting the run \n")
infercnv_obj_default = infercnv::run(
  infercnv_obj,
  cutoff=0.1,
  out_dir=dir,
  cluster_by_groups=TRUE, 
  plot_steps=FALSE,
  denoise=TRUE,
  HMM=FALSE,
  no_prelim_plot=TRUE,
  png_res=1,
  no_plot=TRUE)


obj1<-readRDS(paste0("./",dir,"/run.final.infercnv_obj"))
plot_cnv(obj1,paste0("./",dir,"/"),output_filename = "FinalCNVpdf",output_format = "pdf")
