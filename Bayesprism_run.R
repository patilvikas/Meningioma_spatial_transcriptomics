################################################################################################
###Run Bayseprism for bulk RNA deconvolution
################################################################################################

library(BayesPrism)
mem.maxVSize(10e10)
#INPUT AND CLEAN DATA
seurat_filtered <- readRDS("seurat_filtered.rds")
load("RNA_counts.rda", verbose = T) #bulk RNA counts

bk.dat <- as.matrix(t(rna_all2))
sc.dat <- as.matrix(t(seurat_filtered@assays$RNA$counts))

cell.type.labels <- seurat_filtered$cell_type
cell.state.labels <- seurat_filtered$cell_state

#check correlation
plot.cor.phi(input = sc.dat, input.labels = cell.type.labels, cexRow = 0.5, cexCol = 0.5)

#outlier gene filtering
sc.stat <- plot.scRNA.outlier(sc.dat, cell.type.labels = cell.type.labels, species = "hs", return.raw = T)

#same for bulk
bk.stat <- plot.bulk.outlier(bk.dat, sc.dat, cell.type.labels, species = "hs", return.raw = T)

#filter
cat("filtering data \n")
sc.data.filtered <- cleanup.genes(input = sc.dat, input.type = "count.matrix", species = "hs", gene.group = c("Rb","Mrp","other_Rb","chrM","MALAT1","chrX","chrY","act","hb"), exp.cells = 5)

#check gene concordance bulk vs single cell
plot.bulk.vs.sc(sc.input=sc.data.filtered, bulk.input=bk.dat) 

#construct prism object
cat("constructing prism object \n")
myPrism <- new.prism(reference = sc.data.filtered, mixture = bk.dat, input.type = "count.matrix",cell.type.labels = cell.type.labels, cell.state.labels = cell.state.labels, key = "neoplastic", outlier.cut = 0.01, outlier.fraction = 0.1)

#run prism
cat("Running bayesprism \n")
bp.res <- run.prism(prism = myPrism, n.cores=12)