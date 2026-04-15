##this takes the sample-wise output from the bin2cell_myeloid_neighborhood_neoplastic_expression.R script

library(Matrix)
library(coop) 
library(qlcMatrix)
library(pheatmap)

##first join objects from sample-wise analysis 
files <- list.files("rl_tmp_50um/")

out <- list()
for (file in files){
  print(file)
  out[[file]] = readRDS(paste0("objects/rl_tmp_50um/",file))
}

expr <- lapply(out, function(x) as(x$neoplastic_expr_matrix, "dgCMatrix")) #sparsify neoplastic  expression
common_genes <- Reduce(intersect, lapply(expr, rownames)) 
expr <- lapply(expr, function(x) x[common_genes, , drop = FALSE]) #subset to common genes
combined_expr <- Reduce(function(x, y) cbind(x, y), expr) # combine into a single expression matrix

mps <- lapply(out, function(x) x$myeloid_MPs)
combined_mps <- do.call(rbind, mps)

rm(out)
gc()

###now compare correlated neoplastic genes and myeloid MPs

# Step 1: Create a binary matrix where values > 0.1 are marked as 1, others as 0
binary_expr <- corr > 0.1

# Step 2: Create a matrix to store the pairwise overlaps
overlap_matrix <- matrix(NA, nrow = 6, ncol = 6)

# Fill the overlap matrix with the ratio of intersected genes to the smallest number of selected genes
for (i in 1:6) {
  for (j in i:6) {  # Only calculate upper triangular part (symmetry)
    # Identify genes that are > 0.1 in both columns i and j
    genes_i <- rownames(binary_expr)[binary_expr[, i] == 1]
    genes_j <- rownames(binary_expr)[binary_expr[, j] == 1]
    
    # Find intersection of genes between columns i and j
    intersect_genes <- intersect(genes_i, genes_j)
    
    # Calculate the overlap ratio: intersection size / min number of selected genes
    overlap_ratio <- length(intersect_genes) / min(length(genes_i), length(genes_j))
    #overlap_ratio <- length(intersect_genes) / length(union(genes_i,genes_j)) #JACCARD
    
    # Store the overlap ratio in the matrix (symmetric)
    overlap_matrix[i, j] <- overlap_ratio
    overlap_matrix[j, i] <- overlap_ratio
  }
}


colnames(overlap_matrix) = rownames(overlap_matrix) = colnames(corr)

# Step 3: Plot the overlap matrix as a heatmap
pheatmap(overlap_matrix, 
         cluster_rows = FALSE, cluster_cols = FALSE, 
         display_numbers = TRUE, 
         main = "Gene Expression Overlap Heatmap",
         legend = TRUE, 
         color = colorRampPalette(c("white", "blue"))(100),
         cellwidth = 40, cellheight = 40)


##now intersect with the myeloid/neoplastic MPs
geneset <- genesets_myeloid[-1]
overlap_matrix2 <- matrix(NA, nrow = 6, ncol = length(geneset))

# Fill the overlap matrix with the ratio of intersected genes to the smallest number of selected genes
for (i in 1:6) {
  for (j in 1:length(geneset)) {  # Only calculate upper triangular part (symmetry)
    # Identify genes that are > 0.1 in both columns i and j
    genes_i <- rownames(binary_expr)[binary_expr[, i] == 1]
    genes_j <- geneset[[j]]
    
    # Find intersection of genes between columns i and j
    intersect_genes <- intersect(genes_i, genes_j)
    
    # Calculate the overlap ratio: intersection size / min number of selected genes
    overlap_ratio <- length(intersect_genes) / min(length(genes_i), length(genes_j))
    #overlap_ratio <- length(intersect_genes) / length(union(genes_i,genes_j))
    
    # Store the overlap ratio in the matrix (symmetric)
    overlap_matrix2[i, j] <- overlap_ratio
  }
}
colnames(overlap_matrix2) = names(geneset)
rownames(overlap_matrix2) = colnames(corr)

pheatmap(overlap_matrix2, 
         number_color = "black",
         border_color = "black",
         cluster_rows = FALSE, cluster_cols = FALSE, 
         display_numbers = F, 
         legend = TRUE,
         color = colorRampPalette(c("white", "darkblue"))(100),
         breaks = seq(0, 0.8, length.out = 101))
