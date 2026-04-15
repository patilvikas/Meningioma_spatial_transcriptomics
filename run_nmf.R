# ---------------------------------------------------------------------------------------------------------------
# Module 1. Identifying discrete and continuous patterns of expression heterogeneity within cell lines and tumors
# ---------------------------------------------------------------------------------------------------------------

# The folliwing code will take several hours to run, so run each sample as a separate batch 

# **************************************************************************

#read in command arguments - arg1 is tumour name and arg2 is type of cell (all,malignant,nonmalignant)
options(future.globals.maxSize = 100 * 1024^3)

library(NMF)
library(bigmemory)
library(parallelMap)
parallelMap::parallelStart("multicore", cpus = 12)


nmf_programs <- function(cpm, is.log=F, rank, method="snmf/r", seed=1) {
  
  if(is.log==F) CP100K_log <- log2((cpm/10) + 1) else CP100K_log <- cpm
  CP100K_log <- CP100K_log[apply(CP100K_log, 1, function(x) length(which(x > 3.5)) > ncol(CP100K_log)*0.02),]
  CP100K_log <- CP100K_log - rowMeans(CP100K_log)
  CP100K_log[CP100K_log < 0] <- 0
  
  nmf_programs <- nmf(CP100K_log, rank=rank, method=method, seed=seed, .options = list(parallel = TRUE))
  
  nmf_programs_scores <- list(w_basis=basis(nmf_programs), h_coef=t(coef(nmf_programs)))
  
  return(nmf_programs_scores)
}


# ******************************************************************************************** 
# Identifying heterogeneity programs using nonnegative matrix factorization - cell lines
# (i.e. continuous + discrete heterogeneity) 


w <- NULL
h <- NULL
for(j in 6:9) {
  n <- nmf_programs(expr_CAM[[file]], rank=j)
  colnames(n$w_basis) <- paste0(j, ".", 1:j)
  colnames(n$h_coef) <- paste0(j, ".", 1:j)
  w <- cbind(w, n$w_basis)
  h <- cbind(h, n$h_coef)
  print(j)
}
saveRDS(w, paste0(outdir,"nmf_w_basis_",file,".rds"))
saveRDS(h, paste0(outdir,"nmf_h_coef_",file,".rds"))


