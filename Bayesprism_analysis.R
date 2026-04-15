library(BayesPrism)
library(reshape2)
library(gridExtra)
library(survival)
library(survminer)
library(forestmodel)
library(GSVA)
library(edgeR)


theta <- get.fraction(bp=bp.res, which.theta = "final",state.or.type = "type")
theta <- as.data.frame(theta)
expr <- get.exp(bp=bp.res, state.or.type = "type")


######################################################################################################
#look at boxplot by MG in bulk RNA
######################################################################################################
load("RNA_counts_matchingpheno.rds", verbose = T)

identical(rownames(theta),rownames(clinical_final))
theta$mg <- as.factor(clinical_final$coca_final)
theta2 <- theta[!(theta$mg %in% c("unclassified")),]
theta2 <- theta2[!(is.na(theta2$mg)),]
clinical_final2 <- clinical_final[rownames(theta2),]
theta2$grade <- as.factor(clinical_final2$Grade)

#Plot cell abundance by MG
p1 = ggplot(theta2, aes(x = mg, group = mg, y = neoplastic, fill = mg)) + geom_boxplot(outlier.shape = NA) + theme_bw() + theme(legend.position = "none",axis.text.x = element_blank(), plot.title = element_text(size = 50),
                                                                                                                              axis.text.y = element_text(size = 30)) + labs(title = "Neoplastic", x = NULL, y = NULL) + scale_fill_manual(values = c("red2","dodgerblue3","forestgreen","orange2")) + ylim(0.7,1)
p2 = ggplot(theta2, aes(x = mg, group = mg, y = myeloid, fill = mg)) + geom_boxplot(outlier.shape = NA) + theme_bw() + theme(legend.position = "none",axis.text.x = element_blank(), plot.title = element_text(size = 50),
                                                                                                                                axis.text.y = element_text(size = 30)) + labs(title = "Myeloid", x = NULL, y = NULL) + scale_fill_manual(values = c("red2","dodgerblue3","forestgreen","orange2")) + ylim(0,0.3)
p3 = ggplot(theta2, aes(x = mg, group = mg, y = endothelial, fill = mg)) + geom_boxplot(outlier.shape = NA) + theme_bw() + theme(legend.position = "none",axis.text.x = element_blank(), plot.title = element_text(size = 50),
                                                                                                                             axis.text.y = element_text(size = 30)) + labs(title = "Endothelial", x = NULL, y = NULL) + scale_fill_manual(values = c("red2","dodgerblue3","forestgreen","orange2")) + ylim(0,0.05)
p4 = ggplot(theta2, aes(x = mg, group = mg, y = lymphoid, fill = mg)) + geom_boxplot(outlier.shape = NA) + theme_bw() + theme(legend.position = "none",axis.text.x = element_blank(), plot.title = element_text(size = 50),
                                                                                                                                 axis.text.y = element_text(size = 30)) + labs(title = "Lymphoid", x = NULL, y = NULL) + scale_fill_manual(values = c("red2","dodgerblue3","forestgreen","orange2")) + ylim(0,0.025)

######################################################################################################
#now cell type specific expression
######################################################################################################
expr_neoplastic <- t(expr2[,,1])
expr_myeloid <- t(expr2[,,2])
expr_endothelial <- t(expr2[,,3])
expr_lymphoid <- t(expr2[,,4])


#convert to log2CPM
dge <- DGEList(counts = expr_myeloid)
dge <- calcNormFactors(dge)  # TMM normalization
log2cpm_myeloid <- edgeR::cpm(dge, log = TRUE, prior.count = 1)  # Prior count stabilizes low counts

dge <- DGEList(counts = expr_neoplastic)
dge <- calcNormFactors(dge)  # TMM normalization
log2cpm_neoplastic <- edgeR::cpm(dge, log = TRUE, prior.count = 1)  # Prior count stabilizes low counts

dge <- DGEList(counts = expr_lymphoid)
dge <- calcNormFactors(dge)  # TMM normalization
log2cpm_lymphoid <- edgeR::cpm(dge, log = TRUE, prior.count = 1)  # Prior count stabilizes low counts

dge <- DGEList(counts = expr_endothelial)
dge <- calcNormFactors(dge)  # TMM normalization
log2cpm_endothelial <- edgeR::cpm(dge, log = TRUE, prior.count = 1)  # Prior count stabilizes low counts


##Score cell states with ssGSEA
ssgsea_bulk_myeloid1 <- ssgseaParam(log2cpm_myeloid, genesets_myeloid[-1])
ssgsea_bulk_myeloid <- gsva(ssgsea_bulk_myeloid1)

ssgsea_bulk_lymphoid1 <- ssgseaParam(log2cpm_lymphoid, genesets_lymphoid)
ssgsea_bulk_lymphoid <- gsva(ssgsea_bulk_lymphoid1)

ssgsea_bulk_endothelial1 <- ssgseaParam(log2cpm_endothelial, genesets_endothelial)
ssgsea_bulk_endothelial <- gsva(ssgsea_bulk_endothelial1)

ssgsea_bulk_neoplastic1 <- ssgseaParam(log2cpm_neoplastic, genesets_neoplastic)
ssgsea_bulk_neoplastic <- gsva(ssgsea_bulk_neoplastic1)



######################################################################################################
#Myeloid MP expression by MG (bulk RNA data)
######################################################################################################
df <- data.frame(mg = gsub("COCA","",clinical_final2$coca_final), grade = as.factor(clinical_final2$Grade),  mp1 = ssgsea_bulk_myeloid[1,],
                 mp2 = ssgsea_bulk_myeloid[2,], mp3 = ssgsea_bulk_myeloid[3,], mp4 = ssgsea_bulk_myeloid[4,]
                 , mp5 = ssgsea_bulk_myeloid[5,], mp6 = ssgsea_bulk_myeloid[6,])
p1 = ggplot(df, aes(x = mg, y= mp1, fill = mg)) + geom_boxplot(outlier.shape = NA) + theme_bw() + theme(legend.position = "none") + scale_fill_manual(values = c("red2","dodgerblue3","forestgreen","orange2")) + labs(title = NULL, x = NULL, y = NULL) + theme(axis.text.y = element_text(size = 14), axis.text.x = element_text(size = 20))   # Increase y-axis tick label size)# + ylim(-10,20)
p2 = ggplot(df, aes(x = mg, y= mp2, fill = mg)) + geom_boxplot(outlier.shape = NA) + theme_bw() + theme(legend.position = "none") + scale_fill_manual(values = c("red2","dodgerblue3","forestgreen","orange2")) + labs(title = NULL, x = NULL, y = NULL) + theme(axis.text.y = element_text(size = 14), axis.text.x = element_text(size = 20))# + ylim(-10,10)
p3 = ggplot(df, aes(x = mg, y= mp3, fill = mg)) + geom_boxplot(outlier.shape = NA) + theme_bw() + theme(legend.position = "none") + scale_fill_manual(values = c("red2","dodgerblue3","forestgreen","orange2"))  + ylim(0.17,0.35) + labs(title = NULL, x = NULL, y = NULL) + theme(axis.text.y = element_text(size = 14), axis.text.x = element_text(size = 20))
p4 = ggplot(df, aes(x = mg, y= mp4, fill = mg)) + geom_boxplot(outlier.shape = NA) + theme_bw() + theme(legend.position = "none") + scale_fill_manual(values = c("red2","dodgerblue3","forestgreen","orange2"))  + ylim(0.4,0.75) + labs(title = NULL, x = NULL, y = NULL) + theme(axis.text.y = element_text(size = 14), axis.text.x = element_text(size = 20))
p5 = ggplot(df, aes(x = mg, y= mp5, fill = mg)) + geom_boxplot(outlier.shape = NA) + theme_bw() + theme(legend.position = "none") + scale_fill_manual(values = c("red2","dodgerblue3","forestgreen","orange2"))  + ylim(0.45,0.7) + labs(title = NULL, x = NULL, y = NULL) + theme(axis.text.y = element_text(size = 14), axis.text.x = element_text(size = 20))
p6 = ggplot(df, aes(x = mg, y= mp6, fill = mg)) + geom_boxplot(outlier.shape = NA) + theme_bw() + theme(legend.position = "none") + scale_fill_manual(values = c("red2","dodgerblue3","forestgreen","orange2"))  + ylim(0.6,0.8) + labs(title = NULL, x = NULL, y = NULL) + theme(axis.text.y = element_text(size = 14), axis.text.x = element_text(size = 20))


###Now by WHO GRADE
df2 <- df[!is.na(df$grade),]
p1 = ggplot(df2, aes(x = grade, y= mp1, fill = grade)) + geom_boxplot(outlier.shape = NA) + theme_bw() + theme(legend.position = "none") + scale_fill_manual(values = c("#1973BB","#EDC01C","#868686")) + labs(title = NULL, x = NULL, y = NULL) + theme(axis.text.y = element_text(size = 14), axis.text.x = element_text(size = 20))   # Increase y-axis tick label size)# + ylim(-10,20)
p2 = ggplot(df2, aes(x = grade, y= mp2, fill = grade)) + geom_boxplot(outlier.shape = NA) + theme_bw() + theme(legend.position = "none") + scale_fill_manual(values = c("#1973BB","#EDC01C","#868686")) + labs(title = NULL, x = NULL, y = NULL) + theme(axis.text.y = element_text(size = 14), axis.text.x = element_text(size = 20))# + ylim(-10,10)
p3 = ggplot(df2, aes(x = grade, y= mp3, fill = grade)) + geom_boxplot(outlier.shape = NA) + theme_bw() + theme(legend.position = "none") + scale_fill_manual(values = c("#1973BB","#EDC01C","#868686"))  + ylim(0.17,0.35) + labs(title = NULL, x = NULL, y = NULL) + theme(axis.text.y = element_text(size = 14), axis.text.x = element_text(size = 20))
p4 = ggplot(df2, aes(x = grade, y= mp4, fill = grade)) + geom_boxplot(outlier.shape = NA) + theme_bw() + theme(legend.position = "none") + scale_fill_manual(values = c("#1973BB","#EDC01C","#868686"))  + ylim(0.4,0.75) + labs(title = NULL, x = NULL, y = NULL) + theme(axis.text.y = element_text(size = 14), axis.text.x = element_text(size = 20))
p5 = ggplot(df2, aes(x = grade, y= mp5, fill = grade)) + geom_boxplot(outlier.shape = NA) + theme_bw() + theme(legend.position = "none") + scale_fill_manual(values = c("#1973BB","#EDC01C","#868686"))  + ylim(0.45,0.7) + labs(title = NULL, x = NULL, y = NULL) + theme(axis.text.y = element_text(size = 14), axis.text.x = element_text(size = 20))
p6 = ggplot(df2, aes(x = grade, y= mp6, fill = grade)) + geom_boxplot(outlier.shape = NA) + theme_bw() + theme(legend.position = "none") + scale_fill_manual(values = c("#1973BB","#EDC01C","#868686"))  + ylim(0.6,0.8) + labs(title = NULL, x = NULL, y = NULL) + theme(axis.text.y = element_text(size = 14), axis.text.x = element_text(size = 20))




######################################################################################################
#Influence on PFS
######################################################################################################
clinical_final3 <- clinical_final2[!is.na(clinical_final2$PFS_y),]
clinical_final3 <- clinical_final3[-which(clinical_final3$PFS_y == 0),]

surv <- Surv(clinical_final3$PFS_y,clinical_final3$Recurrence)

ssgsea_combined <- rbind(as.data.frame(ssgsea_bulk_myeloid), as.data.frame(ssgsea_bulk_neoplastic), as.data.frame(ssgsea_bulk_lymphoid), as.data.frame(ssgsea_bulk_endothelial))
rownames(ssgsea_combined) = c(paste0("myeloid_",rownames(ssgsea_bulk_myeloid)),
                           paste0("neoplastic_",rownames(ssgsea_bulk_neoplastic)),
                           paste0("lymphoid_",rownames(ssgsea_bulk_lymphoid)),
                           paste0("endothelial_",rownames(ssgsea_bulk_endothelial)))
ssgsea_combined <- as.data.frame(t(ssgsea_combined))
ssgsea_combined$MG <- as.numeric(gsub("COCA","",clinical_final2$coca_final))
ssgsea_combined <- data.matrix(ssgsea_combined)

ssgsea_combined2 <- ssgsea_combined[rownames(clinical_final3),]

set.seed(123)
test <- getfeatures(x = ssgsea_combined2, y = surv, alpha = 0.05, trainalpha = T, type = "min")
names <- test[[1]]



cox_df <- data.frame(time = clinical_final3$PFS_y, status = clinical_final3$Recurrence, 
                     mg = as.factor( clinical_final2$coca_final), 
                     ssgsea1 = ssgsea_combined2[,names[1]],
                     ssgsea2 = ssgsea_combined2[,names[2]],
                     ssgsea3 = ssgsea_combined2[,names[3]],
                     ssgsea4 = ssgsea_combined2[,names[4]],
                     ssgsea5 = ssgsea_combined2[,names[5]],
                     ssgsea6 = ssgsea_combined2[,names[6]],
                     ssgsea7 = ssgsea_combined2[,names[7]],
                     who = as.factor(clinical_final2$Grade),
                     methylome = clinical_final2$methylome_recurrence)


cox1 <- coxph(Surv(time,status) ~ mg, data = cox_df, x= T, y = T)
cox2 <- coxph(Surv(time,status) ~ who, data = cox_df, x= T, y = T)
cox3 <- coxph(Surv(time,status) ~ ssgsea1 + ssgsea2 + ssgsea3 + ssgsea4 + ssgsea5 + ssgsea6 + ssgsea7 + mg, data = cox_df, x= T, y = T)

# Compute prediction error curve (includes Brier score)
library(pec)
brier_compare <- pec(
  object = list(
    "MG" = cox1,
    "WHO" = cox2,
    "allMP + MG" = cox3),
  formula = Surv(time, status) ~ ssgsea1 + ssgsea2 + ssgsea3 + ssgsea4 + ssgsea5 +ssgsea6+ ssgsea7 + mg + who,
  data = cox_df,
  times = seq(0, 15, by = 0.1),
  cens.model = "cox",
  exact = T,
  reference = F
)
plot(brier_compare, xlab = "Time", ylab = "Brier score", legend = T, xlim= c(0,15), ylim = c(0,0.22))

##get integrated brier scores (subset the time first)
max_time <- 15
idx <- brier_compare$time <= max_time
# Create a filtered pec object for plotting
brier_compare_filtered <- brier_compare
brier_compare_filtered$time <- brier_compare$time[idx]
brier_compare_filtered$AppErr <- lapply(brier_compare$AppErr, function(mat) {
  if (is.matrix(mat)) {
    mat[idx, , drop=FALSE]
  } else if (is.vector(mat)) {
    mat[idx]
  } else {
    stop("Unexpected data structure in AppErr")
  }
})
ibs_values <- crps(brier_compare)
print(ibs_values)
crps(brier_compare_filtered)


######################################################################################################
#Multivariable Cox regression models
######################################################################################################

methylome_model <- readRDS("methylation_PFS_prediction.rds")
identical(rownames(methylome_model), clinical_final3$IDAT)
clinical_final3$outcome_model <- methylome_model$prediction

data_sel <- ssgsea_combined[, names[-8]] # not including MG - cell state model only
cox_fit <- coxph(surv ~ ., data = as.data.frame(data_sel))

# Extract coefficients 
w <- coef(cox_fit)

# Compute risk score per sample
risk_score <- as.matrix(data_sel) %*% w

#optimize threshold
label <- as.numeric(clinical_final3$Recurrence == 1 & clinical_final3$PFS_y < 5)
opt_cut <- cutpointr(
  x = as.numeric(risk_score),          # continuous predictor
  class = label,      # binary outcome
  method = maximize_metric, 
  metric = youden,   # use Youden index
  pos_class = 1      # positive class (important!)
)
cutoff <- opt_cut$optimal_cutpoint

cutoff_methylation <- 0.398
cutoff_ics <- 7.051


clinical_final3$ics_score <- risk_score
clinical_final3$ics_score_binary <- as.numeric(risk_score > cutoff_ics)
clinical_final3$outcome_model_binary <- as.numeric(clinical_final3$outcome_model > cutoff_methylation)

fit <- coxph(Surv(PFS_y, Recurrence) ~ ics_score_binary + EOR + as.factor(Grade) + as.factor(coca_final), data = clinical_final3, x= T, y = T)
forest_model(fit) 


kmfit1 <- survfit(Surv(PFS_y, Recurrence) ~ ics_score_binary + outcome_model_binary, data = clinical_final3)
kmfit2 <- survfit(Surv(PFS_y, Recurrence) ~ ics_score_binary + coca_final, data = clinical_final3)


ggsurvplot(kmfit1, data = clinical_final3, xlim = c(0,10), pval = F, pval.coord = c(6, 0.9), risk.table = T, conf.int = F, size = 0.8,censor = F,
           surv.median.line = "v",break.time.by = 2, title = "", legend.title = "", legend.labs = c("lowlow","highlow","lowhigh","highhigh"),
           palette = c("black","#000000","red", "#FF0000"), linetype = c(1,2,1,2), tables.theme = theme_cleantable(), risk.table.col="strata")


ggsurvplot(kmfit2, data = clinical_final3, xlim = c(0,10), pval = F, pval.coord = c(6, 0.9), risk.table = T, conf.int = F, size = 0.8, censor = F,
           surv.median.line = "v",break.time.by = 2, title = "", legend.title = "", legend.labs = c("MG1low","MG2low","MG3low","MG4low","MG1high","MG2high","MG3high","MG4high"),
           palette = c("red2","dodgerblue3","forestgreen", "orange2", "#EE0000", "#1874CD", "#228B22","#EE9A00"), linetype = c(1,1,1,1,2,2,2,2), tables.theme = theme_cleantable(), risk.table.col="strata")






