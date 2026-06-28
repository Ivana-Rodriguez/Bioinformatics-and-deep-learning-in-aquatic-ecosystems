#install.packages("ASRgenomics")
rm(list = ls())
library(SKM)
library(tidyverse)
library(BGLR)
library(ASRgenomics)

data("geno.salmon")
data("pheno.salmon")
data("ped.salmon")
Markers <-geno.salmon
Pheno <-pheno.salmon
PED <-ped.salmon
dim(Markers)
dim(Pheno)
dim(PED)
head(Pheno)
CN=colnames(Pheno)
colnames(Pheno)=c("Line",CN[-1])
MS=scale(Markers)
varMS=apply(MS,2,var)
PosVZ=which(varMS>0)
MSR=MS[,PosVZ]
dim(MSR)
dim(MS)
MSR=data.matrix(MSR)
Geno=MSR%*%t(MSR)/ncol(MSR)
# GLOBALS ----------------------------------------------------------------------
dataset <- "Salmon" # "Indica" or "Japonica"
base_results_dir <- "results"
iterations_number <- 15000
burn_in <- 5000
Pheno <- arrange(Pheno,  Line)
cbind(Pheno$Line,colnames(Geno))
Geno <- Geno[Pheno$Line, Pheno$Line]
dim(Geno)
cbind(Pheno$Line,colnames(Geno))
best_lines_match <- function(Data, proportion = 0.1) {
  best_lines_number <- floor(nrow(Data) * proportion)
  
  best_lines <- Data %>%
    arrange(desc(Observed)) %>%
    slice(seq(best_lines_number)) %>%
    pull(Line) %>%
    as.character()
  
  predicted_lines <- Data %>%
    arrange(desc(Predicted)) %>%
    slice(seq(best_lines_number)) %>%
    pull(Line) %>%
    as.character()
  
  percentage_matching <- sum(predicted_lines %in% best_lines) /
    best_lines_number *
    100
  
  return(percentage_matching)
}


ZL <- model.matrix(~ 0 + Line, data = Pheno)
TN=CN[-1]
#K_G <- ZL %*% Geno %*% t(ZL)
K_G <-Geno
Summary_all=data.frame()
for (t in 1:2) {
#  t=1
  trait <- TN[t]
  y <- Pheno[[trait]]
  Summary_Traits=data.frame()
 for (i in 1:10) {
#  i=1
  set.seed(i)
  trn_set=sample(1:nrow(Pheno),round(nrow(Pheno)*0.7))
  
  # MODEL 1 ------------------------------------------------------------------
  ETA1 <- list(
    Lines = list(model = "RKHS", K = K_G)
  )
  y_na=y
  y_na[-trn_set]=NA
  model_f1 <- BGLR::BGLR(
    y = y_na,
    ETA = ETA1,
    response_type = "gaussian",
    nIter = iterations_number,
    burnIn = burn_in,
    verbose = FALSE
  )
  Predicted <- model_f1$yHat[-trn_set]
  Observed=y[-trn_set]
  
  APC = cor(Observed, Predicted)
  MSE = mse(Observed, Predicted)
  NRMSE = nrmse(Observed, Predicted)
  Pm_model_1 <- data.frame(Line=Pheno$Line[-trn_set],Observed=Observed, Predicted=Predicted)
  #Data_Conv[1:766,]
  Best10=best_lines_match(Data=Pm_model_1,proportion = 0.1)
  Best10
  Best20=best_lines_match(Data=Pm_model_1,proportion = 0.2)
  Best20
  Best30=best_lines_match(Data=Pm_model_1,proportion = 0.3)
  Best30
  
  ST=data.frame(Data=dataset,Trait=trait,Fold=i, COR=APC,MSE=MSE,NRMSE=NRMSE,Best10=Best10,Best20=Best20,Best30=Best30)
  Summary_Traits=rbind(Summary_Traits,ST)
  
  }
Summary_all=rbind(Summary_all,Summary_Traits)
}
Summary_all
write.csv(Summary_all,file="Salmon_Predictions.csv")
