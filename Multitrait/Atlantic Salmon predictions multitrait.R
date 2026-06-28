#install.packages("ASRgenomics")
rm(list = ls())
library(tidyverse)
library(BGLR)
library(SKM)
library(ASRgenomics)

rm(list=ls())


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
# GLOBALS


dataset <- "Salmon"

iterations_number <- 15000
burn_in <- 5000

Traits <- c(
  "mean_gill_score",
  "amoebic_load"
)



K_G <- Geno
# GLOBALS ----------------------------------------------------------------------
dataset <- "Salmon" # "Indica" or "Japonica"
base_results_dir <- "results"
iterations_number <- 15000
burn_in <- 5000
Pheno <- arrange(Pheno,  Line)
Y <- as.matrix(
  Pheno[, Traits]
)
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
#TN=CN[-1]
#K_G <- ZL %*% Geno %*% t(ZL)
K_G <-Geno
Summary_all <- data.frame()

#for(i in 1:10){
  i=1
  set.seed(i)
  
  trn_set <- sample(1:nrow(Pheno),round(nrow(Pheno)*0.7))
  
  Y_na <- Y
  
  Y_na[-trn_set, ] <- NA
  
  ETA <- list(list(K = K_G,model = "RKHS"))
  
  fit <- Multitrait(
    y = Y_na,
    ETA = ETA,
    nIter = iterations_number,
    burnIn = burn_in,
    verbose = FALSE
  )
  
  Pred <- fit$ETAHat
  

  #mean_gill_score
  Observed_HW <- Y[-trn_set,1]
  Pred_HW     <- Pred[-trn_set,1]
  
  COR_HW <- cor(Observed_HW, Pred_HW)
  
  MSE_HW <- mean((Observed_HW - Pred_HW)^2)
  
  NRMSE_HW <- sqrt(MSE_HW) /mean(Observed_HW)
  #amoebic_load
  Observed_FY <- Y[-trn_set,2]
  Pred_FY     <- Pred[-trn_set,2]
  
  COR_FY <- cor(Observed_FY, Pred_FY)
  
  MSE_FY <- mean((Observed_FY - Pred_FY)^2)
  
  NRMSE_FY <- sqrt(MSE_FY) / mean(Observed_FY)
  
  #G
  Summary_all <- rbind(
    Summary_all,
    
    data.frame(
      Data = dataset,
      Trait = "mean_gill_score",
      Fold = i,
      COR = COR_HW,
      MSE = MSE_HW,
      NRMSE = NRMSE_HW
    ),
    
    data.frame(
      Data = dataset,
      Trait = "amoebic_load",
      Fold = i,
      COR = COR_FY,
      MSE = MSE_FY,
      NRMSE = NRMSE_FY
    )
  )
  

#}

write.csv(Summary_all,file="Salmon_Multitrait.csv")
