#install.packages("ASRgenomics")
rm(list = ls())
library(tidyverse)
library(BGLR)
library(SKM)
library(ASRgenomics)

rm(list=ls())

# ============================
# PHENOTYPES
# ============================

Pheno <- read.delim(
  "pheno.txt",
  header = TRUE,
  stringsAsFactors = FALSE
)

# ============================
# GENOTYPES
# ============================

RawGeno <- read.table(
  "genotypes.txt",
  colClasses = c("character","character")
)

IDs <- RawGeno$V1

Markers <- do.call(
  rbind,
  strsplit(RawGeno$V2, "")
)

Markers <- apply(Markers, 2, as.numeric)

rownames(Markers) <- IDs

rm(RawGeno)

# ============================
# MATCH PHENO + GENO
# ============================

common_ids <- intersect(
  as.character(Pheno$Animal_ID),
  rownames(Markers)
)

Pheno <- Pheno[
  match(common_ids,
        as.character(Pheno$Animal_ID)),
]

Markers <- Markers[
  common_ids,
]

stopifnot(
  all(
    as.character(Pheno$Animal_ID) ==
      rownames(Markers)
  )
)

# ============================
# BUILD G MATRIX
# (igual que salmon)
# ============================

MS = scale(Markers)

varMS = apply(MS, 2, var)

PosVZ = which(varMS > 0)

MSR = MS[, PosVZ]

MSR = data.matrix(MSR)

Geno = MSR %*% t(MSR) / ncol(MSR)

# ============================
# PREPARE PHENO
# ============================

Pheno$Line <- as.character(Pheno$Animal_ID)

Pheno <- arrange(Pheno, Line)

rownames(Geno) <- rownames(Markers)
colnames(Geno) <- rownames(Markers)

Geno <- Geno[
  Pheno$Line,
  Pheno$Line
]

# ============================
# GLOBALS
# ============================

dataset <- "Nile_Tilapia"

iterations_number <- 15000
burn_in <- 5000

Traits <- c(
  "Harvest_weight",
  "Fillet_yield"
)

Y <- as.matrix(
  Pheno[, Traits]
)

K_G <- Geno
# GLOBALS ----------------------------------------------------------------------
dataset <- "Nile_Tilapia" # "Indica" or "Japonica"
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
  
  for(j in 1:ncol(Pred)){
    Pred[,j] <- Pred[,j] + fit$mu[j]
  }
  
  #harvest
  Observed_HW <- Y[-trn_set,1]
  Pred_HW     <- Pred[-trn_set,1]
  
  COR_HW <- cor(Observed_HW, Pred_HW)
  
  MSE_HW <- mean((Observed_HW - Pred_HW)^2)
  
  NRMSE_HW <- sqrt(MSE_HW) /mean(Observed_HW)
  #yield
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
      Trait = "Harvest_weight",
      Fold = i,
      COR = COR_HW,
      MSE = MSE_HW,
      NRMSE = NRMSE_HW
    ),
    
    data.frame(
      Data = dataset,
      Trait = "Fillet_yield",
      Fold = i,
      COR = COR_FY,
      MSE = MSE_FY,
      NRMSE = NRMSE_FY
    )
  )
  

#}

write.csv(Summary_all,file="Nile_Tilapia_Multitrait.csv")
