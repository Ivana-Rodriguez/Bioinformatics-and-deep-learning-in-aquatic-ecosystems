#install.packages("ASRgenomics")
rm(list = ls())
#library(SKM)
library(tidyverse)
library(BGLR)
library(SKM)
library(ASRgenomics)
library(rrBLUP)

load("Nile_Tilapia_GWAS.RData")

#load("Nile_Tilapia.RData")

dim(Markers)

rownames(Markers)[1:5]

colnames(Markers)

head(Markers)
Markers[1:5,1:5]
Pheno <- Pheno[, c("Line", setdiff(colnames(Pheno), "Line"))]
dim(Markers)
dim(Pheno)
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
dataset <- "Nile_Tilapia" # "Indica" or "Japonica"
base_results_dir <- "results"
iterations_number <- 15000
burn_in <- 5000
Pheno <- arrange(Pheno,  Line)
cbind(Pheno$Line,colnames(Geno))
Geno <- Geno[Pheno$Line, Pheno$Line]
dim(Geno)
cbind(Pheno$Line,colnames(Geno))
K <-Geno


colnames(Markers) <- paste0("M", 1:ncol(Markers))
#head(colnames(Markers))
MarkersF=data.frame(marker=colnames(Markers),chrom=rep(c(1,2),ncol(Markers)/2),pos=1:ncol(Markers),t(Markers),check.names=FALSE)
dim(Markers)
dim(MarkersF)
colnames(MarkersF)=c("Marker","chrom", "pos",Pheno$Line)
dim(MarkersF)
#for (t in 1:2){
t=4

y <- data.frame(
  Line = Pheno$Line,
  Trait = Pheno[,1+t]
)

GWAS.out <- GWAS(
  pheno= y,
  geno= MarkersF,
  K     = K,
  min.MAF = 0.05,
  n.PC = 3,
  plot = T
)

head(GWAS.out)

summary(GWAS.out$Trait)
#######Extraer SNPs significativos (Bonferroni)  
alpha <- 0.05

threshold<-alpha/nrow(GWAS.out)

sig.snp <- GWAS.out[
  GWAS.out$Trait < threshold,]

sig.snp
###Extraer SNPs significativos (FDR)
GWAS.out$FDR <- p.adjust(
  GWAS.out$Trait,
  method = "fdr"
)

sig.fdr <- subset(
  GWAS.out,
  FDR < 0.05
)

sig.fdr
####Manhattan Plot
library(ggplot2)

GWAS.out$logP <- -log10(GWAS.out$Trait)

ggplot(
  GWAS.out,
  aes(x = pos,
      y = logP,
      color = factor(chrom))
) +
  geom_point(size = 1) +
  theme_bw() +
  geom_hline(
    yintercept = -log10(threshold),
    linetype = 2,
    color = "red"
  )
###QQ Plot
obs <- -log10(sort(GWAS.out$Trait))

exp <- -log10(ppoints(length(obs)))

qq <- data.frame(exp, obs)

ggplot(qq, aes(exp, obs)) +
  geom_point() +
  geom_abline(slope = 1, intercept = 0, linetype = 2) +
  theme_bw()


write.csv(sig.snp, file = "Nile_Tilapia_Significant_SNPs_Bonferroni_T1_Harvest.csv", row.names = FALSE)

write.csv(sig.fdr, file = "Nile_Tilapia_Significant_SNPs_FDR_T1_Harvest.csv",row.names = FALSE)