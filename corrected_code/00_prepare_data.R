# Shared data preparation for genomic prediction and GWAS (corrected version)
# Set DATA_SALMON to a folder with geno.salmon.rda / pheno.salmon.rda (ASRgenomics, Gezan et al. 2022)
# and DATA_TILAPIA to the folder with pheno.txt, genotypes.txt and map_all.txt (Yoshida et al. 2019).
suppressMessages({library(BGLR); library(rrBLUP); library(coda)})
DATA_SALMON  <- Sys.getenv("DATA_SALMON",  "data_salmon")
DATA_TILAPIA <- Sys.getenv("DATA_TILAPIA", "data_tilapia")
NITER <- 10000; BURN <- 2000; THIN <- 5; NREP <- 10; PTRN <- 0.80

qc_impute <- function(M, min_call = 0.95, min_maf = 0.05) {
  call <- colMeans(!is.na(M)); f <- colMeans(M, na.rm = TRUE) / 2; maf <- pmin(f, 1 - f)
  keep <- call >= min_call & maf >= min_maf
  cat(sprintf("SNPs in: %d | monomorphic: %d | MAF<%.2f: %d | call rate<%.2f: %d | kept: %d | missing in kept: %.4f\n",
      ncol(M), sum(maf == 0), min_maf, sum(maf < min_maf), min_call, sum(call < min_call), sum(keep), mean(is.na(M[, keep]))))
  M <- M[, keep]; m <- colMeans(M, na.rm = TRUE)
  for (j in which(colSums(is.na(M)) > 0)) M[is.na(M[, j]), j] <- m[j]      # mean imputation
  M
}
Gmat <- function(M) { Z <- scale(M); tcrossprod(Z) / ncol(Z) }

load_salmon <- function() {
  e <- new.env(); load(file.path(DATA_SALMON, "geno.salmon.rda"), e); load(file.path(DATA_SALMON, "pheno.salmon.rda"), e)
  P <- e$pheno.salmon; M <- qc_impute(e$geno.salmon)
  M <- M[match(P$ID, rownames(M)), ]                                        # align genotypes to phenotypes
  stopifnot(identical(rownames(M), P$ID))
  list(name = "Salmon", id = P$ID, M = M, X = NULL, map = NULL,
       Y = cbind(AL = P$amoebic_load, MGS = P$mean_gill_score))
}
load_tilapia <- function() {
  P <- read.delim(file.path(DATA_TILAPIA, "pheno.txt"), stringsAsFactors = FALSE)
  R <- read.table(file.path(DATA_TILAPIA, "genotypes.txt"), colClasses = c("character", "character"))
  M <- do.call(rbind, lapply(strsplit(R$V2, ""), as.numeric)); rownames(M) <- R$V1
  map <- read.delim(file.path(DATA_TILAPIA, "map_all.txt")); colnames(M) <- paste0("M", map$Name)
  P[P == -999] <- NA                                                        # -999 is the missing-value code
  P$Animal_ID <- as.character(P$Animal_ID); P <- P[P$Animal_ID %in% rownames(M), ]
  cat("genotyped and phenotyped:", nrow(P), "\n"); print(table(P$Contemporany_group))
  P <- P[P$Contemporany_group == "A", ]                                     # the other group has a single fish
  M <- qc_impute(M[match(P$Animal_ID, rownames(M)), ]); stopifnot(identical(rownames(M), P$Animal_ID))
  rownames(map) <- paste0("M", map$Name)
  list(name = "Tilapia", id = P$Animal_ID, M = M, X = cbind(Age = as.numeric(scale(P$Age))), env = P$Common_environment,
       map = map[colnames(M), ], Y = cbind(HW = P$Harvest_weight, FY = P$Fillet_yield))
}
metrics <- function(o, p) { k <- !is.na(o); o <- o[k]; p <- p[k]; r <- sqrt(mean((o - p)^2))
  data.frame(COR = cor(o, p), RMSE = r, NRMSE = r / mean(o)) }
