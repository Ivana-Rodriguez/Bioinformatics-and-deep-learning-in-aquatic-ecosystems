# Diagnostic only: re-creates the figures of the first submission to locate the causes of the anomalies the reviewers saw.
source("00_prepare_data.R"); a <- commandArgs(TRUE); setwd(tempdir())
P <- read.delim(file.path(DATA_TILAPIA, "pheno.txt")); R <- read.table(file.path(DATA_TILAPIA, "genotypes.txt"), colClasses = c("character", "character"))
M <- do.call(rbind, lapply(strsplit(R$V2, ""), as.numeric)); rownames(M) <- R$V1; P <- P[as.character(P$Animal_ID) %in% rownames(M), ]; P <- P[order(as.character(P$Animal_ID)), ]
M <- M[as.character(P$Animal_ID), ]; Z <- scale(M); G <- tcrossprod(Z) / ncol(Z); Y <- as.matrix(P[, c("Harvest_weight", "Fillet_yield")]); n <- nrow(Y)
f1 <- function(o, p) c(COR = cor(o, p), NRMSE = sqrt(mean((o - p)^2)) / mean(o))
set.seed(1); trn <- sample(1:n, round(n * .7)); Yn <- Y; Yn[-trn, ] <- NA
f <- Multitrait(Yn, list(list(K = G, model = "RKHS")), nIter = 15000, burnIn = 5000, verbose = FALSE); E <- f$ETAHat; D <- sweep(E, 2, f$mu, "+")
cat("MT, one partition (70/30), -999 kept, mean added twice (original script)\n"); for (t in 1:2) print(round(f1(Y[-trn, t], D[-trn, t]), 3))
cat("same fit, mean not added again\n"); for (t in 1:2) print(round(f1(Y[-trn, t], E[-trn, t]), 3))
res <- NULL; for (t in 1:2) for (i in 1:10) { set.seed(i); trn <- sample(1:n, round(n * .7)); y <- Y[, t]; y[-trn] <- NA; f <- BGLR(y, ETA = list(list(K = G, model = "RKHS")), nIter = 6000, burnIn = 1000, verbose = FALSE); res <- rbind(res, c(t = t, f1(Y[-trn, t], f$yHat[-trn]))) }
cat("ST, 10 partitions (70/30), -999 kept\n"); print(aggregate(. ~ t, as.data.frame(res), mean))
# GWAS as originally coded: genotypes 0/1/2, columns labelled with the re-ordered IDs, scores treated as p-values
cat("GWAS, original coding: SNPs whose returned score is below 0.05/m and is treated as 'significant', among markers actually tested\n")
fr <- colMeans(M + 1) / 2; cat("tilapia: markers silently dropped by the 0/1/2 coding:", sum(pmin(fr, 1 - fr) < .05), "of", ncol(M), "\n")
