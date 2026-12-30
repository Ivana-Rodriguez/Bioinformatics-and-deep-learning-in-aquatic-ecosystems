# Usage: Rscript 01_genomic_prediction.R salmon|tilapia OUTDIR
source("00_prepare_data.R"); a <- commandArgs(TRUE); out <- normalizePath(a[2])
d <- if (a[1] == "salmon") load_salmon() else load_tilapia()
Y <- d$Y; n <- nrow(Y); G <- Gmat(d$M)
wd <- file.path(tempdir(), "bglr"); dir.create(wd); setwd(wd)
fixed <- if (is.null(d$X)) list() else list(list(X = d$X, model = "FIXED"))
EV <- eigen(G); rk <- EV$values > 1e-6
PH <- data.frame(id = d$id, Y); if (!is.null(d$X)) PH <- cbind(PH, d$X); write.csv(PH, file.path(out, paste0(d$name, "_pheno.csv")), row.names = FALSE)
writeBin(as.numeric(EV$vectors[, rk] %*% diag(sqrt(EV$values[rk]))), file.path(out, paste0(d$name, "_pc.bin")))
cat("rank", sum(rk), "\n")

# full-data fits: three chains, variance components, convergence
gk <- length(fixed) + 1; ch <- list(); t1 <- colnames(Y)
for (c in 1:3) { set.seed(100 + c)
  f <- Multitrait(Y, c(fixed, list(list(K = G, model = "RKHS"))), nIter = NITER, burnIn = BURN, thin = THIN, saveAt = paste0("c", c, "_"), verbose = FALSE)
  if (c == 1) print(list.files())
  O <- as.matrix(read.table(paste0("c", c, "_Omega_", gk, ".dat"))); R <- as.matrix(read.table(paste0("c", c, "_R.dat"))); m <- as.matrix(read.table(paste0("c", c, "_mu.dat")))
  k <- (nrow(O) - (NITER - BURN) / THIN + 1):nrow(O); O <- O[k, ]; R <- R[k, ]; m <- m[(nrow(m) - length(k) + 1):nrow(m), ]
  s <- mean(diag(G)) - mean(G)                                             # scale of the kernel, so that h2 is on the population scale
  ch[[c]] <- mcmc(cbind(Vg1 = O[, 1] * s, Vg2 = O[, 3] * s, Ve1 = R[, 1], Ve2 = R[, 3], h2_1 = O[, 1] * s / (O[, 1] * s + R[, 1]), h2_2 = O[, 3] * s / (O[, 3] * s + R[, 3]),
        rg = O[, 2] / sqrt(O[, 1] * O[, 3]), re = R[, 2] / sqrt(R[, 1] * R[, 3]), mu1 = m[, 1], mu2 = m[, 2])) }
ch <- mcmc.list(ch); S <- summary(ch)
vc <- data.frame(par = rownames(S$statistics), S$statistics[, 1:2], S$quantiles[, c(1, 5)], Rhat = gelman.diag(ch, multivariate = FALSE)$psrf[, 1], ESS = effectiveSize(ch))
cat("traits", t1, "\n"); print(vc); write.csv(vc, file.path(out, paste0(d$name, "_varcomp.csv")), row.names = FALSE)
cat("phenotypic cor", cor(Y, use = "complete.obs")[1, 2], "\n")
if (!is.null(d$env)) for (t in 1:2) { Z <- model.matrix(~ 0 + d$env); y <- Y[, t]                  # sensitivity: common rearing environment
  f <- BGLR(y, ETA = list(list(X = d$X, model = "FIXED"), list(K = G, model = "RKHS"), list(X = Z, model = "BRR")), nIter = NITER, burnIn = BURN, thin = THIN, verbose = FALSE)
  s <- mean(diag(G)) - mean(G); v <- c(g = f$ETA[[2]]$varU * s, c = f$ETA[[3]]$varB, e = f$varE); cat(t1[t], "with common env:", round(v / sum(v), 3), "\n") }

res <- NULL; prt <- NULL
add <- function(model, r, t, p, tst) res <<- rbind(res, data.frame(Data = d$name, Model = model, Rep = r, Trait = t1[t], metrics(Y[tst, t], p[tst])))
for (r in 1:NREP) { set.seed(r); trn <- sort(sample(n, round(PTRN * n))); tst <- setdiff(1:n, trn); prt <- rbind(prt, data.frame(rep = r, tst = tst))
  for (t in 1:2) { y <- Y[, t]; y[tst] <- NA
    f <- BGLR(y, ETA = c(fixed, list(list(K = G, model = "RKHS"))), nIter = NITER, burnIn = BURN, thin = THIN, verbose = FALSE); add("ST", r, t, f$yHat, tst)
    if (length(fixed)) { f <- BGLR(y, ETA = list(list(K = G, model = "RKHS")), nIter = NITER, burnIn = BURN, thin = THIN, verbose = FALSE); add("ST_noAge", r, t, f$yHat, tst) } }
  Yn <- Y; Yn[tst, ] <- NA
  f <- Multitrait(Yn, c(fixed, list(list(K = G, model = "RKHS"))), nIter = NITER, burnIn = BURN, thin = THIN, verbose = FALSE)
  for (t in 1:2) add("MT", r, t, f$ETAHat[, t], tst)                       # ETAHat already contains mu: do not add it again
  for (t in 1:2) { Yn <- Y; Yn[tst, t] <- NA                               # the other trait stays observed in the testing fish
    f <- Multitrait(Yn, c(fixed, list(list(K = G, model = "RKHS"))), nIter = NITER, burnIn = BURN, thin = THIN, verbose = FALSE); add("MT_aux", r, t, f$ETAHat[, t], tst) }
  cat("rep", r, "\n"); write.csv(res, file.path(out, paste0(d$name, "_prediction.csv")), row.names = FALSE); write.csv(prt, file.path(out, paste0(d$name, "_partitions.csv")), row.names = FALSE) }
print(aggregate(cbind(COR, RMSE, NRMSE) ~ Model + Trait, res, function(x) round(c(mean(x), sd(x)), 4)))
