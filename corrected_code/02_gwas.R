# Usage: Rscript 02_gwas.R salmon|tilapia OUTDIR
source("00_prepare_data.R"); a <- commandArgs(TRUE); out <- normalizePath(a[2])
d <- if (a[1] == "salmon") load_salmon() else load_tilapia()
G <- Gmat(d$M); dimnames(G) <- list(d$id, d$id); p <- ncol(d$M)
map <- if (is.null(d$map)) data.frame(marker = colnames(d$M), chrom = 1, pos = 1:p) else data.frame(marker = colnames(d$M), chrom = d$map$CHR, pos = d$map$POS)
geno <- data.frame(map, t(d$M - 1), check.names = FALSE); stopifnot(identical(colnames(geno)[-(1:3)], d$id))   # coded -1/0/1, IDs taken from the matrix itself
adj <- function(y) if (is.null(d$X)) y else { r <- rep(NA, length(y)); k <- !is.na(y); r[k] <- resid(lm(y[k] ~ d$X[k, ])); r }
# Same model as rrBLUP::GWAS(P3D = TRUE), solved for all markers at once: variance components are estimated once under
# the null model (mixed.solve, REML) and every marker is then tested by GLS with an F(1, n - q - 1) test.
gwas_p3d <- function(y, k) {
  i <- !is.na(y); y <- y[i]; n <- length(y); X <- cbind(rep(1, n)); if (k > 0) X <- cbind(X, eigen(G)$vectors[i, 1:k])
  v <- mixed.solve(y, K = G[i, i], X = X); H <- G[i, i] + diag(v$Ve / v$Vu, n); R <- chol(H)
  w <- function(A) backsolve(R, A, transpose = TRUE); q <- qr(w(X)); ry <- qr.resid(q, w(y)); rM <- qr.resid(q, w(d$M[i, ] - 1))
  b2 <- colSums(rM * ry)^2 / colSums(rM^2); df <- n - ncol(X) - 1; Fv <- b2 / ((sum(ry^2) - b2) / df)
  -pf(Fv, 1, df, lower.tail = FALSE, log.p = TRUE) / log(10)
}
j <- sort(sample(p, 300)); chk <- GWAS(data.frame(id = d$id, y = adj(d$Y[, 1])), geno[c(j), ], K = G, n.PC = 3, min.MAF = 0.05, P3D = TRUE, plot = FALSE)$y
cat("agreement with rrBLUP::GWAS on 300 markers: max abs diff in -log10(p) =", max(abs(chk - gwas_p3d(adj(d$Y[, 1]), 3)[j])), "\n")
lam <- NULL; tab <- NULL; all <- map
ev <- eigen(G)$values; cat("variance explained by PC1-10:", round(100 * ev[1:10] / sum(ev), 2), "\n")
for (t in colnames(d$Y)) for (k in c(0, 1, 3, 5, 10)) {
  s <- gwas_p3d(adj(d$Y[, t]), k); pv <- 10^(-s)                    # scores are already -log10(p), as returned by rrBLUP::GWAS
  L <- median(qchisq(pv, 1, lower.tail = FALSE)) / qchisq(.5, 1); q <- p.adjust(pv, "BH")
  lam <- rbind(lam, data.frame(Trait = t, nPC = k, lambda = L, Bonf = sum(pv < .05 / p), FDR = sum(q < .05), max = max(s)))
  if (k == 3) { all[[t]] <- s; o <- order(pv)[1:10]; tab <- rbind(tab, data.frame(Trait = t, map[o, ], score = s[o], q = q[o], maf = pmin(colMeans(d$M[, o]) / 2, 1 - colMeans(d$M[, o]) / 2))) } }
print(lam); cat("p =", p, " Bonferroni -log10:", -log10(.05 / p), "\n"); print(tab)
write.csv(lam, file.path(out, paste0(d$name, "_gwas_lambda.csv")), row.names = FALSE); write.csv(tab, file.path(out, paste0(d$name, "_gwas_top.csv")), row.names = FALSE); write.csv(all, file.path(out, paste0(d$name, "_gwas_scores.csv")), row.names = FALSE)
