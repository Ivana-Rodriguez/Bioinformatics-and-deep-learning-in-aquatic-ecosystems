# Is the chromosome-23 signal for harvest weight a proxy of sex? (sex is not recorded in the public file)
source("00_prepare_data.R"); out <- normalizePath(commandArgs(TRUE)[1]); d <- load_tilapia(); G <- Gmat(d$M); p <- ncol(d$M); HW <- d$Y[, "HW"]; age <- d$X[, 1]
top <- c("M32001", "M31996", "M32004", "M31990", "M32025"); g <- d$M[, "M32001"]
for (m in top) { x <- d$M[, m]; cat(m, "pos", d$map[m, "POS"], "genotypes", table(factor(x, 0:2)), " Fis", round(1 - mean(x == 1) / (2 * mean(x) / 2 * (1 - mean(x) / 2)), 3), "\n") }
print(aggregate(cbind(HW, FY = d$Y[, "FY"]) ~ g, FUN = function(x) c(n = length(x), mean = mean(x), sd = sd(x)), na.action = na.pass))
cat("R2 of HW by marker (as factor), after age:", summary(lm(resid(lm(HW ~ age)) ~ factor(g)))$r.squared, "\n")
fam <- d$env; cat("within-family segregation: families with both 0 and 1:", mean(tapply(g, fam, function(z) length(unique(z)) > 1)), " median share het in families:", median(tapply(g == 1, fam, mean)), "\n")
gw <- function(y, C) { i <- !is.na(y); y <- y[i]; n <- length(y); X <- cbind(1, eigen(G)$vectors[i, 1:3], C[i, ]); v <- mixed.solve(y, K = G[i, i], X = X); H <- G[i, i] + diag(v$Ve / v$Vu, n); R <- chol(H)
  w <- function(A) backsolve(R, A, transpose = TRUE); q <- qr(w(X)); ry <- qr.resid(q, w(y)); rM <- qr.resid(q, w(d$M[i, ])); ss <- colSums(rM^2); b2 <- colSums(rM * ry)^2 / ss; df <- n - ncol(X) - 1
  s <- -pf(b2 / ((sum(ry^2) - b2) / df), 1, df, lower.tail = FALSE, log.p = TRUE) / log(10); s[ss < 1e-6] <- 0; s }
for (t in c("HW", "FY")) { s <- gw(d$Y[, t], cbind(age, g == 1, g == 2)); q <- p.adjust(10^-s, "BH"); o <- order(-s)[1:5]; cat(t, "conditional on M32001: Bonf", sum(10^-s < .05 / p), "FDR", sum(q < .05), "\n"); print(data.frame(d$map[o, 1:3], s = s[o], q = q[o])) }
