# Numerical check of Proposition (uniform contraction): random structural systems with K = 6 variables,
# 7 grid levels, one or two lags, rescaled so that rho(Mbar) = c. Every equation draws its own level each
# period (row mixing, coefficients interpolated linearly between grid levels); the top Lyapunov exponent is
# estimated from 3000-step products and compared with the bound log(c)/P. Also checks rho(F(tau)) <= c^(1/P).
set.seed(42); K <- 6; G <- 7; out <- list()
for(i in 1:500){
  P <- sample(1:2, 1); cc <- runif(1, 0.5, 0.99)
  Lam <- array(rnorm(K * K * G, sd = 0.3), c(K, K, G)); for(g in 1:G) diag(Lam[, , g]) <- 0
  Hs <- array(rnorm(K * K * P * G, sd = 0.3), c(K, K * P, G))
  Mbar <- abs(Lam[, , 1]); for(g in 1:G) Mbar <- pmax(Mbar, abs(Lam[, , g]))
  Mb <- abs(Hs[, , 1]); for(g in 1:G) Mb <- pmax(Mb, abs(Hs[, , g]))
  Mfull <- Mbar; for(p in 1:P) Mfull <- Mfull + Mb[, (p - 1) * K + 1:K]
  s <- cc / max(Mod(eigen(Mfull, only.values = TRUE)$values)); Lam <- Lam * s; Hs <- Hs * s
  comp <- function(Lr, Hr){ F <- solve(diag(K) - Lr, Hr); if(P == 1) F else rbind(F, cbind(diag(K), matrix(0, K, K))) }
  rhoF <- max(sapply(1:G, function(g) max(Mod(eigen(comp(Lam[, , g], Hs[, , g]), only.values = TRUE)$values))))
  z <- rnorm(K * P); z <- z / sqrt(sum(z^2)); lg <- 0; Tn <- 3000
  for(t in 1:Tn){
    u <- runif(K, 1, G); lo <- floor(u); w <- u - lo; hi <- pmin(lo + 1, G)
    Lr <- t(sapply(1:K, function(k) (1 - w[k]) * Lam[k, , lo[k]] + w[k] * Lam[k, , hi[k]]))
    Hr <- t(sapply(1:K, function(k) (1 - w[k]) * Hs[k, , lo[k]] + w[k] * Hs[k, , hi[k]]))
    z <- comp(Lr, Hr) %*% z; n <- sqrt(sum(z^2)); lg <- lg + log(n); z <- z / n
  }
  out[[i]] <- data.frame(P = P, c = cc, bound = log(cc) / P, gamma = lg / Tn, rhoF = rhoF, rhoF_bound = cc^(1 / P))
}
out <- do.call(rbind, out)
write.csv(out, "audit/results/audit_contract.csv", row.names = FALSE)
cat("gamma <= bound:", mean(out$gamma <= out$bound + 1e-3), " max(gamma - bound):", round(max(out$gamma - out$bound), 4),
    " rhoF <= bound:", mean(out$rhoF <= out$rhoF_bound + 1e-9), " median gamma/bound:", round(median(out$gamma / out$bound), 2), "\n")
