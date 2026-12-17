# Numerical checks of the propositions (Appendix D of the preprint). Run from paper/arxiv:
#   Rscript audit/audit_props.R
suppressPackageStartupMessages({library(QBGVAR); library(coda)})
bqr_sampler <- QBGVAR:::bqr_sampler; gbqr_eta <- QBGVAR:::gbqr_eta
dir.create("audit/results", showWarnings = FALSE)
out <- list()
rho <- function(u, tau) u * (tau - (u < 0))

## ---- Proposition 1: the GB posterior is the ALD posterior with sigma = 1/eta -----------------------
# Target: exp(-eta sum rho_tau(y - X b)) N(b; 0, 10 I). Gibbs sampler of QBGVAR with the scale fixed at
# 1/eta against an independent random-walk Metropolis sampler of the same target.
set.seed(1)
n <- 200; X <- cbind(1, rnorm(n), rexp(n)); y <- as.numeric(X %*% c(1, 0.5, -0.3) + rt(n, 4) * (1 + 0.3 * X[, 3]))
res1 <- list()
for(tau in c(0.1, 0.5, 0.9)){
  pm <- rep(0, 3); pv <- rep(10, 3)
  eta <- gbqr_eta(y, X, tau, pm, pv, -1L)$eta
  g <- bqr_sampler(y, X, tau, 40000L, 2000L, 1L, 0L, pm, pv, rep(1L, 3), 3, 2, NULL, 1 / eta)
  gb <- t(g$beta)
  lp <- function(b) -eta * sum(rho(y - X %*% b, tau)) - sum((b - pm)^2 / pv) / 2
  b <- colMeans(gb); cur <- lp(b); S <- 2.4^2 / 3 * cov(gb); L <- t(chol(S))
  mh <- matrix(NA, 200000, 3); acc <- 0
  for(i in 1:200000){ p <- b + as.numeric(L %*% rnorm(3)); lpp <- lp(p)
    if(log(runif(1)) < lpp - cur){ b <- p; cur <- lpp; acc <- acc + 1 }; mh[i, ] <- b }
  mh <- mh[-(1:5000), ]
  se <- sqrt(apply(gb, 2, var) / effectiveSize(mcmc(gb)) + apply(mh, 2, var) / effectiveSize(mcmc(mh)))
  z <- (colMeans(gb) - colMeans(mh)) / se
  res1[[length(res1) + 1]] <- data.frame(tau = tau, eta = eta, coef = 1:3, mean_gibbs = colMeans(gb), mean_mh = colMeans(mh),
    sd_gibbs = apply(gb, 2, sd), sd_mh = apply(mh, 2, sd), z_mean = z, sd_ratio = apply(gb, 2, sd) / apply(mh, 2, sd),
    mh_accept = acc / 200000)
}
out$prop1 <- do.call(rbind, res1)
print(out$prop1, digits = 3)

## ---- Proposition 2: closed forms and ordering of the learning rates under a flat prior -------------
# For d_j(eta) = d_j(1) / eta, the squared-ratio objective is minimized at sum r^2 / sum r and the log
# objective at the geometric mean of r_j = d_j(1) / t_j; numerical minimization over 2,000 random designs.
set.seed(2)
res2 <- t(replicate(2000, {
  k <- sample(2:8, 1); r <- exp(rnorm(k, 0, runif(1, 0.1, 2)))
  f_ratio <- function(le) sum((r / exp(le) - 1)^2); f_log <- function(le) sum(log(r / exp(le))^2)
  num_r <- exp(optimize(f_ratio, c(-15, 15), tol = 1e-10)$minimum); num_l <- exp(optimize(f_log, c(-15, 15), tol = 1e-10)$minimum)
  hk <- sum(r^2) / sum(r); am <- mean(r); gm <- exp(mean(log(r)))
  c(err_ratio = abs(num_r / hk - 1), err_log = abs(num_l / gm - 1), order = (hk >= am - 1e-12) && (am >= gm - 1e-12))
}))
out$prop2 <- data.frame(designs = nrow(res2), max_rel_err_ratio = max(res2[, 1]), max_rel_err_log = max(res2[, 2]),
                        share_order_holds = mean(res2[, 3]))
print(out$prop2)

## ---- Proposition 3: the simulation reproduces the conditional distributions ---------------------------
# Oracle check. Two countries, two variables each, Gaussian VAR with a recursive structure within countries
# and foreign effects only through lags, so that the conditional quantiles of every equation are linear:
#   Q_u(y_jt | F_jt) = r_jt' b_j + s_j Phi^{-1}(u). The coefficient draws of a fitted qbgvar object are
# replaced by these true quantile coefficients on a grid of 19 levels, the contemporaneous foreign
# coefficients are set to zero (the case of the proposition), and the simulated one- and four-step
# distributions are compared with the exact Gaussian ones.
set.seed(3)
A <- matrix(c(0.5, 0.1, 0.2, 0, -0.2, 0.4, 0, 0.1, 0.3, 0, 0.5, 0.1, 0, 0.2, -0.1, 0.4), 4, 4, byrow = TRUE)
B0 <- diag(4); B0[2, 1] <- 0.5; B0[4, 3] <- -0.4          # y_t = A y_{t-1} + B0^{-1}-recursion
sdv <- c(1, 0.7, 0.8, 0.5)
Tn <- 300; Y <- matrix(0, Tn, 4)
Ainv <- solve(B0)
for(t in 2:Tn) Y[t, ] <- as.numeric(A %*% Y[t - 1, ] + Ainv %*% (sdv * rnorm(4)))
Data <- list(AA = ts(Y[, 1:2]), BB = ts(Y[, 3:4])); colnames(Data$AA) <- colnames(Data$BB) <- c("v1", "v2")
W <- matrix(c(0, 1, 1, 0), 2, dimnames = list(c("AA", "BB"), c("AA", "BB")))
grid <- seq(0.05, 0.95, by = 0.05)
m <- qbgvar(Data, W, plag = 1, tau = grid, draws = 20, burnin = 20, chains = 1, mean.model = FALSE, verbose = FALSE)
# structural form: B0 y_t = B0 A y_{t-1} + s * e, i.e. y_jt = (B0 A)_j y_{t-1} - sum_{l<j} B0[j,l] y_lt + s_j e_j
Pi <- B0 %*% A; vn <- c("AA.v1", "AA.v2", "BB.v1", "BB.v2")
for(cc in 1:2) for(g in seq_along(grid)){
  q <- m$quantile[[cc]][[g]]
  for(e in names(q$beta)){
    j <- match(e, vn); b <- q$beta[[e]]; b[] <- 0
    for(l in 1:4){ nm <- if(substr(vn[l], 1, 2) == substr(e, 1, 2)) paste0(vn[l], ".lag1") else paste0(sub("^[A-Z]+\\.", "", vn[l]), "*.lag1")
      if(nm %in% rownames(b)) b[nm, ] <- Pi[j, l] }
    own <- vn[(2 * cc - 1):(2 * cc)]; prev <- own[seq_len(match(e, own) - 1)]
    for(p in prev) b[p, ] <- -B0[j, match(p, vn)]
    b["cons", ] <- sdv[j] * qnorm(grid[g])
    q$beta[[e]] <- b
  }
  m$quantile[[cc]][[g]] <- q
}
st <- nrow(m$xglobal)
sim <- qsimulate(m, shock = "AA.v1", theta = 0, type = "impulse", n.ahead = 3, draws = 20, paths = 5000, seed = 4, cores = 1)$sims[, , 1, ]
y0 <- m$xglobal[st, vn]
mu <- list(); V <- list(); Sig <- Ainv %*% diag(sdv^2) %*% t(Ainv); Vh <- matrix(0, 4, 4); Ah <- diag(4)
for(h in 1:4){ Vh <- A %*% Vh %*% t(A) + Sig; Ah <- A %*% Ah; mu[[h]] <- as.numeric(Ah %*% y0); V[[h]] <- Vh }
res3 <- list()
for(h in c(1, 4)) for(v in 1:4){
  x <- sim[vn[v], h, ]; z <- (x - mu[[h]][v]) / sqrt(V[[h]][v, v])
  res3[[length(res3) + 1]] <- data.frame(h = h, variable = vn[v], mean_z = mean(z), sd_z = sd(z),
    q05 = quantile(z, 0.05, names = FALSE), q50 = quantile(z, 0.5, names = FALSE), q95 = quantile(z, 0.95, names = FALSE),
    ks_p = suppressWarnings(ks.test(z[seq(1, length(z), by = 5)], "pnorm")$p.value))
}
out$prop3 <- do.call(rbind, res3)
print(out$prop3, digits = 3)
saveRDS(out, "audit/results/audit_props.rds")
