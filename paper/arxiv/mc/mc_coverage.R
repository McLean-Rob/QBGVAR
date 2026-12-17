# Monte Carlo 1: frequentist coverage of posterior credible intervals for quantile regression slopes.
# Compares the asymmetric Laplace (ALD) working posterior with generalized Bayes (GB) posteriors whose
# learning rate is calibrated by (i) the squared-ratio objective with an iid score covariance
# (Hardy and Korobilis, 2026), (ii) the squared-ratio objective with a Newey-West score covariance, and
# (iii) the log-scale objective with a Newey-West score covariance (the QBGVAR default).
# Uses the samplers of the QBGVAR package directly. Run: Rscript mc_coverage.R [reps] [cores]
suppressPackageStartupMessages(library(QBGVAR))
bqr_sampler <- QBGVAR:::bqr_sampler; gbqr_eta <- QBGVAR:::gbqr_eta
args <- commandArgs(TRUE)
R     <- if(length(args) >= 1) as.integer(args[1]) else 500L
cores <- if(length(args) >= 2) as.integer(args[2]) else 4L
out   <- if(length(args) >= 3) args[3] else "mc_coverage.rds"

# ---- learning rate: J and I as in src/gbqr.cpp, two objectives -------------------------------------
eta_variants <- function(y, X, tau, pm, pv, hac){
  n <- nrow(X); k <- ncol(X); P <- 1 / pv
  g <- gbqr_eta(y, X, tau, pm, pv, as.integer(hac))
  b <- g$beta; h <- g$bandwidth; u <- as.numeric(y - X %*% b)
  sc <- min(sd(u), IQR(u, type = 7) / 1.349); sc <- sc * sqrt(n / max(1, n - k))
  nz <- which(abs(u) > 1e-4 * sc); if(length(nz) < k + 1) nz <- seq_len(n)
  kw <- dnorm(u[nz] / h) / h
  J <- crossprod(X[nz, , drop = FALSE], X[nz, , drop = FALSE] * kw) / length(nz)
  S <- X * (tau - (u < 0)); I <- crossprod(S) / n
  L <- g$hac_lags
  if(L > 0) for(l in 1:L){ G <- crossprod(S[(l + 1):n, , drop = FALSE], S[1:(n - l), , drop = FALSE]) / n
                           I <- I + (1 - l / (L + 1)) * (G + t(G)) }
  Jp <- solve(J + diag(P / n, k)); t_ <- diag(Jp %*% I %*% Jp)
  d <- function(eta) n * diag(solve(eta * n * J + diag(P, k)))
  f_ratio <- function(le) sum((d(exp(le)) / t_ - 1)^2)
  f_log   <- function(le) sum(log(d(exp(le)) / t_)^2)
  c(ratio = exp(optimize(f_ratio, c(-12, 12), tol = 1e-8)$minimum),
    log = exp(optimize(f_log, c(-12, 12), tol = 1e-8)$minimum), pkg = g$eta)
}

# ---- data generating processes ----------------------------------------------------------------------
# Location-scale model with a positive AR(1) regressor and serially dependent t(4) errors:
#   x_t = 0.5 x_{t-1} + Exp(1),  e_t = rho e_{t-1} + t_4,  y_t = 1 + x_t + (1 + 0.5 x_t) e_t,
# so Q_tau(y_t | x_t) = (1 + q_e(tau)) + (1 + 0.5 q_e(tau)) x_t, with q_e the stationary quantile of e.
# design "collinear" adds z_t = x_t + 0.1 N(0,1) with true coefficient 0 at every quantile.
simulate <- function(n, rho, design, burn = 200){
  N <- n + burn
  x <- numeric(N); e <- numeric(N); ex <- rexp(N); et <- rt(N, 4)
  for(t in 2:N){ x[t] <- 0.5 * x[t - 1] + ex[t]; e[t] <- rho * e[t - 1] + et[t] }
  x <- x[-(1:burn)]; e <- e[-(1:burn)]
  y <- 1 + x + (1 + 0.5 * x) * e
  X <- cbind(cons = 1, x = x)
  if(design == "collinear") X <- cbind(X, z = x + 0.1 * rnorm(n))
  list(y = y, X = X)
}
q_e <- function(tau, rho){ set.seed(99); e <- as.numeric(stats::filter(rt(2e6, 4), rho, "recursive")); quantile(e[-(1:1000)], tau, names = FALSE) }

one_rep <- function(seed, n, rho, design, taus, truth){
  set.seed(seed)
  d <- simulate(n, rho, design)
  sx <- apply(d$X, 2, sd); sx[1] <- 1; sy <- sd(d$y)
  Xs <- sweep(d$X, 2, sx, "/"); ys <- d$y / sy
  k <- ncol(Xs); pm <- rep(0, k); pv <- c(100, rep(10, k - 1))
  res <- list()
  for(it in seq_along(taus)){
    tau <- taus[it]
    e_iid <- eta_variants(ys, Xs, tau, pm, pv, 0)
    e_hac <- eta_variants(ys, Xs, tau, pm, pv, -1)
    fits <- list(
      ALD          = bqr_sampler(ys, Xs, tau, 1000L, 1000L, 1L, 0L, pm, pv, as.integer(c(0, rep(1, k - 1))), 3, 2),
      `GB-iid-ratio` = bqr_sampler(ys, Xs, tau, 1000L, 1000L, 1L, 0L, pm, pv, as.integer(c(0, rep(1, k - 1))), 3, 2, NULL, 1 / e_iid["ratio"]),
      `GB-HAC-ratio` = bqr_sampler(ys, Xs, tau, 1000L, 1000L, 1L, 0L, pm, pv, as.integer(c(0, rep(1, k - 1))), 3, 2, NULL, 1 / e_hac["ratio"]),
      `GB-HAC-log`   = bqr_sampler(ys, Xs, tau, 1000L, 1000L, 1L, 0L, pm, pv, as.integer(c(0, rep(1, k - 1))), 3, 2, NULL, 1 / e_hac["log"]))
    for(m in names(fits)){
      B <- fits[[m]]$beta * sy / sx
      for(j in 2:k){
        ci <- quantile(B[j, ], c(0.05, 0.95), names = FALSE)
        res[[length(res) + 1]] <- data.frame(seed = seed, n = n, rho = rho, design = design, tau = tau, method = m,
          coef = colnames(d$X)[j], truth = truth[it, j - 1], mean = mean(B[j, ]), lo = ci[1], hi = ci[2],
          cover = ci[1] <= truth[it, j - 1] & truth[it, j - 1] <= ci[2], width = ci[2] - ci[1],
          eta_pkg_check = e_hac["log"] / e_hac["pkg"])
      }
    }
  }
  do.call(rbind, res)
}

taus <- c(0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95)
grid <- expand.grid(n = c(100, 250), rho = c(0, 0.6), design = c("baseline", "collinear"), stringsAsFactors = FALSE)
grid <- grid[!(grid$design == "collinear" & grid$rho == 0), ]
all <- list()
for(g in seq_len(nrow(grid))){
  n <- grid$n[g]; rho <- grid$rho[g]; design <- grid$design[g]
  q <- q_e(taus, rho)
  truth <- cbind(x = 1 + 0.5 * q, z = 0)
  t0 <- Sys.time()
  r <- parallel::mclapply(seq_len(R), function(s) tryCatch(one_rep(1000 * g + s, n, rho, design, taus, truth),
                                                          error = function(e) NULL), mc.cores = cores)
  all[[g]] <- do.call(rbind, r)
  message(sprintf("n = %d, rho = %.1f, %s: %d reps in %.1f min", n, rho, design, sum(!vapply(r, is.null, TRUE)),
                  as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  saveRDS(do.call(rbind, all), out)
}
