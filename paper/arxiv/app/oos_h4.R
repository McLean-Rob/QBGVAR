# Multi-step Growth-at-Risk: two remedies for the divergence of the simulated quantile GVAR in the
# 28-economy system (Section 10), evaluated on the same windows, origins and targets as oos_gar.R.
#  (1) QGVAR-S, stationarity-restricted simulation: at every re-estimation and for every quantile level, the
#      slope coefficients (lags, contemporaneous foreign and domestic terms; not the intercepts) are shrunk
#      toward those of the same posterior draw at the median, beta(tau) <- beta(0.5) + lambda_tau (beta(tau) -
#      beta(0.5)), with lambda_tau the largest value in {1, 0.75, 0.5, 0.375, 0.25, 0.125, 0} for which at least
#      half of the draws give a stable fixed-quantile global system (spectral radius below one); the draws
#      whose system is still explosive are then discarded at every level, as BGVAR does for the mean model
#      (a prior truncated to the stationary region). Only data up to the refit origin are used.
#  (2) QGVAR-D, direct Bayesian quantile GVAR: for every economy, horizon h and level, the ALD/Horseshoe
#      sampler of QBGVAR applied to growth h quarters ahead on the domestic variables and their foreign
#      (star) averages at the origin; predictive quantile = posterior mean of x_t' beta(tau), sorted.
# Run: Rscript oos_h4.R cores in.rds out.rds [draws]   (in.rds: output of oos_direct.R)
suppressPackageStartupMessages(library(QBGVAR))
args  <- commandArgs(TRUE)
cores <- if(length(args) >= 1) as.integer(args[1]) else 4L
ref   <- readRDS(if(length(args) >= 2) args[2] else "app/results/oos_direct.rds")
out   <- if(length(args) >= 3) args[3] else "app/results/oos_h4.rds"
draws <- if(length(args) >= 4) as.integer(args[4]) else 500L
every <- 4L; hor <- ref$horizons; probs <- ref$tau; lambdas <- c(1, 0.75, 0.5, 0.375, 0.25, 0.125, 0)

data(pesaranData)
growth <- lapply(pesaranData, function(x){
  x <- zoo::coredata(x); d1 <- function(v) diff(x[, v])
  d <- cbind(y = 400 * d1("y"), Dp = 400 * x[-1, "Dp"],
             r = if("r" %in% colnames(x)) 400 * d1("r") else NULL,
             lr = if("lr" %in% colnames(x)) 400 * d1("lr") else NULL,
             eq = if("eq" %in% colnames(x)) 100 * d1("eq") else NULL)
  ts(d, start = c(1979, 3), frequency = 4)
})
cN <- names(growth); gv <- paste0(cN, ".y")
base <- qbgvar(growth, W.8016, plag = 1, tau = probs, draws = 50, burnin = 50, chains = 1, mean.model = FALSE,
               cores = cores, seed = 1, verbose = FALSE)
X <- base$xglobal; Tx <- nrow(X)
dates <- seq(1979.5, by = 0.25, length.out = Tx)
origins <- match(as.numeric(ref$origins), dates); stopifnot(!anyNA(origins))
refits <- origins[seq(1, length(origins), by = every)]
med <- match(0.5, probs)

shrink <- function(m, lam){                         # lam: one shrinkage weight per quantile level
  for(cc in seq_along(m$quantile)) for(g in seq_along(probs)[-med]){
    if(lam[g] == 1) next
    q <- m$quantile[[cc]][[g]]; q0 <- m$quantile[[cc]][[med]]
    for(e in names(q$beta)){
      rr <- rownames(q$beta[[e]]) != "cons"
      q$beta[[e]][rr, ] <- q0$beta[[e]][rr, ] + lam[g] * (q$beta[[e]][rr, ] - q0$beta[[e]][rr, ])
    }
    m$quantile[[cc]][[g]] <- q
  }
  m
}
radius <- function(m, taus, S){                    # spectral radius of the fixed-quantile system, draw by draw
  g <- qbgvar_global(m, draws = S, eigen = FALSE, tau = taus, cores = cores, verbose = FALSE)
  sapply(QBGVAR:::.qb_tau_names(m$tau)[match(taus, m$tau)], function(nm) g$global[[nm]]$stacked.results$F.eigen)
}
restrict <- function(m){
  n <- length(m$quantile[[1]][[1]]$sigma[[1]])
  lam <- rep(1, length(probs)); todo <- seq_along(probs)
  for(l in lambdas){                                # choose lambda on 100 draws
    lam[todo] <- l
    rad <- radius(shrink(m, lam), probs[todo], 100)
    ok <- colMeans(rad < 1) >= 0.5
    todo <- todo[!ok]
    if(!length(todo)) break
  }
  ms <- shrink(m, lam)
  rad <- radius(ms, probs, n)                       # all draws at the chosen lambda
  keep <- lapply(seq_along(probs), function(g) which(rad[, g] < 1))
  S <- min(lengths(keep))
  for(cc in seq_along(ms$quantile)) for(g in seq_along(probs)){
    k <- keep[[g]][round(seq(1, length(keep[[g]]), length.out = S))]
    q <- ms$quantile[[cc]][[g]]
    q$beta <- lapply(q$beta, function(b) b[, k, drop = FALSE]); q$sigma <- lapply(q$sigma, function(v) v[k])
    q$loglik <- lapply(q$loglik, function(v) v[k]); q$chain <- q$chain[k]
    ms$quantile[[cc]][[g]] <- q
  }
  list(m = ms, lambda = lam, stable = S / n)
}

qs_arr <- array(NA_real_, dim(ref$qgvar), dimnames = dimnames(ref$qgvar)); qd_arr <- qs_arr
lam <- vector("list", length(refits)); stab <- growth24 <- numeric(length(refits))
t0 <- Sys.time()
for(r in seq_along(refits)){
  nxt <- if(r < length(refits)) refits[r + 1] else Inf
  os <- origins[origins >= refits[r] & origins < nxt]
  sub <- lapply(growth, function(x) window(x, end = time(x)[refits[r]]))
  m <- qbgvar(sub, W.8016, plag = 1, tau = probs, draws = draws, burnin = draws, chains = 1, mean.model = FALSE,
              cores = cores, seed = 11 + r, verbose = FALSE)
  rs <- restrict(m)                                   # uses the estimation window only
  ms <- rs$m; ms$xglobal <- X                         # forecasts start from the data at each origin
  lam[[r]] <- rs$lambda; stab[r] <- rs$stable
  fc <- qforecast(ms, gv, horizons = hor, origins = os, draws = draws, paths = 20, probs = probs,
                  seed = 11 + r, cores = cores, verbose = FALSE)
  # divergence check of the random-coefficient system (Remark 3): dispersion at 24 versus 12 steps
  st <- qforecast(ms, colnames(X), horizons = c(12, 24), origins = refits[r], draws = 100, paths = 20,
                  probs = c(0.25, 0.75), seed = 5, cores = cores, verbose = FALSE)$quantiles
  iqr <- st[, , 1, 2] - st[, , 1, 1]; growth24[r] <- max(iqr[, 2] / iqr[, 1])
  m$xglobal <- X
  qs_arr[, , match(os, origins), ] <- fc$quantiles
  # (2) direct Bayesian quantile regressions (growth only), one per economy, horizon and level
  tasks <- expand.grid(cc = seq_along(cN), j = seq_along(hor), k = seq_along(probs))
  res <- parallel::mclapply(seq_len(nrow(tasks)), function(i){
    cc <- tasks$cc[i]; h <- hor[tasks$j[i]]; k <- tasks$k[i]
    d <- QBGVAR:::.qb_country_design(cc, cN, X[seq_len(refits[r]), , drop = FALSE], m$gW, NULL, c(1, 1), FALSE)
    # regressors at t: domestic variables and contemporaneous star averages (renamed as lags)
    Z <- cbind(d$Y, d$X[, grepl("\\*$", colnames(d$X)), drop = FALSE])
    colnames(Z) <- paste0(sub("\\*$", "s", colnames(Z)), ".lag1")
    n <- nrow(Z); est <- seq_len(n - h)
    des <- list(Y = d$Y[est + h, 1, drop = FALSE], X = cbind(Z[est, , drop = FALSE], cons = 1), M = 1)
    set.seed(1000 * r + i)
    fit <- QBGVAR:::.qb_country_tau(des, probs[k], draws, draws, 1L, "HS", m$args$control)
    b <- rowMeans(fit$beta[[1]])
    # regressors at each forecast origin
    dn <- QBGVAR:::.qb_country_design(cc, cN, X, m$gW, NULL, c(1, 1), FALSE)
    Zn <- cbind(dn$Y, dn$X[, grepl("\\*$", colnames(dn$X)), drop = FALSE])   # row t of Zn is data row t + 1
    as.numeric(cbind(Zn[os - 1, , drop = FALSE], 1) %*% b)
  }, mc.cores = cores)
  for(i in seq_len(nrow(tasks))) qd_arr[tasks$cc[i], tasks$j[i], match(os, origins), tasks$k[i]] <- res[[i]]
  message(sprintf("window %d of %d: lambda = %s, stable share %.2f, IQR24/IQR12 max %.2f (%.1f min)", r, length(refits),
                  paste(lam[[r]], collapse = "/"), stab[r], growth24[r],
                  as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
qd_arr <- aperm(apply(qd_arr, 1:3, sort), c(2, 3, 4, 1)); dimnames(qd_arr) <- dimnames(ref$qgvar)
ref$qgvar_s <- qs_arr; ref$qgvar_d <- qd_arr; ref$lambda <- do.call(rbind, lam); ref$stable <- stab; ref$growth24 <- growth24
saveRDS(ref, out)
message("done")
