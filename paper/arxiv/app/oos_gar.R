# Out-of-sample Growth-at-Risk evaluation on pesaranData (28 countries, 1979Q2-2019Q4), following the
# protocol of Bjornland, Hardy and Korobilis: expanding windows, quantile scores relative to a benchmark,
# Diebold-Mariano tests on the tick loss and coverage backtests.
# Variables (quarterly, in percent): annualized output growth 400 dlog(y), annualized inflation 400 Dp,
# changes in the short and long rates (annualized, percentage points), equity returns 100 d(eq) (eq is in logs).
# Models: quantile GVAR (7 levels, ALD, Horseshoe, one lag; forecasts by distributional simulation) and the
# mean BGVAR (NG prior, one lag) with constant volatility and with stochastic volatility (Gaussian predictive
# distribution from y_T with the end-of-sample covariance, as in BGVAR; explosive draws discarded).
# Origins 2000Q1 onward, re-estimation every 4 quarters, horizons 1 and 4.
# Run: Rscript oos_gar.R cores out.rds [draws] [variables, e.g. y,Dp,eq]
suppressPackageStartupMessages(library(QBGVAR))
args  <- commandArgs(TRUE)
cores <- if(length(args) >= 1) as.integer(args[1]) else 4L
out   <- if(length(args) >= 2) args[2] else "oos_gar.rds"
draws <- if(length(args) >= 3) as.integer(args[3]) else 500L
keep  <- if(length(args) >= 4) strsplit(args[4], ",")[[1]] else c("y", "Dp", "r", "lr", "eq")   # variable set
every <- 4L; hor <- c(1, 4)
probs <- c(0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95)

data(pesaranData)
growth <- lapply(pesaranData, function(x){
  x <- zoo::coredata(x); n <- nrow(x); d1 <- function(v) diff(x[, v])
  d <- cbind(y = 400 * d1("y"), Dp = 400 * x[-1, "Dp"],
             r = if("r" %in% colnames(x)) 400 * d1("r") else NULL,
             lr = if("lr" %in% colnames(x)) 400 * d1("lr") else NULL,
             eq = if("eq" %in% colnames(x)) 100 * d1("eq") else NULL)
  d <- d[, intersect(keep, colnames(d)), drop = FALSE]
  ts(d, start = c(1979, 3), frequency = 4)
})
cN <- names(growth)
gv <- paste0(cN, ".y")

t0 <- Sys.time()
base <- qbgvar(growth, W.8016, plag = 1, tau = probs, draws = 100, burnin = 100, chains = 1, mean.model = FALSE,
               cores = cores, seed = 1, verbose = FALSE)
X <- base$xglobal; Tx <- nrow(X)
dates <- seq(1979.5, by = 0.25, length.out = Tx)
start <- which(abs(dates - 2000) < 1e-8) - 1          # first origin: 1999Q4, first target 2000Q1
reuse <- Sys.getenv("OOS_REUSE_QGVAR")       # path of an earlier output whose quantile GVAR forecasts are reused
if(nzchar(reuse)){
  old <- readRDS(reuse)
  oos <- list(quantiles = old$qgvar, realized = old$realized, origin_dates = old$origins, origins = start:(Tx - 1))
} else {
  oos <- qbgvar_oos(base, variables = gv, horizons = hor, start = start, end = Tx - 1, refit.every = every,
                    draws = draws, burnin = draws, paths = 20, cores = cores, seed = 11, verbose = TRUE)
}
message("QGVAR done: ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min")

# mean BGVAR benchmarks on the same windows and origins
mean_fc <- function(mb, origin_rows, ndraw = 300, paths = 20, seed = 1){
  set.seed(seed)
  sr <- mb$stacked.results; K <- ncol(X)
  ord <- match(colnames(X), colnames(mb$xglobal)); stopifnot(!anyNA(ord))
  idx <- round(seq(1, dim(sr$A_large)[3], length.out = ndraw))
  res <- array(NA_real_, c(length(gv), length(hor), length(origin_rows), length(probs)))
  sims <- array(NA_real_, c(length(gv), length(hor), length(origin_rows), ndraw * paths))
  sel <- match(gv, colnames(mb$xglobal))
  for(s in seq_along(idx)){
    A <- sr$A_large[, , idx[s]]; Fm <- A[, 1:K]; c0 <- A[, K + 1]
    Sig <- sr$Ginv_large[, , idx[s]] %*% sr$S_large[, , idx[s]] %*% t(sr$Ginv_large[, , idx[s]])
    L <- t(chol((Sig + t(Sig)) / 2))
    for(o in seq_along(origin_rows)){
      y <- matrix(X[origin_rows[o], ord], K, paths)      # X columns reordered to the bgvar ordering
      for(h in 1:max(hor)){
        y <- Fm %*% y + c0 + L %*% matrix(rnorm(K * paths), K)
        j <- match(h, hor); if(!is.na(j)) sims[, j, o, (s - 1) * paths + 1:paths] <- y[sel, ]
      }
    }
  }
  for(p in seq_along(probs)) res[, , , p] <- apply(sims, 1:3, quantile, probs[p], names = FALSE)
  res
}
origins <- oos$origins
refits <- origins[seq(1, length(origins), by = every)]
qm <- qs <- array(NA_real_, dim(oos$quantiles), dimnames = dimnames(oos$quantiles))
for(r in seq_along(refits)){
  nxt <- if(r < length(refits)) refits[r + 1] else Inf
  os <- origins[origins >= refits[r] & origins < nxt]
  # data up to the refit origin (row refits[r] of X corresponds to the refits[r]-th quarter after 1979Q2)
  sub <- lapply(growth, function(x) window(x, end = time(x)[refits[r]]))
  for(sv in c(FALSE, TRUE)){
    set.seed(100 + r)
    mb <- bgvar(Data = sub, W = W.8016, plag = 1, draws = draws, burnin = draws, prior = "NG", SV = sv,
                eigen = TRUE, verbose = FALSE)     # discard explosive draws (modulus > 1.05), the BGVAR default
    f <- mean_fc(mb, os, seed = 200 + r)
    if(sv) qs[, , match(os, origins), ] <- f else qm[, , match(os, origins), ] <- f
  }
  message("mean window ", r, " of ", length(refits), " (", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min)")
}
saveRDS(list(qgvar = oos$quantiles, bgvar = qm, bgvar_sv = qs, realized = oos$realized, tau = probs,
             horizons = hor, origins = oos$origin_dates, minutes = as.numeric(difftime(Sys.time(), t0, units = "mins"))), out)
message("done")
