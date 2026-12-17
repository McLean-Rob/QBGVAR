# Are the out-of-sample forecasts of Section 10 affected by Monte Carlo error of the sampler?
#  (1) Direct Bayesian quantile GVAR (QGVAR-D): last estimation window, every economy, horizon and level,
#      four chains of 500 + 500 draws: split R-hat and bulk ESS of the coefficients, and the change in the
#      point forecast x'beta when the run length goes from 500 + 500 to 2000 + 2000.
#  (2) Simulated quantile GVAR (QGVAR): first and last estimation windows, one-step predictive quantiles of
#      growth from 500 + 500 draws with two different seeds and from 2000 + 2000 draws.
# Changes are expressed relative to the standard deviation of realized growth of each economy.
# Run from paper/arxiv:  Rscript audit/audit_chainlen.R [cores] [direct draws, default 500] [direct: skip part (2)]
suppressPackageStartupMessages(library(QBGVAR))
args <- commandArgs(TRUE)
cores <- if(length(args) >= 1) as.integer(args[1]) else 4L
nd    <- if(length(args) >= 2) as.integer(args[2]) else 500L
only_direct <- length(args) >= 3 && args[3] == "direct"
ref <- readRDS("app/results/oos_direct.rds")
hor <- ref$horizons; probs <- ref$tau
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
fit <- function(sub, n, seed) qbgvar(sub, W.8016, plag = 1, tau = probs, draws = n, burnin = n, chains = 1,
                                     mean.model = FALSE, cores = cores, seed = seed, verbose = FALSE)
base <- fit(growth, 20, 1); X <- base$xglobal; Tx <- nrow(X)
dates <- seq(1979.5, by = 0.25, length.out = Tx)
origins <- match(as.numeric(ref$origins), dates)
refits <- origins[seq(1, length(origins), by = 4)]
sdr <- apply(ref$realized[, 1, ], 1, sd)

# (1) direct regressions, last window
rl <- tail(refits, 1); os <- origins[origins >= rl]
tasks <- expand.grid(cc = seq_along(cN), j = seq_along(hor), k = seq_along(probs))
dres <- parallel::mclapply(seq_len(nrow(tasks)), function(i){
  cc <- tasks$cc[i]; h <- hor[tasks$j[i]]; k <- tasks$k[i]
  d <- QBGVAR:::.qb_country_design(cc, cN, X[seq_len(rl), , drop = FALSE], base$gW, NULL, c(1, 1), FALSE)
  Z <- cbind(d$Y, d$X[, grepl("\\*$", colnames(d$X)), drop = FALSE])
  colnames(Z) <- paste0(sub("\\*$", "s", colnames(Z)), ".lag1")
  n <- nrow(Z); est <- seq_len(n - h)
  des <- list(Y = d$Y[est + h, 1, drop = FALSE], X = cbind(Z[est, , drop = FALSE], cons = 1), M = 1)
  ch <- lapply(1:4, function(s){ set.seed(100 * i + s); QBGVAR:::.qb_country_tau(des, probs[k], nd, nd, 1L, "HS", base$args$control)$beta[[1]] })
  set.seed(100 * i + 9); long <- QBGVAR:::.qb_country_tau(des, probs[k], 2000, 2000, 1L, "HS", base$args$control)$beta[[1]]
  arr <- array(NA_real_, c(nd, 4, nrow(ch[[1]]))); for(s in 1:4) arr[, s, ] <- t(ch[[s]])
  dg <- QBGVAR:::diag_rhat_ess(arr)
  dn <- QBGVAR:::.qb_country_design(cc, cN, X, base$gW, NULL, c(1, 1), FALSE)
  Zn <- cbind(cbind(dn$Y, dn$X[, grepl("\\*$", colnames(dn$X)), drop = FALSE])[os - 1, , drop = FALSE], 1)
  c(rhat = max(dg$rhat), ess = min(dg$ess),
    dfc = unname(max(abs(Zn %*% (rowMeans(ch[[1]]) - rowMeans(long)))) / sdr[cc]))
}, mc.cores = cores)
dres <- do.call(rbind, dres)
direct <- c(rhat_lt_101 = mean(dres[, "rhat"] < 1.01), rhat_lt_105 = mean(dres[, "rhat"] < 1.05), rhat_max = max(dres[, "rhat"]),
            ess_min = min(dres[, "ess"]), ess_med = median(dres[, "ess"]),
            dfc_med = median(dres[, "dfc"]), dfc_max = max(dres[, "dfc"]))
print(round(direct, 3))
if(only_direct){ saveRDS(list(direct = direct, direct_all = dres), sprintf("audit/results/audit_chainlen_direct%d.rds", nd)); quit("no") }

# (2) simulated system, first and last window: one-step quantiles of growth
sys <- list()
for(rf in refits[c(1, length(refits))]){
  os <- origins[origins >= rf & origins < rf + 4]
  sub <- lapply(growth, function(x) window(x, end = time(x)[rf]))
  q <- lapply(list(a = c(500, 11), b = c(500, 12), long = c(2000, 13)), function(s){
    m <- fit(sub, s[1], s[2]); m$xglobal <- X
    qforecast(m, gv, horizons = 1, origins = os, draws = 500, paths = 20, probs = probs, seed = s[2],
              cores = cores, verbose = FALSE)$quantiles[, 1, , , drop = FALSE] })
  rel <- function(u, v) sweep(abs(u - v), 1, sdr, "/")
  sys[[length(sys) + 1]] <- data.frame(window = rf, tau = probs,
    seed_med = apply(rel(q$a, q$b), 4, median), seed_p90 = apply(rel(q$a, q$b), 4, quantile, 0.9),
    long_med = apply(rel(q$a, q$long), 4, median), long_p90 = apply(rel(q$a, q$long), 4, quantile, 0.9))
}
sys <- do.call(rbind, sys); print(sys, digits = 3)
saveRDS(list(direct = direct, direct_all = dres, system = sys), "audit/results/audit_chainlen.rds")
