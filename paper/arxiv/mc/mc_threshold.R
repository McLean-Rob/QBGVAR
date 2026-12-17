# Monte Carlo 2: recovery of state-dependent (asymmetric) responses and of the predictive distribution in a
# two-country GVAR whose first country follows the threshold VAR of Mumtaz and Piffer (2022), as used by
# Velasco (2026), and whose second country loads on the first one's lagged variables.
#   A_t = Pi_r A_{t-1} + B_r eps_t,  r = 1 if A3_{t-1} <= 0, r = 2 otherwise  (A = (y1, y2, y3))
#   B_t = 0.5 B_{t-1} + 0.3 A_{t-1} + 0.5 nu_t
# design "linear" keeps country A in regime 1 at all times.
# design "gar" replaces country A by a Growth-at-Risk process in (f, g, p): financial conditions f, growth g
#   and inflation p, where stress (f > 0) adds a downside-only shock to growth whose size grows with f:
#   f_t = 0.7 f_{t-1} + 0.5 e1,  g_t = 0.3 g_{t-1} - 0.2 f_{t-1} - 0.6 max(f_{t-1}, 0) x_t + 0.5 e2,
#   p_t = 0.5 p_{t-1} + 0.1 g_{t-1} + 0.3 e3,  x_t ~ Exp(1) - 1 (mean zero, right skewed).
#   Here the target is the distributional response of growth (5/50/95% quantiles) to a unit impulse to f.
# For each replication: QBGVAR (7 quantile levels, ALD and Horseshoe) and the mean BGVAR are estimated on
# T = 200 observations. Compared with the true state-dependent generalized response to eps_3 = 1 from the
# last observation in regime 1 (computed by simulation with common random numbers):
#   * mean BGVAR GIRF, fixed-quantile GIRFs (tau = 0.1, 0.5, 0.9), all normalized to a unit impact on A.y3;
#   * the distributional (qsimulate) response to a unit impulse in the structural A.y3 equation.
# Also compared: the 5/50/95% predictive quantiles 1, 4 and 8 steps ahead from the end of the sample:
# qsimulate (full quantile system) and BGVAR (Gaussian), against the true predictive quantiles.
# design "threshold_vol" makes regime 2 a high-volatility regime (structural s.d. of A3 equal to 1.6 instead of
#   0.4), so that the state moves the tails as well as the mean.
# Run: Rscript mc_threshold.R reps cores out.rds design [T]
suppressPackageStartupMessages(library(QBGVAR))
args <- commandArgs(TRUE)
R      <- if(length(args) >= 1) as.integer(args[1]) else 100L
cores  <- if(length(args) >= 2) as.integer(args[2]) else 4L
out    <- if(length(args) >= 3) args[3] else "mc_threshold.rds"
design <- if(length(args) >= 4) args[4] else "threshold"
Tsim   <- if(length(args) >= 5) as.integer(args[5]) else 200L

Pi1 <- matrix(c(0.25, 0.25, -0.25, -0.25, 0.25, -0.25, 0.25, 0.25, 0.15), 3, 3, byrow = TRUE)
Pi2 <- matrix(c(0.50, 1.25, -1.75, -0.25, 0.50, -1.25, 0.25, 0.25, 0.15), 3, 3, byrow = TRUE)
B1  <- matrix(c(0.10, 0, 0, -0.20, 0.15, 0, 0.10, -0.10, 1.00), 3, 3, byrow = TRUE)
B2  <- matrix(c(0.10, 0, 0, -0.20, 0.15, 0, 0.10, -0.10, 0.40), 3, 3, byrow = TRUE)
if(design == "threshold_vol") B2[3, 3] <- 1.6

# one step of the DGP for many paths at once: state matrices (3 x N), shocks (3 x N)
step <- function(A, Bc, eA, eB){
  if(design == "gar"){
    # eA has 4 rows: three Gaussian shocks and a uniform used for the skewed growth shock
    x <- -log(pnorm(eA[4, ])) - 1
    An <- rbind(0.7 * A[1, ] + 0.5 * eA[1, ],
                0.3 * A[2, ] - 0.2 * A[1, ] - 0.6 * pmax(A[1, ], 0) * x + 0.5 * eA[2, ],
                0.5 * A[3, ] + 0.1 * A[2, ] + 0.3 * eA[3, ])
    return(list(A = An, B = 0.5 * Bc + 0.3 * A + 0.5 * eB))
  }
  r1 <- if(design == "linear") rep(TRUE, ncol(A)) else A[3, ] <= 0
  An <- matrix(0, 3, ncol(A))
  if(any(r1))  An[, r1]  <- Pi1 %*% A[, r1, drop = FALSE] + B1 %*% eA[1:3, r1, drop = FALSE]
  if(any(!r1)) An[, !r1] <- Pi2 %*% A[, !r1, drop = FALSE] + B2 %*% eA[1:3, !r1, drop = FALSE]
  list(A = An, B = 0.5 * Bc + 0.3 * A + 0.5 * eB)
}
simulate <- function(Tn, burn = 200){
  A <- matrix(0, 3, 1); Bc <- matrix(0, 3, 1); out <- matrix(NA, Tn + burn, 6)
  for(t in 1:(Tn + burn)){ s <- step(A, Bc, matrix(rnorm(4)), matrix(rnorm(3))); A <- s$A; Bc <- s$B; out[t, ] <- c(A, Bc) }
  out[-(1:burn), ]
}
# true responses / predictive distribution from state (A0, B0) at time t; horizon 0 = t + 1
truth_from <- function(A0, B0, H, N = 20000, impulse = 1){
  A <- matrix(A0, 3, N); Bc <- matrix(B0, 3, N); As <- A; Bs <- Bc
  base <- shocked <- array(NA, c(6, H + 1, N))
  for(h in 0:H){
    eA <- matrix(rnorm(4 * N), 4); eB <- matrix(rnorm(3 * N), 3)
    s1 <- step(A, Bc, eA, eB)
    # unit structural impulse: eps_3 + 1 (one regime-1 s.d. of A3) in the threshold designs; f + 1 in "gar"
    eA2 <- eA; if(h == 0) eA2[shock_eq, ] <- eA2[shock_eq, ] + impulse / shock_scale
    s2 <- step(As, Bs, eA2, eB)
    A <- s1$A; Bc <- s1$B; As <- s2$A; Bs <- s2$B
    base[, h + 1, ] <- rbind(A, Bc); shocked[, h + 1, ] <- rbind(As, Bs)
  }
  dr <- sapply(alphas, function(a) apply(shocked, c(1, 2), quantile, a) - apply(base, c(1, 2), quantile, a), simplify = "array")
  list(girf = apply(shocked - base, c(1, 2), mean), pred = base, dr = dr)
}

vn <- c(paste0("AA.y", 1:3), paste0("BB.y", 1:3))
H <- 12
alphas <- c(0.05, 0.50, 0.95)
shock_eq <- if(design == "gar") 1 else 3          # structural equation hit by the impulse
shock_scale <- if(design == "gar") 0.5 else 1     # s.d. of that structural shock (regime 1)
shock_var <- vn[shock_eq]
# Simulated predictive distribution of a bgvar object (one lag, no trend) from the last observation:
# y_{T+h} = c + A y_{T+h-1} + Ginv e,  e ~ N(0, S), for posterior draws of (A, c, S, Ginv).
mean_forecast <- function(mb, H, ndraw, paths, seed){
  set.seed(seed)
  sr <- mb$stacked.results; X <- mb$xglobal; K <- ncol(X); Tn <- nrow(X)
  idx <- round(seq(1, dim(sr$A_large)[3], length.out = ndraw))
  out <- array(NA_real_, c(K, H, ndraw * paths))
  for(s in seq_along(idx)){
    A <- sr$A_large[, , idx[s]]; Fm <- A[, 1:K]; c0 <- A[, K + 1]
    Sig <- sr$Ginv_large[, , idx[s]] %*% sr$S_large[, , idx[s]] %*% t(sr$Ginv_large[, , idx[s]])
    L <- t(chol((Sig + t(Sig)) / 2))
    y <- matrix(X[Tn, ], K, paths)
    for(h in 1:H){
      y <- Fm %*% y + c0 + L %*% matrix(rnorm(K * paths), K)
      out[, h, (s - 1) * paths + 1:paths] <- y
    }
  }
  out
}

one_rep <- function(seed){
  set.seed(seed)
  Y <- simulate(Tsim)
  Data <- list(AA = ts(Y[, 1:3], frequency = 4, start = c(1970, 1)), BB = ts(Y[, 4:6], frequency = 4, start = c(1970, 1)))
  colnames(Data$AA) <- colnames(Data$BB) <- paste0("y", 1:3)
  W <- matrix(c(0, 1, 1, 0), 2, 2, dimnames = list(c("AA", "BB"), c("AA", "BB")))
  t0 <- Sys.time()
  m <- qbgvar(Data, W, plag = 1, tau = c(0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95), draws = 1000, burnin = 1000,
              chains = 1, mean.args = list(draws = 1000, burnin = 1000, prior = "NG", SV = FALSE),
              cores = 1, seed = seed, verbose = FALSE)
  m <- qbgvar_global(m, draws = 500, verbose = FALSE)
  Tn <- nrow(m$xglobal)
  # (a) responses: start from the last observation in regime 1
  st <- if(design == "gar") max(which(m$xglobal[, "AA.y1"] > 0)) else max(which(m$xglobal[, "AA.y3"] <= 0))
  tr <- truth_from(m$xglobal[st, 1:3], m$xglobal[st, 4:6], H)
  sh <- get_shockinfo("girf"); sh$shock <- shock_var
  ir <- irf(m, n.ahead = H, shockinfo = sh, quantiles = 0.5, verbose = FALSE)$data
  ir <- ir[ir$model %in% c("mean", "q0.10", "q0.50", "q0.90"), ]
  imp <- with(ir[ir$response == shock_var & ir$horizon == 0, ], setNames(value, model))
  ir$value <- ir$value / imp[ir$model]
  sim <- qsimulate(m, shock = shock_var, theta = 1, type = "impulse", n.ahead = H, draws = 500, paths = 40,
                   start = st, seed = seed, cores = 1)
  dsim <- apply(sim$sims[, , 2, ] - sim$sims[, , 1, ], c(1, 2), mean, na.rm = TRUE)
  resp <- rbind(
    data.frame(method = ir$model, response = ir$response, horizon = ir$horizon, value = ir$value),
    data.frame(method = "qsimulate", response = rep(vn, H + 1), horizon = rep(0:H, each = 6), value = as.numeric(dsim)),
    data.frame(method = "truth", response = rep(vn, H + 1), horizon = rep(0:H, each = 6), value = as.numeric(tr$girf)))
  # distributional responses: effect on the 5/50/95% quantiles (mean BGVAR: the same shift, its GIRF, at every quantile)
  qdr <- sapply(alphas, function(a) apply(sim$sims[, , 2, ], c(1, 2), quantile, a, na.rm = TRUE) -
                                    apply(sim$sims[, , 1, ], c(1, 2), quantile, a, na.rm = TRUE), simplify = "array")
  mg <- ir[ir$model == "mean", ]
  mg <- mg[order(mg$horizon, match(mg$response, vn)), ]
  drs <- do.call(rbind, lapply(seq_along(alphas), function(k) rbind(
    data.frame(method = "qsimulate", alpha = alphas[k], response = rep(vn, H + 1), horizon = rep(0:H, each = 6), value = as.numeric(qdr[, , k])),
    data.frame(method = "truth", alpha = alphas[k], response = rep(vn, H + 1), horizon = rep(0:H, each = 6), value = as.numeric(tr$dr[, , k])),
    data.frame(method = "mean", alpha = alphas[k], response = mg$response, horizon = mg$horizon, value = mg$value * imp["mean"]))))
  # (b) predictive quantiles from the end of the sample (h = 1, 4, 8 steps ahead)
  trp <- truth_from(m$xglobal[Tn, 1:3], m$xglobal[Tn, 4:6], 7, impulse = 0)$pred
  simb <- qsimulate(m, shock = shock_var, theta = 0, type = "impulse", n.ahead = 7, draws = 500, paths = 40,
                    seed = seed + 1, cores = 1)$sims[, , 1, ]
  # Gaussian predictive distribution of the mean BGVAR from y_T. (predict.bgvar, as in BGVAR, starts its
  # recursion from the regressors of the last observation, which contain y_{T-1}, so it is not used here.)
  mbs <- mean_forecast(m$mean, 8, ndraw = 500, paths = 40, seed = seed + 2)
  pr <- list()
  for(h in c(1, 4, 8)) for(p in c(0.05, 0.5, 0.95)) for(v in seq_along(vn)){
    pr[[length(pr) + 1]] <- data.frame(h = h, p = p, response = vn[v],
      truth = quantile(trp[v, h, ], p, names = FALSE),
      qsimulate = quantile(simb[v, h, ], p, names = FALSE, na.rm = TRUE),
      bgvar = quantile(mbs[v, h, ], p, names = FALSE),
      regime_end = if(design == "gar") as.integer(m$xglobal[Tn, "AA.y1"] > 0) + 1 else as.integer(m$xglobal[Tn, "AA.y3"] > 0) + 1)
  }
  list(resp = cbind(seed = seed, resp), dr = cbind(seed = seed, drs), pred = cbind(seed = seed, do.call(rbind, pr)),
       stable = m$global_info, minutes = as.numeric(difftime(Sys.time(), t0, units = "mins")))
}

res <- parallel::mclapply(seq_len(R), function(s) tryCatch(one_rep(5000 + s), error = function(e) conditionMessage(e)),
                          mc.cores = cores)
ok <- vapply(res, is.list, TRUE)
if(any(!ok)) message("failed: ", paste(unique(unlist(res[!ok])), collapse = " | "))
saveRDS(list(design = design, resp = do.call(rbind, lapply(res[ok], `[[`, "resp")),
             dr = do.call(rbind, lapply(res[ok], `[[`, "dr")),
             pred = do.call(rbind, lapply(res[ok], `[[`, "pred")),
             minutes = vapply(res[ok], `[[`, 0, "minutes")), out)
message(sprintf("%s: %d of %d reps", design, sum(ok), R))
