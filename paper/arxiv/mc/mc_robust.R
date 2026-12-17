# Monte Carlo 4: predictive distributions under non-Gaussian and heteroskedastic designs.
# Two-country GVAR. Country A holds financial conditions f, growth g and inflation p:
#   f_t = 0.7 f_{t-1} + 0.5 s_t e1_t
#   g_t = 0.3 g_{t-1} - 0.2 f_{t-1} + 0.5 s_t c_t e2_t
#   p_t = 0.5 p_{t-1} + 0.1 g_{t-1} + 0.3 s_t e3_t
# and country B loads on A's lagged variables: B_t = 0.5 B_{t-1} + 0.3 A_{t-1} + 0.5 s_t nu_t.
# Designs (all shocks have mean zero and unit variance unless stated):
#   gauss : e, nu ~ N(0, 1), s_t = c_t = 1                                (control: the mean model is right)
#   t3    : e, nu ~ Student t(3) scaled to unit variance                  (heavy tails)
#   skew  : e2 = -(Exp(1) - 1) (left skewed growth shocks), others N(0,1) (asymmetry)
#   ls    : c_t = exp(0.5 f_{t-1}) / exp(0.125)                           (location-scale: f moves the spread of g)
#   sv    : s_t = exp(h_t / 2), h_t = 0.95 h_{t-1} + 0.3 eta_t             (common stochastic volatility)
# For each replication (T = 200 unless set): QBGVAR (7 quantile levels, ALD, Horseshoe), the mean BGVAR with
# constant volatility and the mean BGVAR with stochastic volatility are estimated. Their 1-, 4- and 8-step
# predictive quantiles (5, 10, 25, 50, 75, 90, 95%) from the end of the sample are compared with the true
# conditional quantiles, computed by simulating the DGP from the true state at T (including h_T in "sv").
# Run: Rscript mc_robust.R reps cores out.rds design [T]
suppressPackageStartupMessages(library(QBGVAR))
args <- commandArgs(TRUE)
R      <- if(length(args) >= 1) as.integer(args[1]) else 100L
cores  <- if(length(args) >= 2) as.integer(args[2]) else 4L
out    <- if(length(args) >= 3) args[3] else "mc_robust.rds"
design <- if(length(args) >= 4) args[4] else "t3"
Tn     <- if(length(args) >= 5) as.integer(args[5]) else 200L
stopifnot(design %in% c("gauss", "t3", "skew", "ls", "sv"))

# shocks: 7 x N matrix (3 for A, 3 for B, 1 for the volatility)
draw_shocks <- function(N){
  e <- matrix(rnorm(7 * N), 7)
  if(design == "t3") e[1:6, ] <- matrix(rt(6 * N, 3) / sqrt(3), 6)
  if(design == "skew") e[2, ] <- -(rexp(N) - 1)
  e
}
# state: 7 x N (A = 1:3, B = 4:6, h = 7)
step <- function(S, e){
  f <- S[1, ]; g <- S[2, ]; p <- S[3, ]; h <- S[7, ]
  if(design == "sv") h <- 0.95 * h + 0.3 * e[7, ]
  s <- if(design == "sv") exp(h / 2) else 1
  cc <- if(design == "ls") exp(0.5 * f - 0.125) else 1
  rbind(0.7 * f + 0.5 * s * e[1, ],
        0.3 * g - 0.2 * f + 0.5 * s * cc * e[2, ],
        0.5 * p + 0.1 * g + 0.3 * s * e[3, ],
        0.5 * S[4:6, , drop = FALSE] + 0.3 * S[1:3, , drop = FALSE] + 0.5 * rep(s, each = 3) * e[4:6, , drop = FALSE],
        h)
}
simulate <- function(Tn, burn = 200){
  S <- matrix(0, 7, 1); out <- matrix(NA, Tn + burn, 7)
  for(t in 1:(Tn + burn)){ S <- step(S, draw_shocks(1)); out[t, ] <- S }
  out[-(1:burn), ]
}
truth_pred <- function(S0, H, N = 20000){
  S <- matrix(S0, 7, N); out <- array(NA, c(6, H, N))
  for(h in 1:H){ S <- step(S, draw_shocks(N)); out[, h, ] <- S[1:6, ] }
  out
}
# Gaussian predictive distribution of a bgvar fit (one lag, no trend) from y_T. With SV the error
# covariance is the one stored for the end of the sample and kept fixed over the horizon, as in BGVAR.
mean_forecast <- function(mb, H, ndraw, paths, seed){
  set.seed(seed)
  sr <- mb$stacked.results; X <- mb$xglobal; K <- ncol(X); Tx <- nrow(X)
  idx <- round(seq(1, dim(sr$A_large)[3], length.out = ndraw))
  out <- array(NA_real_, c(K, H, ndraw * paths))
  for(s in seq_along(idx)){
    A <- sr$A_large[, , idx[s]]; Fm <- A[, 1:K]; c0 <- A[, K + 1]
    Sig <- sr$Ginv_large[, , idx[s]] %*% sr$S_large[, , idx[s]] %*% t(sr$Ginv_large[, , idx[s]])
    L <- t(chol((Sig + t(Sig)) / 2))
    y <- matrix(X[Tx, ], K, paths)
    for(h in 1:H){
      y <- Fm %*% y + c0 + L %*% matrix(rnorm(K * paths), K)
      out[, h, (s - 1) * paths + 1:paths] <- y
    }
  }
  out
}

vn <- c(paste0("AA.y", 1:3), paste0("BB.y", 1:3))
probs <- c(0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95)
hs <- c(1, 4, 8)

one_rep <- function(seed){
  set.seed(seed)
  Y <- simulate(Tn)
  Data <- list(AA = ts(Y[, 1:3], frequency = 4, start = c(1970, 1)), BB = ts(Y[, 4:6], frequency = 4, start = c(1970, 1)))
  colnames(Data$AA) <- colnames(Data$BB) <- paste0("y", 1:3)
  W <- matrix(c(0, 1, 1, 0), 2, 2, dimnames = list(c("AA", "BB"), c("AA", "BB")))
  t0 <- Sys.time()
  m <- qbgvar(Data, W, plag = 1, tau = probs, draws = 1000, burnin = 1000, chains = 1,
              mean.args = list(draws = 1000, burnin = 1000, prior = "NG", SV = FALSE),
              cores = 1, seed = seed, verbose = FALSE)
  m <- qbgvar_global(m, draws = 500, verbose = FALSE)
  set.seed(seed + 3)
  msv <- bgvar(Data = Data, W = W, plag = 1, draws = 1000, burnin = 1000, prior = "NG", SV = TRUE,
               eigen = FALSE, verbose = FALSE)
  trp <- truth_pred(Y[Tn, ], max(hs))
  simb <- qsimulate(m, shock = "AA.y1", theta = 0, type = "impulse", n.ahead = max(hs) - 1, draws = 500, paths = 40,
                    seed = seed + 1, cores = 1)$sims[, , 1, ]
  mb  <- mean_forecast(m$mean, max(hs), ndraw = 500, paths = 40, seed = seed + 2)
  mbs <- mean_forecast(msv,    max(hs), ndraw = 500, paths = 40, seed = seed + 4)
  pr <- expand.grid(response = vn, p = probs, h = hs, stringsAsFactors = FALSE)
  qf <- function(a, v, h, p) quantile(a[match(v, vn), h, ], p, names = FALSE, na.rm = TRUE)
  pr$truth     <- mapply(function(v, h, p) qf(trp, v, h, p), pr$response, pr$h, pr$p)
  pr$qsimulate <- mapply(function(v, h, p) qf(simb, v, h, p), pr$response, pr$h, pr$p)
  pr$bgvar     <- mapply(function(v, h, p) qf(mb, v, h, p), pr$response, pr$h, pr$p)
  pr$bgvar_sv  <- mapply(function(v, h, p) qf(mbs, v, h, p), pr$response, pr$h, pr$p)
  pr$fT <- Y[Tn, 1]; pr$hT <- Y[Tn, 7]
  list(pred = cbind(seed = seed, pr), minutes = as.numeric(difftime(Sys.time(), t0, units = "mins")))
}

res <- parallel::mclapply(seq_len(R), function(s) tryCatch(one_rep(7000 + s), error = function(e) conditionMessage(e)),
                          mc.cores = cores)
ok <- vapply(res, is.list, TRUE)
if(any(!ok)) message("failed: ", paste(unique(unlist(res[!ok])), collapse = " | "))
saveRDS(list(design = design, T = Tn, pred = do.call(rbind, lapply(res[ok], `[[`, "pred")),
             minutes = vapply(res[ok], `[[`, 0, "minutes")), out)
message(sprintf("%s (T = %d): %d of %d reps", design, Tn, sum(ok), R))
