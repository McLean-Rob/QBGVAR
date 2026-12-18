## Mean BGVAR benchmark for Section 4.5 (run after 03-oos.R): NG prior with stochastic volatility,
## re-estimated at every origin, predictive quantiles at the levels of the quantile model.
## Kept separate from 03-oos.R so that forked workers do not carry the large quantile model.
source("00-data.R")
stopifnot(packageVersion("QBGVAR") >= "0.1.0")
library("parallel")
cores <- as.integer(Sys.getenv("QB_CORES", "4"))
oos <- readRDS("../results/oos_qbgvar.rds")$oos
vars <- oos$variables; hor <- oos$horizons; origins <- oos$origins
bg <- mclapply(origins, function(o) {
  dat <- lapply(growthData, function(x) window(x, end = time(x)[o]))
  set.seed(o)
  m <- bgvar(Data = dat, W = Wlist, expert = expert, plag = 1, draws = 2000, burnin = 1000, thin = 4,
             prior = "NG", SV = TRUE, eigen = 1.05, verbose = FALSE)
  ## QBGVAR >= 0.1.0 starts the predict() recursion from the last observation, so step h is the
  ## forecast of origin + h (BGVAR 2.7.0 starts one period earlier)
  p <- predict(m, n.ahead = max(hor), quantiles = oos$tau, verbose = FALSE)
  out <- p$fcast[vars, hor, , drop = FALSE]; rm(m, p); invisible(gc()); out
}, mc.cores = max(1, cores - 1), mc.preschedule = FALSE)
bgq <- array(NA_real_, dim(oos$quantiles), dimnames = dimnames(oos$quantiles))
for (i in seq_along(origins)) if (is.array(bg[[i]])) bgq[, , i, ] <- bg[[i]]
cat("failed origins:", sum(!sapply(bg, is.array)), "\n")
saveRDS(bgq, "../results/oos_bgvar.rds")
cat("03a-oos-bgvar done\n")
