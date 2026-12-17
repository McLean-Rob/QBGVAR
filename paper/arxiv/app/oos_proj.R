# Iterated multi-step Growth-at-Risk with the stability-projected posterior (QGVAR-P, Section 6.4), on the
# windows, origins and targets of oos_gar.R. At every re-estimation each posterior draw of each fixed-quantile
# system is projected onto the stable region (stab/stab_functions.R); forecasts come from Algorithm 1.
# Run from paper/arxiv:  Rscript app/oos_proj.R cores in.rds out.rds [draws] [rho_bar]
source("stab/stab_functions.R")
args  <- commandArgs(TRUE)
cores <- as.integer(args[1]); ref <- readRDS(args[2]); out <- args[3]
draws <- if(length(args) >= 4) as.integer(args[4]) else 300L
rho_bar <- if(length(args) >= 5) as.numeric(args[5]) else 1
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
base <- qbgvar(growth, W.8016, plag = 1, tau = probs, draws = 20, burnin = 20, chains = 1, mean.model = FALSE,
               cores = cores, seed = 1, verbose = FALSE)
X <- base$xglobal; dates <- seq(1979.5, by = 0.25, length.out = nrow(X))
origins <- match(as.numeric(ref$origins), dates); refits <- origins[seq(1, length(origins), by = 4)]
qp <- array(NA_real_, dim(ref$qgvar), dimnames = dimnames(ref$qgvar))
info <- list(); t0 <- Sys.time()
for(r in seq_along(refits)){
  nxt <- if(r < length(refits)) refits[r + 1] else Inf
  os <- origins[origins >= refits[r] & origins < nxt]
  sub <- lapply(growth, function(x) window(x, end = time(x)[refits[r]]))
  m <- qbgvar(sub, W.8016, plag = 1, tau = probs, draws = draws, burnin = draws, chains = 1, mean.model = FALSE,
              cores = cores, seed = 11 + r, verbose = FALSE)
  p <- project_stable(m, rho_bar = rho_bar, steps = 6L, cores = cores, check = FALSE)
  ms <- p$m; ms$xglobal <- X
  fc <- qforecast(ms, gv, horizons = hor, origins = os, draws = ndraws(ms), paths = 20, probs = probs,
                  seed = 11 + r, cores = cores, verbose = FALSE)
  qp[, , match(os, origins), ] <- fc$quantiles
  st <- qforecast(ms, colnames(X), horizons = c(12, 24), origins = refits[r], draws = 100, paths = 20,
                  probs = c(0.25, 0.75), seed = 5, cores = cores, verbose = FALSE)$quantiles
  iqr <- st[, , 1, 2] - st[, , 1, 1]
  info[[r]] <- data.frame(window = r, tau = probs, stable_before = colMeans(p$radius_before < rho_bar),
                          projected = colMeans(p$lambda < 1), lambda_med = apply(p$lambda, 2, median),
                          kept = length(p$keep) / draws, kappa_shrunk = mean(p$kappa < 1), iqr24_12 = max(iqr[, 2] / iqr[, 1]))
  message(sprintf("window %d of %d: projected %s, IQR24/IQR12 max %.2f (%.1f min)", r, length(refits),
                  paste(round(info[[r]]$projected, 2), collapse = "/"), info[[r]]$iqr24_12[1],
                  as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
ref$qgvar_p <- qp; ref$proj_info <- do.call(rbind, info)
saveRDS(ref, out); message("done")
