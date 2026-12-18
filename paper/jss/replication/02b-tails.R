## Sensitivity of the in-sample predictive distributions to the tail treatment and to parameter
## uncertainty: share of PITs below 0.10 and above 0.90 (nominal 10% each), every fourth origin.
source("00-data.R")
cores <- as.integer(Sys.getenv("QB_CORES", "4"))
model <- readRDS("../results/model_ald.rds")$model
model$mean <- NULL; invisible(gc())
vars <- c("US.y", "DE.y", "JP.y", "GB.y")
origins <- seq(2, 158, by = 4)
run <- function(tails, draws, paths) {
  fc <- qforecast(model, variables = vars, horizons = c(1, 4), origins = origins, draws = draws,
                  paths = paths, tails = tails, seed = 571, cores = cores, verbose = FALSE)
  do.call(rbind, lapply(vars, function(v) do.call(rbind, lapply(c("1", "4"), function(h) {
    p <- fc$pit[v, h, ]; p <- p[is.finite(p)]
    q <- fc$quantiles[v, h, , ]
    data.frame(tails = tails, draws = draws, variable = v, horizon = as.integer(h),
               below10 = mean(p < 0.10), above90 = mean(p > 0.90),
               width90 = mean(q[, "0.95"] - q[, "0.05"]))
  }))))
}
out <- rbind(run("exponential", 200, 50), run("clamp", 200, 50))
## parameter uncertainty switched off: posterior mean of the coefficients (one "draw")
pm <- model
for (cc in names(pm$quantile)) for (nm in names(pm$quantile[[cc]])) {
  b <- pm$quantile[[cc]][[nm]]$beta
  pm$quantile[[cc]][[nm]]$beta <- lapply(b, function(x) x[, rep(1, 10), drop = FALSE] * 0 + rowMeans(x))
  pm$quantile[[cc]][[nm]]$sigma <- lapply(pm$quantile[[cc]][[nm]]$sigma, function(x) rep(mean(x), 10))
}
model <- pm
out <- rbind(out, transform(run("exponential", 10, 1000), draws = 0))
saveRDS(out, "../results/tails.rds")
print(aggregate(cbind(below10, above90, width90) ~ tails + draws + horizon, out, mean))
## unconditional 5-95% range of the data, for comparison
print(sapply(vars, function(v) { x <- model$xglobal[, v]; diff(quantile(x, c(0.05, 0.95))) }))
