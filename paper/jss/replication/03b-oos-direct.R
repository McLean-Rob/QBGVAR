## Out-of-sample direct quantile projections (Section 4.6): qbgvar_direct() on the same origins, windows and
## refit schedule as 03-oos.R, with the asymmetric Laplace sampler and horseshoe prior of the country models.
source("00-data.R")
stopifnot(packageVersion("QBGVAR") >= "0.1.0.9000")
cores <- as.integer(Sys.getenv("QB_CORES", "4"))
model <- readRDS("../results/model_quantile_only.rds")$model
vars <- c("US.y", "DE.y", "GB.y", "JP.y")
dates <- time(growthData$US)
start <- which(abs(dates - 2000) < 1e-8); end <- length(dates) - 1
t_d <- system.time(
  dp <- qbgvar_direct(model, variables = vars, horizons = c(1, 4), start = start, end = end, refit.every = 4,
                      draws = 1000, burnin = 1000, cores = cores, seed = 571)
)[3]
saveRDS(list(oos = dp, time = t_d), "../results/oos_direct.rds")
cat(sprintf("03b-oos-direct done in %.1f minutes\n", t_d / 60))
