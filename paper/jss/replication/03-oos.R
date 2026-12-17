## Out-of-sample evaluation (Section 4.2): QBGVAR re-estimated every year on expanding windows,
## BGVAR (mean model, NG prior with stochastic volatility) re-estimated at every origin.
source("00-data.R")
stopifnot(packageVersion("QBGVAR") >= "0.1.0")
library("parallel")
cores <- as.integer(Sys.getenv("QB_CORES", "4"))
model <- readRDS("../results/model_ald.rds")$model
model$mean <- NULL; invisible(gc())   # forked workers need only the quantile models
vars <- c("US.y", "DE.y", "GB.y", "JP.y")
hor  <- c(1, 4)
dates <- time(growthData$US)
start <- which(abs(dates - 2000) < 1e-8)            # first origin 2000Q1
end   <- length(dates) - 1                          # last origin with an observed one-step target

t_q <- system.time(
  oos <- qbgvar_oos(model, variables = vars, horizons = hor, start = start, end = end, refit.every = 4,
                    draws = 1000, burnin = 1000, paths = 20, cores = cores, seed = 571)
)[3]
saveRDS(list(oos = oos, time = t_q), "../results/oos_qbgvar.rds")

cat("03-oos done\n")
