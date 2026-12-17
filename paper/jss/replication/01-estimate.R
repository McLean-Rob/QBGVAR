## Estimation of the quantile BGVAR used in Section 4.
## The quantile models are estimated first (in parallel), the mean model afterwards, so that the
## forked workers do not inherit the memory of the mean model's posterior.
source("00-data.R")
dir.create("../results", showWarnings = FALSE)
cores <- as.integer(Sys.getenv("QB_CORES", "4"))
tau <- c(0.10, 0.25, 0.50, 0.75, 0.90)

time_ald <- system.time(
  model <- qbgvar(Data = growthData, W = Wlist, plag = 1, tau = tau, prior = "HS",
                  draws = "auto", burnin = 2000, chains = 2, cores = cores, seed = 571,
                  mean.model = FALSE, expert = expert)
)[3]
cat(sprintf("Quantile models (ALD): %.1f minutes\n", time_ald / 60))
saveRDS(list(model = model, time = time_ald), "../results/model_quantile_only.rds")

if (!file.exists("../results/model_gb.rds")) {
time_gb <- system.time(
  model_gb <- qbgvar(Data = growthData, W = Wlist, plag = 1, tau = tau, inference = "gb",
                     draws = "auto", burnin = 2000, chains = 2, cores = cores, seed = 571,
                     mean.model = FALSE, expert = expert)
)[3]
saveRDS(list(model = model_gb, time = time_gb), "../results/model_gb.rds")
cat(sprintf("Quantile models (GB): %.1f minutes\n", time_gb / 60))
rm(model_gb); invisible(gc())
} else time_gb <- readRDS("../results/model_gb.rds")$time

## mean model: Normal-Gamma prior with stochastic volatility, as in Boeck et al. (2022);
## every fifth draw is stored (1,000 draws) to keep memory use moderate
set.seed(571)
time_mean <- system.time(
  model$mean <- bgvar(Data = growthData, W = Wlist, plag = 1, prior = "NG", SV = TRUE,
                      draws = 5000, burnin = 5000, thin = 5, eigen = 1.05, expert = expert, verbose = FALSE)
)[3]
cat(sprintf("Mean model: %.1f minutes\n", time_mean / 60))
## stability of the fixed-quantile systems at every level (no trimming), then the stable levels
radius <- qbgvar_global(model, draws = 1000, eigen = FALSE, cores = cores, verbose = FALSE)$global_info
saveRDS(radius, "../results/radius.rds")
print(radius)
stable_tau <- radius$tau[radius$median_radius < 1]
model <- qbgvar_global(model, draws = 1000, tau = stable_tau, cores = cores)
saveRDS(list(model = model, time = c(quantile = time_ald, gb = time_gb, mean = time_mean)),
        "../results/model_ald.rds")
saveRDS(c(quantile = time_ald, gb = time_gb, mean = time_mean), "../results/times.rds")
