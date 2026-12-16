# Timing of the distributional simulation and the quantile-on-quantile surface on eerData
# (43 countries, 230 variables). eerData is in levels, so some draws are explosive; for applied work use
# growth rates. The point here is speed.
suppressMessages(library(QBGVAR))
data(eerData)
cores <- as.integer(Sys.getenv("QB_CORES", "4"))
t0 <- system.time(m <- if(file.exists("/tmp/qs/eer5.rds")) readRDS("/tmp/qs/eer5.rds") else suppressWarnings(qbgvar(Data = eerData, W = W.trade0012, plag = 1, tau = c(0.1, 0.25, 0.5, 0.75, 0.9),
                             draws = 300, burnin = 300, chains = 2, cores = cores, verbose = FALSE, mean.model = FALSE)))[3]
t1 <- system.time(s <- qsimulate(m, shock = "US.stir", theta = c(0.1, 0.5, 0.9), n.ahead = 8, draws = 200, paths = 50,
                                 cores = cores))[3]
print(s)
d <- distributional_response(s, probs = c(0.05, 0.5, 0.95))
print(subset(d, response == "EA.y" & horizon %in% c(0, 4, 8)))
t2 <- system.time(q <- qq_surface(m, shock = "US.stir", response = "US.y", theta = c(0.1, 0.25, 0.5, 0.75, 0.9),
                                  tau = c(0.05, 0.25, 0.5, 0.75, 0.95), horizon = 4, draws = 200, paths = 50,
                                  cores = cores))[3]
print(round(q$surface[, , 1], 5))
cat(sprintf("fit 5 quantiles: %.1fs | qsimulate 4 scenarios x 10000 paths x 9 horizons: %.1fs | QQ surface 5x5: %.1fs\n",
            t0, t1, t2))
