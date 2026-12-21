# Timing of global stacking, GIRF and GFEVD per quantile on eerData (43 countries, 230 variables).
suppressMessages(library(QBGVAR))
data(eerData)
cores <- as.integer(Sys.getenv("QB_CORES", "4"))
m <- suppressWarnings(qbgvar(Data = eerData, W = W.trade0012, plag = 1, tau = c(0.1, 0.5), draws = 500, burnin = 500,
                             chains = 2, cores = cores, verbose = FALSE,
                             mean.args = list(draws = 500, burnin = 500, prior = "NG", SV = TRUE, expert = list(cores = cores))))
t1 <- system.time(m <- qbgvar_global(m, draws = 500, eigen = FALSE, cores = cores, verbose = FALSE))[3]
for (nm in names(m$global)) { cat(nm, "spectral radius quantiles:\n"); print(round(quantile(m$global[[nm]]$stacked.results$F.eigen, c(0, .1, .5, .9, 1)), 3)) }
cat("mean model:\n"); print(round(quantile(m$mean$stacked.results$F.eigen, c(0, .1, .5, .9, 1)), 3))
print(m$global_info)
si <- get_shockinfo("girf"); si$shock <- "US.stir"; si$scale <- 1
t2 <- system.time(ir <- irf(m, n.ahead = 12, shockinfo = si, verbose = FALSE, expert = list(cores = cores)))[3]
print(subset(as.data.frame(ir), response == "EA.y" & horizon %in% c(0, 4, 8, 12) & stat == "Q50"))
t3 <- system.time(g <- gfevd(m, n.ahead = 12, verbose = FALSE, cores = cores))[3]
cn <- connectedness(g, by = "country")
cat(sprintf("stacking 2 quantiles x 500 draws: %.1fs | GIRF (mean + 2 quantiles): %.1fs | GFEVD: %.1fs\n", t1, t2, t3))
print(unique(cn$summary[, c("model", "total")]))
