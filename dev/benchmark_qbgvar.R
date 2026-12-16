# Timing and convergence of the quantile models on eerData (43 countries, 230 variables).
suppressMessages(library(QBGVAR))
data(eerData)
cores <- as.integer(Sys.getenv("QB_CORES", "4"))
tau <- as.numeric(strsplit(Sys.getenv("QB_TAU", "0.05,0.5,0.95"), ",")[[1]])
t <- system.time(m <- qbgvar(Data = eerData, W = W.trade0012, plag = 1, tau = tau, draws = "auto", burnin = 1000,
                             chains = 2, cores = cores, mean.model = FALSE, verbose = TRUE))[3]
print(m)
cat(sprintf("tau = %s | cores = %d | %.1f minutes\n", paste(tau, collapse = ","), cores, t / 60))
print(aggregate(cbind(rhat, ess, draws) ~ tau, data = m$diagnostics, FUN = function(z) round(c(min = min(z), med = median(z), max = max(z)), 3)))
