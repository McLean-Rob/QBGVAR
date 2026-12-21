# Time the global stacking step of BGVAR 2.7.0 vs QBGVAR on the same country posteriors (eerData, 43 countries).
suppressMessages({library(BGVAR); library(QBGVAR)})
data(eerData, package = "BGVAR")
cap <- new.env()
orig <- BGVAR:::gvar_stacking
assignInNamespace("gvar_stacking", function(xglobal, plag, globalpost, draws, thin, trend, eigen, verbose) {
  cap$args <- list(xglobal, plag, globalpost, draws, thin, trend, eigen, verbose); orig(xglobal, plag, globalpost, draws, thin, trend, eigen, verbose)
}, ns = "BGVAR")
draws <- as.integer(Sys.getenv("QB_DRAWS", "500"))
set.seed(1)
invisible(BGVAR::bgvar(Data = eerData, W = W.trade0012, plag = 1, draws = draws, burnin = draws, prior = "NG", SV = TRUE, eigen = FALSE, verbose = FALSE))
t_old <- system.time(o <- do.call(orig, cap$args))[3]
t_new <- system.time(n <- do.call(QBGVAR:::gvar_stacking, c(cap$args, list(ncores = as.integer(Sys.getenv("QB_CORES", "1"))))))[3]
cat(sprintf("draws=%d  BGVAR %.1fs  QBGVAR %.1fs  speedup %.1fx  max diff %.1e\n", draws, t_old, t_new, t_old/t_new,
            max(abs(o$A_large - n$A_large), abs(o$F_eigen - n$F_eigen))))
