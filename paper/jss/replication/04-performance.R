## Computing times of QBGVAR against BGVAR 2.7.0 on the same posterior draws (Section 5).
suppressMessages(library("BGVAR"))
source("00-data.R")
cores <- as.integer(Sys.getenv("QB_CORES", "4"))
model <- readRDS("../results/model_ald.rds")$model
mean_bg <- model$mean
tm <- function(expr) system.time(expr)[3]
out <- list()

## 1. global stacking of the mean model (same country posteriors, one core)
cap <- new.env()
orig <- BGVAR:::gvar_stacking
assignInNamespace("gvar_stacking", function(xglobal, plag, globalpost, draws, thin, trend, eigen, verbose) {
  cap$args <- list(xglobal, plag, globalpost, draws, thin, trend, eigen, verbose)
  orig(xglobal, plag, globalpost, draws, thin, trend, eigen, verbose)
}, ns = "BGVAR")
set.seed(571)
invisible(BGVAR::bgvar(Data = growthData, W = Wlist, expert = expert, plag = 1, draws = 1000, burnin = 1000, prior = "NG",
                       SV = TRUE, eigen = FALSE, verbose = FALSE))
t_old <- tm(st_old <- do.call(orig, cap$args))
t_new1 <- tm(st_new <- do.call(QBGVAR:::gvar_stacking, c(cap$args, list(ncores = 1L))))
t_new4 <- tm(do.call(QBGVAR:::gvar_stacking, c(cap$args, list(ncores = cores))))
out$stacking <- c(BGVAR = t_old, QBGVAR_1 = t_new1, QBGVAR_4 = t_new4,
                  maxdiff = max(abs(st_old$A_large - st_new$A_large)))

## 2. generalized impulse responses to one shock and 3. GFEVD, mean model with 5000 draws
si_bg <- BGVAR::get_shockinfo("girf"); si_bg$shock <- "US.eq"; si_bg$scale <- -10
si_qb <- QBGVAR::get_shockinfo("girf"); si_qb$shock <- "US.eq"; si_qb$scale <- -10
class(mean_bg) <- "bgvar"
t_irf_old <- tm(ir_old <- BGVAR::irf(mean_bg, n.ahead = 12, shockinfo = si_bg, verbose = FALSE))
t_irf_new <- tm(ir_new <- QBGVAR::irf(model, n.ahead = 12, shockinfo = si_qb, tau = numeric(0), verbose = FALSE))
med_new <- subset(ir_new$data, stat == "Q50")
out$irf <- c(BGVAR = t_irf_old, QBGVAR = t_irf_new)
out$irf_check <- list(old = ir_old$posterior[, , 1, "Q50"], new = med_new)

t_fe_old <- tm(fe_old <- BGVAR::gfevd(mean_bg, n.ahead = 8, running = TRUE, verbose = FALSE))
t_fe_new <- tm(fe_new <- QBGVAR::gfevd(model, n.ahead = 8, tau = numeric(0), cores = cores))
out$gfevd <- c(BGVAR = t_fe_old, QBGVAR = t_fe_new,
               maxdiff = max(abs(fe_old$FEVD[, , 8] - fe_new$fevd$mean[, , 8])))

## 4. distributional simulation: 5 quantile levels, 50,000 paths of 9 quarters, baseline + 3 scenarios
out$qsim <- tm(qsimulate(model, shock = "US.eq", theta = c(0.05, 0.5, 0.95), n.ahead = 8, periods = 0:3,
                         draws = 1000, paths = 50, seed = 1, cores = cores))
out$qsim1 <- tm(qsimulate(model, shock = "US.eq", theta = c(0.05, 0.5, 0.95), n.ahead = 8, periods = 0:3,
                          draws = 1000, paths = 50, seed = 1, cores = 1))
out$sessioninfo <- sessionInfo()
out$cpu <- tryCatch(system("lscpu | grep 'Model name'", intern = TRUE), error = function(e) NA)
saveRDS(out, "../results/performance.rds")
print(out[c("stacking", "irf", "gfevd", "qsim", "qsim1")])
