## Diagnostics, structural analysis, distributional scenarios and densities (Sections 4.1 and 4.3).
source("00-data.R")
cores <- as.integer(Sys.getenv("QB_CORES", "4"))
model    <- readRDS("../results/model_ald.rds")$model
model_gb <- readRDS("../results/model_gb.rds")$model
stable <- model$global_info$tau   # fixed-quantile systems that passed the stability check
out <- list()
if (!file.exists("../results/diagnostics.rds")) {

## ---- 4.1 Diagnostics ------------------------------------------------------------------
out$print <- capture.output(print(model))
d <- model$diagnostics
out$conv <- do.call(rbind, lapply(split(d, d$tau), function(z) data.frame(
  tau = z$tau[1], equations = nrow(z), share_ok = mean(z$rhat <= 1.01 & z$ess >= 400),
  rhat_med = median(z$rhat), rhat_max = max(z$rhat), ess_min = min(z$ess), ess_med = median(z$ess),
  draws_med = median(z$draws), draws_max = max(z$draws))))
out$global_info <- model$global_info
out$mean_stable <- model$mean$stacked.results$trim.info
out$mean_summary <- capture.output(summary(model$mean))

## quantile crossing of the fitted conditional quantiles at the observed regressors
cN <- names(model$quantile); nms <- names(model$quantile[[1]])
cross <- NULL
for (cc in seq_along(cN)) {
  des <- QBGVAR:::.qb_country_design(cc, cN, model$xglobal, model$gW, NULL, model$args$lags, model$args$trend)
  for (j in seq_len(des$M)) {
    Xj <- if (j > 1) cbind(des$X, des$Y[, seq_len(j - 1), drop = FALSE]) else des$X
    eq <- colnames(des$Y)[j]
    fit <- sapply(nms, function(nm) drop(Xj %*% rowMeans(model$quantile[[cc]][[nm]]$beta[[eq]])))
    cross <- rbind(cross, data.frame(country = cN[cc], equation = eq,
                                     share = mean(apply(fit, 1, function(f) any(diff(f) < 0)))))
  }
}
out$crossing <- cross

## ALD vs generalized Bayes: posterior standard deviations and learning rates
gbcmp <- NULL
for (cc in seq_along(cN)) for (nm in nms) {
  a <- model$quantile[[cc]][[nm]]; g <- model_gb$quantile[[cc]][[nm]]
  for (eq in names(a$beta)) {
    sa <- apply(a$beta[[eq]], 1, sd); sg <- apply(g$beta[[eq]], 1, sd)
    gbcmp <- rbind(gbcmp, data.frame(country = cN[cc], tau = nm, equation = eq,
                                     ratio = median(sg / sa)))
  }
}
out$gb_ratio <- gbcmp
out$eta <- do.call(rbind, lapply(seq_along(cN), function(cc) do.call(rbind, lapply(nms, function(nm)
  data.frame(country = cN[cc], tau = nm, eta = model_gb$quantile[[cc]][[nm]]$eta)))))
saveRDS(out, "../results/diagnostics.rds")
}
rm(model_gb); invisible(gc())

## ---- 4.3 Structural analysis ------------------------------------------------------------
shock <- get_shockinfo("girf"); shock$shock <- "US.eq"; shock$scale <- -10
resp <- irf(model, n.ahead = 12, shockinfo = shock, tau = stable, verbose = FALSE)
saveRDS(resp$data, "../results/irf.rds")

fe <- gfevd(model, n.ahead = 8, tau = stable, cores = cores)
saveRDS(fe, "../results/gfevd.rds")
con_c <- connectedness(fe, by = "country")
con_v <- connectedness(fe, by = "variable")
saveRDS(list(country = con_c, variable = con_v), "../results/connectedness.rds")

dyn_sv <- connectedness_dynamic(model, method = "sv", horizon = 8, by = "country", cores = cores)
qmodel <- model; qmodel$mean <- NULL   # forked workers need only the quantile models
dyn_roll <- connectedness_dynamic(qmodel, method = "rolling", horizon = 8, by = "country", tau = c(0.10, 0.50),
                                  window = 80, step = 4, draws = 500, burnin = 500, mean = FALSE, cores = cores, seed = 571)
rm(qmodel)
saveRDS(list(sv = dyn_sv, rolling = dyn_roll), "../results/dynamic.rds")

## ---- Distributional scenario: US equity returns at their 5% conditional quantile -------
ys <- grep("\\.y$", colnames(model$xglobal), value = TRUE)
sim <- qsimulate(model, shock = "US.eq", theta = 0.05, type = "quantile", periods = 0:3, n.ahead = 8,
                 responses = c(ys, "US.eq"), draws = 1000, paths = 50, seed = 571, cores = cores)
dr <- distributional_response(sim, probs = c(0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95))
saveRDS(list(dr = dr, sim = sim), "../results/scenario.rds")
saveRDS(dr, "../results/scenario_summary.rds")   # the part the article reads

qq <- qq_surface(model, shock = "US.eq", response = "US.y", theta = c(0.10, 0.25, 0.50, 0.75, 0.90),
                 tau = c(0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95), horizon = c(1, 4),
                 periods = 0:3, draws = 500, paths = 50, seed = 571, cores = cores)
saveRDS(qq, "../results/qq.rds")

## ---- Growth-at-Risk densities ------------------------------------------------------------
fc <- qforecast(model, variables = c("US.y", "DE.y", "JP.y", "GB.y"), horizons = c(1, 4),
                draws = 200, paths = 50, seed = 571, cores = cores)
dens <- density_fit(fc)
saveRDS(list(fc = fc, dens = dens), "../results/densities.rds")
cat("02-analysis done\n")
