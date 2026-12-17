## Backtests of the out-of-sample forecasts (raw and conformally calibrated) and comparison with BGVAR.
library("QBGVAR")
o <- readRDS("../results/oos_qbgvar.rds"); oos <- o$oos
bgq <- readRDS("../results/oos_bgvar.rds")
bg <- oos; bg$quantiles <- bgq                        # BGVAR forecasts in the same container
cal <- c("none", "split", "aci")
ev_q <- evaluate_oos(oos, tau = oos$tau, calibration = cal)
ev_b <- evaluate_oos(bg,  tau = oos$tau, calibration = cal)
ev <- rbind(cbind(model = "QBGVAR", ev_q), cbind(model = "BGVAR", ev_b))
## quantile scores: QBGVAR against BGVAR, both raw and both split-conformal
cmp <- NULL
for (v in oos$variables) for (j in seq_along(oos$horizons)) for (k in seq_along(oos$tau)) {
  h <- oos$horizons[j]; tt <- oos$tau[k]; y <- oos$realized[v, j, ]
  q1 <- oos$quantiles[v, j, , k]; q2 <- bgq[v, j, , k]
  for (cl in c("none", "split")) {
    a <- if (cl == "none") q1 else conformal_quantiles(y, q1, tt, "split", h = h)
    b <- if (cl == "none") q2 else conformal_quantiles(y, q2, tt, "split", h = h)
    r <- tryCatch(qs_compare(y, a, b, tt, h = h), error = function(e) NULL)
    if (!is.null(r)) cmp <- rbind(cmp, cbind(variable = v, horizon = h, calibration = cl, r))
  }
}
saveRDS(list(ev = ev, cmp = cmp, time = o$time), "../results/oos_eval.rds")
print(aggregate(cbind(hit_rate, quantile_score) ~ model + calibration + horizon + tau, ev, mean))
print(cmp)
