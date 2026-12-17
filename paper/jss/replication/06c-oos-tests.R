## Validation (4): formal tests behind the out-of-sample claims.
library("QBGVAR")
## QB_OOS=direct evaluates the direct projections of 03b-oos-direct.R instead of the iterated system
which_oos <- Sys.getenv("QB_OOS", "qbgvar")
o <- readRDS(if (which_oos == "direct") "../results/oos_direct.rds" else "../results/oos_qbgvar.rds")$oos; bgq <- readRDS("../results/oos_bgvar.rds")
tick <- function(y, q, t) (y - q) * (t - (y < q))
nw <- function(Z, L) {                      # Newey-West long-run covariance of the columns of Z (demeaned)
  Z <- sweep(as.matrix(Z), 2, colMeans(Z)); n <- nrow(Z); V <- crossprod(Z) / n
  if (L > 0) for (l in 1:L) { G <- crossprod(Z[-(1:l), , drop = FALSE], Z[1:(n - l), , drop = FALSE]) / n
    V <- V + (1 - l / (L + 1)) * (G + t(G)) }
  V
}
dm <- function(d, h) {                      # Diebold-Mariano with the Harvey-Leybourne-Newbold correction
  d <- d[is.finite(d)]; n <- length(d); v <- nw(matrix(d), h - 1)[1, 1]
  s <- mean(d) / sqrt(v / n) * sqrt((n + 1 - 2 * h + h * (h - 1) / n) / n)
  c(n = n, mean = mean(d), stat = s, p = 2 * pt(-abs(s), n - 1))
}
gw <- function(d, h) {                      # Giacomini-White conditional test, instruments (1, d_{t-h})
  n <- length(d); idx <- (h + 1):n; idx <- idx[is.finite(d[idx]) & is.finite(d[idx - h])]
  Z <- cbind(1, d[idx - h]) * d[idx]; zb <- colMeans(Z); V <- nw(Z, h - 1)
  st <- length(idx) * drop(t(zb) %*% solve(V, zb)); c(stat = st, p = pchisq(st, 2, lower.tail = FALSE))
}
cal <- function(y, q, t, h, how) if (how == "none") q else conformal_quantiles(y, q, t, "split", h = h)
rows <- list(); pooled <- list()
for (j in seq_along(o$horizons)) for (k in seq_along(o$tau)) for (how in c("none", "split")) {
  h <- o$horizons[j]; t <- o$tau[k]; D <- NULL
  for (v in o$variables) {
    y <- o$realized[v, j, ]
    d <- tick(y, cal(y, o$quantiles[v, j, , k], t, h, how), t) - tick(y, cal(y, bgq[v, j, , k], t, h, how), t)
    D <- cbind(D, d)
    rows[[length(rows) + 1]] <- data.frame(variable = v, horizon = h, tau = t, calibration = how,
      t(dm(d, h)), gw_stat = gw(d, h)[["stat"]], gw_p = gw(d, h)[["p"]])
  }
  pd <- rowMeans(D)                         # cross-sectional average loss differential
  pooled[[length(pooled) + 1]] <- data.frame(horizon = h, tau = t, calibration = how, t(dm(pd, h)),
    gw_p = gw(pd, h)[["p"]], wins = sum(colMeans(D, na.rm = TRUE) < 0))
}
cases <- do.call(rbind, rows); pooled <- do.call(rbind, pooled)
cases$p_holm <- ave(cases$p, cases$horizon, cases$tau, cases$calibration, FUN = function(p) p.adjust(p, "holm"))
names(cases)[names(cases) == "stat"] <- "dm"; names(pooled)[names(pooled) == "stat"] <- "dm"
## lower-tail claim pooled across both horizons and both lower levels (tau = 0.10, 0.25), split-calibrated
low <- NULL
for (j in seq_along(o$horizons)) for (k in which(o$tau <= 0.25)) {
  h <- o$horizons[j]; t <- o$tau[k]
  low <- cbind(low, rowMeans(sapply(o$variables, function(v) { y <- o$realized[v, j, ]
    tick(y, cal(y, o$quantiles[v, j, , k], t, h, "split"), t) - tick(y, cal(y, bgq[v, j, , k], t, h, "split"), t) })))
}
## calibrated vs raw QBGVAR at tau = 0.10, h = 4 (the article says calibration worsens it)
cr <- do.call(rbind, lapply(o$variables, function(v) { j <- which(o$horizons == 4); k <- which(o$tau == 0.1)
  y <- o$realized[v, j, ]; q <- o$quantiles[v, j, , k]
  data.frame(variable = v, t(dm(tick(y, cal(y, q, 0.1, 4, "split"), 0.1) - tick(y, q, 0.1), 4))) }))
## backtests: rejections at 5% per model and calibration
ev <- if (which_oos == "direct") cbind(model = "Direct", evaluate_oos(o, tau = o$tau, calibration = c("none", "split"))) else
  readRDS("../results/oos_eval.rds")$ev
bt <- do.call(rbind, lapply(split(ev, list(ev$model, ev$calibration, ev$horizon)), function(z)
  data.frame(model = z$model[1], calibration = z$calibration[1], horizon = z$horizon[1], cases = nrow(z),
             kupiec = sum(z$kupiec_p < .05, na.rm = TRUE), christoffersen_cc = sum(z$cc_p < .05, na.rm = TRUE),
             dq = sum(z$dq_p < .05, na.rm = TRUE), gaglianone = sum(z$gaglianone_p < .05, na.rm = TRUE))))
out <- list(cases = cases, pooled = pooled, lower_tail = dm(rowMeans(low, na.rm = TRUE), 4),
            calib_vs_raw = cr, backtests = bt)
saveRDS(out, if (which_oos == "direct") "../results/validation_oos_direct.rds" else "../results/validation_oos.rds")
print(pooled, digits = 3); print(out$lower_tail); print(cr, digits = 3); print(bt)
cat("cases with p < 0.10 (raw p) by calibration and sign:\n")
print(with(cases, table(calibration, sig = ifelse(p < .1, ifelse(dm < 0, "QBGVAR better", "BGVAR better"), "n.s."))))
cat("after Holm within (h, tau):\n")
print(with(cases, table(calibration, sig = ifelse(p_holm < .1, ifelse(dm < 0, "QBGVAR better", "BGVAR better"), "n.s."))))
