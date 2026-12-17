# Formal tests of the out-of-sample Growth-at-Risk comparisons (Section 10 and the validation appendix).
# For every quantile-GVAR variant against every benchmark, horizon, level (and the sum over levels), raw and
# after split conformal calibration:
#   * pooled Diebold-Mariano test: loss differential summed over the economies at every forecast origin,
#     t-statistic with a Newey-West variance (bandwidth h), two-sided p-value;
#   * conditional predictive ability test of Giacomini and White (2006) with instruments (1, d_{t-h}),
#     HAC variance, chi-square(2) p-value;
#   * the number of economies in which the country-level DM test rejects at 5% for / against the quantile GVAR.
# Run from paper/arxiv:  Rscript audit/audit_oos.R [app/results/oos_h4.rds] [tag] [economies, e.g. US,DE,GB,JP]
suppressPackageStartupMessages(library(QBGVAR))
args <- commandArgs(TRUE)
x <- readRDS(if(length(args)) args[1] else "app/results/oos_h4.rds")
tag <- if(length(args) >= 2) args[2] else ""
dir.create("audit/results", showWarnings = FALSE)
arr <- names(x)[sapply(x, function(a) is.array(a) && length(dim(a)) == 4)]
if(length(args) >= 3){                        # restrict the evaluation to a subset of economies
  keep <- paste0(strsplit(args[3], ",")[[1]], ".y")
  for(m in arr) x[[m]] <- x[[m]][keep, , , , drop = FALSE]
  x$realized <- x$realized[keep, , , drop = FALSE]
}
quant <- intersect(c("qgvar", "qgvar_s", "qgvar_p", "qgvar_d"), arr)
bench <- intersect(c("bgvar", "bgvar_sv", "direct"), arr)
vars <- dimnames(x$qgvar)[[1]]; tau <- x$tau; hor <- x$horizons; nO <- dim(x$qgvar)[3]
ncal <- 10L; ev <- (ncal + 1):nO
tick <- function(y, q, t) (y - q) * (t - (y < q))

cal <- lapply(arr, function(m){
  q <- x[[m]]
  for(v in vars) for(j in seq_along(hor)) for(k in seq_along(tau))
    q[v, j, , k] <- conformal_quantiles(x$realized[v, j, ], x[[m]][v, j, , k], tau[k], method = "split", h = hor[j], min.cal = ncal)
  q })
names(cal) <- arr
fc <- list(raw = x[arr], cal = cal)

nw <- function(u, L){                          # Newey-West long-run variance of a mean-zero matrix (T x q)
  u <- as.matrix(u); Tn <- nrow(u); S <- crossprod(u) / Tn
  if(L > 0) for(l in 1:L){ G <- crossprod(u[-(1:l), , drop = FALSE], u[1:(Tn - l), , drop = FALSE]) / Tn
    S <- S + (1 - l / (L + 1)) * (G + t(G)) }
  S }
loss <- function(type, m, j, ks)              # economies x evaluation origins, summed over the levels ks
  Reduce(`+`, lapply(ks, function(k) tick(x$realized[, j, ev], fc[[type]][[m]][, j, ev, k], tau[k])))

rows <- list()
for(type in c("raw", "cal")) for(j in seq_along(hor)) for(k in c(seq_along(tau), NA)){
  ks <- if(is.na(k)) seq_along(tau) else k; h <- hor[j]
  L <- lapply(setNames(arr, arr), function(m) loss(type, m, j, ks))
  for(m1 in quant) for(m2 in bench){
    D <- L[[m1]] - L[[m2]]                       # positive: the quantile GVAR loses
    d <- colSums(D, na.rm = TRUE); Tn <- length(d)
    tdm <- mean(d) / sqrt(nw(d - mean(d), h)[1, 1] / Tn)
    z <- cbind(1, c(rep(NA, h), head(d, -h))); ok <- complete.cases(z)
    zd <- z[ok, ] * d[ok]; mz <- colMeans(zd)
    gw <- length(d[ok]) * drop(t(mz) %*% solve(nw(sweep(zd, 2, mz), max(h - 1, 0)), mz))
    cdm <- if(!is.na(k)) t(sapply(vars, function(v){
      r <- qs_compare(x$realized[v, j, ev], fc[[type]][[m1]][v, j, ev, k], fc[[type]][[m2]][v, j, ev, k], tau[k], h = h)
      c(r$dm, r$p.value) })) else matrix(NA, 1, 2)
    rows[[length(rows) + 1]] <- data.frame(type = type, h = h, tau = if(is.na(k)) NA else tau[k], model = m1, bench = m2,
      ratio = sum(L[[m1]], na.rm = TRUE) / sum(L[[m2]], na.rm = TRUE), dm = tdm, p_dm = 2 * pnorm(-abs(tdm)),
      gw = gw, p_gw = pchisq(gw, 2, lower.tail = FALSE),
      dm_plus = sum(cdm[, 2] < 0.05 & cdm[, 1] < 0, na.rm = TRUE), dm_minus = sum(cdm[, 2] < 0.05 & cdm[, 1] > 0, na.rm = TRUE))
  }
}
out <- do.call(rbind, rows)
write.csv(out, sprintf("audit/results/audit_oos%s.csv", tag), row.names = FALSE)

# backtests (h = 1 and h = 4, every variant): hit rate, Kupiec, Christoffersen, DQ, quantile Mincer-Zarnowitz
bt <- list()
for(type in c("raw", "cal")) for(m in arr) for(j in seq_along(hor)) for(v in vars) for(t in c(0.05, 0.10, 0.90, 0.95)){
  k <- match(t, tau)
  r <- tryCatch(quantile_backtest(x$realized[v, j, ev], fc[[type]][[m]][v, j, ev, k], t), error = function(e) NULL)
  if(!is.null(r)) bt[[length(bt) + 1]] <- cbind(type = type, model = m, h = hor[j], variable = v, r)
}
bt <- do.call(rbind, bt)
write.csv(bt, sprintf("audit/results/audit_oos_bt%s.csv", tag), row.names = FALSE)
wid <- sapply(arr, function(m) sapply(seq_along(hor), function(j)
  median(apply(x[[m]][, j, ev, 7] - x[[m]][, j, ev, 1], 1, median, na.rm = TRUE) / apply(x$realized[, j, ev], 1, sd, na.rm = TRUE))))
write.csv(wid, sprintf("audit/results/audit_oos_width%s.csv", tag))
op <- options(width = 200)
print(out[is.na(out$tau) | out$tau %in% c(0.05, 0.1, 0.5, 0.95), ], digits = 3, row.names = FALSE)
print(wid, digits = 3)
print(aggregate(cbind(hit = hit_rate, uc = kupiec_p < 0.05, cc = cc_p < 0.05, dq = dq_p < 0.05) ~ type + model + h + tau, bt, mean), digits = 2)
