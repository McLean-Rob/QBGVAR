# Tables of the out-of-sample Growth-at-Risk evaluation (Section 10). Run from paper/arxiv:
#   Rscript app/make_oos_tables.R [app/results/oos_direct.rds] [tag]
suppressPackageStartupMessages(library(QBGVAR))
args <- commandArgs(TRUE)
x <- readRDS(if(length(args)) args[1] else "app/results/oos_direct.rds")
tag <- if(length(args) >= 2) args[2] else ""      # a tag writes only the csv summaries, with the tag in their names
tab <- if(nzchar(tag)) tempdir() else "tables"; res <- "app/results"
f2 <- function(v) formatC(v, format = "f", digits = 2)
qlab <- function(d){ d <- as.numeric(d); sprintf("%dQ%d", floor(d + 1e-9), round(4 * (d - floor(d + 1e-9))) + 1) }
models <- c(qgvar = "QGVAR", bgvar = "BGVAR", bgvar_sv = "BGVAR-SV", direct = "Direct QR")
vars <- dimnames(x$qgvar)[[1]]; tau <- x$tau; hor <- x$horizons; nO <- dim(x$qgvar)[3]
ncal <- 10L; ev <- (ncal + 1):nO                     # the first 10 origins only feed the conformal calibration
tick <- function(y, q, t) (y - q) * (t - (y < q))

# conformal (split) calibration of every model, variable, horizon and level, with past errors only
cal <- lapply(names(models), function(m){
  q <- x[[m]]
  for(v in vars) for(j in seq_along(hor)) for(k in seq_along(tau))
    q[v, j, , k] <- conformal_quantiles(x$realized[v, j, ], x[[m]][v, j, , k], tau[k], method = "split", h = hor[j], min.cal = ncal)
  q })
names(cal) <- names(models)
fc <- list(raw = x[names(models)], cal = cal)

score <- function(type, m, j, k) {             # total tick loss over countries and evaluation origins
  y <- x$realized[, j, ev]; q <- fc[[type]][[m]][, j, ev, k]; sum(tick(y, q, tau[k]), na.rm = TRUE) }
dm <- function(type, m1, m2, j, k) {            # country-by-country Diebold-Mariano tests
  t(sapply(vars, function(v){
    r <- qs_compare(x$realized[v, j, ev], fc[[type]][[m1]][v, j, ev, k], fc[[type]][[m2]][v, j, ev, k], tau[k], h = hor[j])
    c(r$dm, r$p.value) })) }
rows <- list()
for(type in c("raw", "cal")) for(j in seq_along(hor)) for(k in c(seq_along(tau), NA)){
  ks <- if(is.na(k)) seq_along(tau) else k
  s <- sapply(names(models), function(m) sum(sapply(ks, function(kk) score(type, m, j, kk))))
  d <- if(!is.na(k)) dm(type, "qgvar", "bgvar_sv", j, k) else matrix(NA, 1, 2)
  rows[[length(rows) + 1]] <- data.frame(type = type, h = hor[j], tau = if(is.na(k)) NA else tau[k],
    t(s), r_bgvar = s["qgvar"] / s["bgvar"], r_sv = s["qgvar"] / s["bgvar_sv"], r_direct = s["qgvar"] / s["direct"],
    dm_plus = sum(d[, 2] < 0.05 & d[, 1] < 0, na.rm = TRUE), dm_minus = sum(d[, 2] < 0.05 & d[, 1] > 0, na.rm = TRUE),
    row.names = NULL)
}
agg <- do.call(rbind, rows)
write.csv(agg, file.path(res, paste0("oos_qs_summary", tag, ".csv")), row.names = FALSE)

lines <- c("\\begin{table}[t]\\centering\\small",
  sprintf("\\caption{Out-of-sample quantile scores for output growth in %d economies, forecast origins %s to %s (the first %d origins only feed the calibration). Entries: total quantile score of the quantile GVAR, pooled over countries and origins, relative to the benchmark (below one favours the quantile GVAR). Calibrated: every model's quantiles are corrected by split conformal calibration with past forecast errors. DM$^{+}$ / DM$^{-}$: economies where the Diebold--Mariano test on the tick loss rejects at 5\\%% in favour of / against the quantile GVAR relative to BGVAR-SV. Rows ``avg'' sum the scores over the seven levels $0.05, \\dots, 0.95$.}\\label{tab:oos}",
          length(vars), qlab(x$origins[ncal + 1]), qlab(tail(x$origins, 1)), ncal),
  "\\begin{tabular}{llrrrrrrrrr}", "\\toprule",
  " & & \\multicolumn{3}{c}{Raw} & \\multicolumn{5}{c}{Calibrated} \\\\",
  "\\cmidrule(lr){3-5}\\cmidrule(lr){6-10}",
  "$h$ & $\\tau$ & BGVAR & BGVAR-SV & Direct & BGVAR & BGVAR-SV & Direct & DM$^{+}$ & DM$^{-}$ \\\\", "\\midrule")
sel <- function(type, h, t) agg[agg$type == type & agg$h == h & (if(is.na(t)) is.na(agg$tau) else (!is.na(agg$tau) & abs(agg$tau - t) < 1e-9)), ]
for(h in hor){
  for(t in c(0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95, NA)){
    a <- sel("raw", h, t); b <- sel("cal", h, t)
    lines <- c(lines, paste0(if(identical(t, 0.05)) h else "", " & ", if(is.na(t)) "avg" else t, " & ",
      paste(c(f2(a$r_bgvar), f2(a$r_sv), f2(a$r_direct), f2(b$r_bgvar), f2(b$r_sv), f2(b$r_direct),
              if(is.na(t)) c("", "") else c(b$dm_plus, b$dm_minus)), collapse = " & "), " \\\\"))
  }
  if(h != tail(hor, 1)) lines <- c(lines, "\\addlinespace")
}
lines <- c(lines, "\\bottomrule", "\\end{tabular}", "\\end{table}")
writeLines(lines, file.path(tab, "oos_qs.tex"))

# backtests of one-step forecasts: average hit rate and number of economies where the test rejects at 5%
bt <- list()
for(type in c("raw", "cal")) for(m in names(models)) for(v in vars) for(t in c(0.05, 0.10, 0.95)){
  k <- match(t, tau)
  r <- tryCatch(quantile_backtest(x$realized[v, 1, ev], fc[[type]][[m]][v, 1, ev, k], t), error = function(e) NULL)
  if(!is.null(r)) bt[[length(bt) + 1]] <- cbind(type = type, model = m, variable = v, r)
}
bt <- do.call(rbind, bt)
write.csv(bt, file.path(res, paste0("oos_backtests", tag, ".csv")), row.names = FALSE)
rej <- function(p) sum(p < 0.05, na.rm = TRUE)
lines <- c("\\begin{table}[t]\\centering\\small",
  sprintf("\\caption{Backtests of one-quarter-ahead quantile forecasts of output growth in %d economies, raw and after split conformal calibration: average hit rate and number of economies where the test rejects at 5\\%%. UC: Kupiec unconditional coverage; CC: Christoffersen conditional coverage; DQ: dynamic quantile test of Engle and Manganelli; QMZ: quantile Mincer--Zarnowitz test of Gaglianone et al.}\\label{tab:oosbt}", length(vars)),
  "\\begin{tabular}{lllrrrrr}", "\\toprule", "$\\tau$ & Model & & Hit rate & UC & CC & DQ & QMZ \\\\", "\\midrule")
for(t in c(0.05, 0.10, 0.95)){
  for(m in names(models)) for(type in c("raw", "cal")){
    d <- bt[bt$model == m & bt$type == type & abs(bt$tau - t) < 1e-9, ]
    lines <- c(lines, paste0(if(m == "qgvar" && type == "raw") t else "", " & ", if(type == "raw") models[[m]] else "",
      " & ", if(type == "raw") "raw" else "calibrated", " & ", f2(mean(d$hit_rate)), " & ", rej(d$kupiec_p), " & ",
      rej(d$cc_p), " & ", rej(d$dq_p), " & ", rej(d$gaglianone_p), " \\\\"))
  }
  if(t != 0.95) lines <- c(lines, "\\addlinespace")
}
lines <- c(lines, "\\bottomrule", "\\end{tabular}", "\\end{table}")
writeLines(lines, file.path(tab, "oos_bt.tex"))
# predictive spread: median 90% interval width relative to the realized standard deviation
wid <- sapply(names(models), function(m) sapply(seq_along(hor), function(j)
  median(apply(x[[m]][, j, ev, 7] - x[[m]][, j, ev, 1], 1, median, na.rm = TRUE) / apply(x$realized[, j, ev], 1, sd, na.rm = TRUE))))
write.csv(wid, file.path(res, paste0("oos_width", tag, ".csv")))
print(agg[, c("type", "h", "tau", "r_bgvar", "r_sv", "r_direct", "dm_plus", "dm_minus")], digits = 3)
print(wid, digits = 3)
print(aggregate(cbind(hit_rate, kupiec_p < 0.05, cc_p < 0.05, dq_p < 0.05, gaglianone_p < 0.05) ~ type + model + tau, bt, mean), digits = 2)
