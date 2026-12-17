# Builds the LaTeX tables and figures of Section 9 from the Monte Carlo results in results/.
# Run from paper/arxiv: Rscript mc/make_tables.R
res <- "mc/results"; tab <- "tables"; fig <- "figures"
f3 <- function(x) formatC(x, format = "f", digits = 2)
pct <- function(x) formatC(100 * x, format = "f", digits = 0)
meth <- c("ALD", "GB-iid-ratio", "GB-HAC-ratio", "GB-HAC-log")

## ---- MC1: coverage -------------------------------------------------------------------------------
d <- readRDS(file.path(res, "mc_coverage.rds"))
x <- d[d$coef == "x", ]
x$cell <- with(x, sprintf("%s|%d|%.1f", design, n, rho))
cells <- unique(x[, c("design", "n", "rho", "cell")]); cells <- cells[order(cells$design, cells$rho, cells$n), ]
taus <- sort(unique(x$tau))
cov <- aggregate(cover ~ method + tau + cell, x, mean)
wid <- aggregate(width ~ method + tau + cell + seed, x, mean)
ref <- wid[wid$method == "GB-HAC-log", c("tau", "cell", "seed", "width")]; names(ref)[4] <- "w0"
wid <- merge(wid, ref); wid$rel <- wid$width / wid$w0
relw <- aggregate(rel ~ method + tau + cell, wid, median)
lab <- function(c) { p <- strsplit(c, "\\|")[[1]]
  sprintf("%s, $T = %s$, $\\rho = %s$", if(p[1] == "baseline") "Baseline" else "Collinear", p[2], p[3]) }
lines <- c("\\begin{table}[t]\\centering\\footnotesize\\setlength{\\tabcolsep}{2.5pt}",
  "\\caption{Coverage (\\%) of nominal 90\\% credible intervals for the slope on $x_t$ in design~\\eqref{eq:dgp1}, 1{,}000 replications. The last column is the median width of the interval relative to GB-HAC-log, averaged over quantile levels.}\\label{tab:mc1}",
  paste0("\\begin{tabular}{ll", strrep("r", length(taus)), "r}"), "\\toprule",
  paste0("Design & Posterior & ", paste0("$\\tau = ", taus, "$", collapse = " & "), " & Width \\\\"), "\\midrule")
for(c in cells$cell){
  for(m in meth){
    v <- sapply(taus, function(t) cov$cover[cov$method == m & cov$tau == t & cov$cell == c])
    w <- mean(sapply(taus, function(t) relw$rel[relw$method == m & relw$tau == t & relw$cell == c]))
    lines <- c(lines, paste0(if(m == meth[1]) lab(c) else "", " & ", m, " & ", paste(pct(v), collapse = " & "), " & ", f3(w), " \\\\"))
  }
  if(c != tail(cells$cell, 1)) lines <- c(lines, "\\addlinespace")
}
lines <- c(lines, "\\bottomrule", "\\end{tabular}", "\\end{table}")
writeLines(lines, file.path(tab, "mc1_coverage.tex"))
# collinear z coefficient
z <- d[d$coef == "z", ]
if(nrow(z)){
  cz <- aggregate(cover ~ method + tau + n, z, mean)
  write.csv(cz, file.path(res, "mc1_collinear_z.csv"), row.names = FALSE)
}
write.csv(cov, file.path(res, "mc1_coverage.csv"), row.names = FALSE)
write.csv(relw, file.path(res, "mc1_relwidth.csv"), row.names = FALSE)
# summary ranges for the abstract: interior quantiles 0.10-0.90, baseline designs
inner <- cov[cov$tau >= 0.1 & cov$tau <= 0.9 & grepl("^baseline", cov$cell), ]
rg <- function(m) { v <- inner$cover[inner$method == m]; sprintf("%s--%s\\%% ", pct(min(v)), pct(max(v))) }
writeLines(rg("GB-HAC-log"), file.path(tab, "mc1_summary_gb.tex"))
writeLines(rg("ALD"), file.path(tab, "mc1_summary_ald.tex"))

## ---- MC2: impulse responses -----------------------------------------------------------------------
rmse_tab <- function(design){
  f <- file.path(res, sprintf("mc_%s.rds", design)); if(!file.exists(f)) return(NULL)
  r <- readRDS(f); x <- r$resp
  tr <- x[x$method == "truth", c("seed", "response", "horizon", "value")]; names(tr)[4] <- "truth"
  e <- merge(x[x$method != "truth", ], tr)
  e <- e[e$horizon >= 1, ]   # impact normalizations differ by construction; compare propagation
  out <- aggregate(cbind(se = (value - truth)^2) ~ method + response + seed, e, mean)
  out <- aggregate(se ~ method + response, out, function(v) mean(sqrt(v)))
  list(rmse = out, raw = x, minutes = r$minutes, n = length(unique(x$seed)))
}
mlab <- c(mean = "Mean BGVAR GIRF", q0.10 = "Fixed-quantile GIRF, $\\tau = 0.10$", q0.50 = "Fixed-quantile GIRF, $\\tau = 0.50$",
          q0.90 = "Fixed-quantile GIRF, $\\tau = 0.90$", qsimulate = "Distributional response (Algorithm~\\ref{alg:sim})")
vn <- c(paste0("AA.y", 1:3), paste0("BB.y", 1:3)); vlab <- c("$A_1$", "$A_2$", "$A_3$", "$B_1$", "$B_2$", "$B_3$")
T2 <- lapply(c("threshold", "linear"), rmse_tab); names(T2) <- c("threshold", "linear")
if(!is.null(T2$threshold)){
  lines <- c("\\begin{table}[t]\\centering\\footnotesize\\setlength{\\tabcolsep}{3.5pt}",
    sprintf("\\caption{Root mean squared error of estimated responses to a unit structural shock to $A_3$ against the true state-dependent generalized impulse response, averaged over horizons 1 to 12 and over %d replications (threshold) and %d replications (linear). Fixed-quantile and mean GIRFs are normalized to a unit impact on $A_3$.}\\label{tab:mc2}", T2$threshold$n, if(is.null(T2$linear)) 0L else T2$linear$n),
    paste0("\\begin{tabular}{l", strrep("r", 6), "}"), "\\toprule",
    paste0("Estimator & ", paste(vlab, collapse = " & "), " \\\\"), "\\midrule")
  for(dsn in c("threshold", "linear")){
    if(is.null(T2[[dsn]])) next
    lines <- c(lines, sprintf("\\multicolumn{7}{l}{\\emph{%s}} \\\\", if(dsn == "threshold") "Threshold VAR in country A" else "Linear VAR in country A (regime 1 only)"))
    rm <- T2[[dsn]]$rmse
    for(m in names(mlab)) lines <- c(lines, paste0(mlab[m], " & ", paste(f3(sapply(vn, function(v) rm$se[rm$method == m & rm$response == v])), collapse = " & "), " \\\\"))
    if(dsn == "threshold") lines <- c(lines, "\\addlinespace")
  }
  lines <- c(lines, "\\bottomrule", "\\end{tabular}", "\\end{table}")
  writeLines(lines, file.path(tab, "mc2_irf.tex"))
  writeLines(sprintf("%.0f ", 60 * median(T2$threshold$minutes)), file.path(tab, "mc2_time.tex"))
  # figure: true vs estimated responses (median across replications and 10-90% band)
  pdf(file.path(fig, "mc2_irf.pdf"), width = 9, height = 5.6)
  par(mfrow = c(2, 3), mar = c(3.2, 3.2, 2, 0.6), mgp = c(2, 0.6, 0), cex = 0.85)
  x <- T2$threshold$raw; H <- 0:12
  cols <- c(truth = "black", mean = "#d95f02", q0.10 = "#1b9e77", qsimulate = "#7570b3")
  for(v in seq_along(vn)){
    q <- function(m, p) sapply(H, function(h) quantile(x$value[x$method == m & x$response == vn[v] & x$horizon == h], p, na.rm = TRUE))
    rng <- range(c(q("qsimulate", 0.1), q("qsimulate", 0.9), q("truth", 0.5), q("mean", 0.5), q("q0.10", 0.5)), na.rm = TRUE)
    plot(H, q("truth", 0.5), type = "n", ylim = rng, xlab = "Horizon", ylab = "", main = vlab[v])
    polygon(c(H, rev(H)), c(q("qsimulate", 0.1), rev(q("qsimulate", 0.9))), col = adjustcolor(cols["qsimulate"], 0.2), border = NA)
    abline(h = 0, col = "grey70")
    lines(H, q("mean", 0.5), col = cols["mean"], lwd = 2, lty = 2)
    lines(H, q("q0.10", 0.5), col = cols["q0.10"], lwd = 2, lty = 3)
    lines(H, q("qsimulate", 0.5), col = cols["qsimulate"], lwd = 2)
    points(H, q("truth", 0.5), pch = 15, cex = 0.7)
    if(v == 1) legend("bottomright", c("True GIRF (median over replications)", "Mean BGVAR", "Fixed-quantile, tau = 0.10", "Distributional response (10-90%)"),
                      col = c("black", cols[c("mean", "q0.10", "qsimulate")]), lty = c(NA, 2, 3, 1), pch = c(15, NA, NA, NA), lwd = 2, bty = "n", cex = 0.75)
  }
  dev.off()
}

## ---- MC2b: distributional responses in the downside-risk design ------------------------------------
fg <- file.path(res, "mc_gar.rds")
if(file.exists(fg)){
  r <- readRDS(fg); x <- r$dr
  tr <- x[x$method == "truth", c("seed", "alpha", "response", "horizon", "value")]; names(tr)[5] <- "truth"
  e <- merge(x[x$method != "truth", ], tr)
  e <- e[e$horizon <= 8, ]
  o <- aggregate(cbind(se = (value - truth)^2) ~ method + alpha + response + seed, e, mean)
  o <- aggregate(se ~ method + alpha + response, o, function(v) mean(sqrt(v)))
  write.csv(o, file.path(res, "mc2_dr_rmse.csv"), row.names = FALSE)
  # median responses over replications at selected horizons, growth of A and B
  med <- aggregate(value ~ method + alpha + response + horizon, x, median)
  write.csv(med, file.path(res, "mc2_dr_median.csv"), row.names = FALSE)
  vg <- c("AA.y1", "AA.y2", "AA.y3", "BB.y1", "BB.y2", "BB.y3"); vgl <- c("$f$", "$g$", "$\\pi$", "$B_1$", "$B_2$", "$B_3$")
  lines <- c("\\begin{table}[t]\\centering\\footnotesize\\setlength{\\tabcolsep}{3.5pt}",
    sprintf("\\caption{Downside risk design~\\eqref{eq:gar}: root mean squared error of the estimated effect of a unit impulse to $f$ on the 5\\%%, 50\\%% and 95\\%% quantiles of each variable, against the true distributional response, averaged over horizons 0 to 8 and %d replications. The mean BGVAR implies the same shift (its GIRF) at every quantile.}\\label{tab:mc2dr}", length(unique(x$seed))),
    "\\begin{tabular}{llrrrrrr}", "\\toprule",
    paste0("Quantile & Estimator & ", paste(vgl, collapse = " & "), " \\\\"), "\\midrule")
  for(a in c(0.05, 0.5, 0.95)){
    for(m in c("qsimulate", "mean")) lines <- c(lines, paste0(if(m == "qsimulate") sprintf("%.0f\\%%", 100 * a) else "", " & ",
      if(m == "qsimulate") "Quantile GVAR" else "Mean BGVAR", " & ",
      paste(f3(sapply(vg, function(v) o$se[o$method == m & o$alpha == a & o$response == v])), collapse = " & "), " \\\\"))
    if(a != 0.95) lines <- c(lines, "\\addlinespace")
  }
  lines <- c(lines, "\\bottomrule", "\\end{tabular}", "\\end{table}")
  writeLines(lines, file.path(tab, "mc2_dr.tex"))
  pdf(file.path(fig, "mc2_dr.pdf"), width = 9, height = 3.4)
  par(mfrow = c(1, 3), mar = c(3.2, 3.2, 2, 0.6), mgp = c(2, 0.6, 0), cex = 0.85)
  H <- 0:8
  for(a in c(0.05, 0.5, 0.95)){
    q <- function(m, p) sapply(H, function(h) quantile(x$value[x$method == m & x$alpha == a & x$response == "AA.y2" & x$horizon == h], p, na.rm = TRUE))
    rng <- range(c(q("qsimulate", 0.1), q("qsimulate", 0.9), q("truth", 0.5), q("mean", 0.5), 0.05, -0.9))
    plot(H, q("truth", 0.5), type = "n", ylim = rng, xlab = "Horizon", ylab = "", main = sprintf("Growth, %.0f%% quantile", 100 * a))
    polygon(c(H, rev(H)), c(q("qsimulate", 0.1), rev(q("qsimulate", 0.9))), col = adjustcolor("#7570b3", 0.2), border = NA)
    abline(h = 0, col = "grey70")
    lines(H, q("mean", 0.5), col = "#d95f02", lwd = 2, lty = 2)
    lines(H, q("qsimulate", 0.5), col = "#7570b3", lwd = 2)
    points(H, q("truth", 0.5), pch = 15, cex = 0.7)
    if(a == 0.05) legend("bottomright", c("True", "Quantile GVAR (median, 10-90%)", "Mean BGVAR"), col = c("black", "#7570b3", "#d95f02"),
                         lty = c(NA, 1, 2), pch = c(15, NA, NA), lwd = 2, bty = "n", cex = 0.8)
  }
  dev.off()
}

## ---- MC3: predictive quantiles -----------------------------------------------------------------------
pr <- do.call(rbind, lapply(c("gar", "threshold", "linear"), function(dsn){
  f <- file.path(res, sprintf("mc_%s.rds", dsn)); if(!file.exists(f)) return(NULL)
  p <- readRDS(f)$pred; p$design <- dsn; p }))
if(!is.null(pr)){
  g <- pr[pr$design == "gar" & pr$response == "AA.y2", ]; g$design <- "gar_g"; pr <- rbind(pr, g)
  pr$e_q <- abs(pr$qsimulate - pr$truth); pr$e_b <- abs(pr$bgvar - pr$truth)
  a <- aggregate(cbind(e_q, e_b) ~ design + h + p, pr, mean)
  a$ratio <- a$e_q / a$e_b
  write.csv(a, file.path(res, "mc3_pred.csv"), row.names = FALSE)
  lines <- c("\\begin{table}[t]\\centering\\footnotesize\\setlength{\\tabcolsep}{3.5pt}",
    "\\caption{Mean absolute error of predictive quantiles against the true conditional quantiles, averaged over the six variables (and, in the second block, for growth alone) and the replications: distributional simulation of the quantile GVAR (QGVAR) and Gaussian predictive distribution of the mean BGVAR. Ratio below one favours the quantile GVAR.}\\label{tab:mc3}",
    "\\begin{tabular}{llrrrrrrrrr}", "\\toprule",
    " & & \\multicolumn{3}{c}{$h = 1$} & \\multicolumn{3}{c}{$h = 4$} & \\multicolumn{3}{c}{$h = 8$} \\\\",
    "\\cmidrule(lr){3-5}\\cmidrule(lr){6-8}\\cmidrule(lr){9-11}",
    "Design & Quantile & QGVAR & BGVAR & Ratio & QGVAR & BGVAR & Ratio & QGVAR & BGVAR & Ratio \\\\", "\\midrule")
  for(dsn in intersect(c("gar", "gar_g", "threshold", "linear"), unique(a$design))) for(p in c(0.05, 0.5, 0.95)){
    row <- unlist(lapply(c(1, 4, 8), function(h){ r <- a[a$design == dsn & a$h == h & a$p == p, ]; c(f3(r$e_q), f3(r$e_b), f3(r$ratio)) }))
    lines <- c(lines, paste0(if(p == 0.05) c(gar = "Downside risk", gar_g = "\\quad growth $g$ only", threshold = "Threshold", linear = "Linear")[[dsn]] else "", " & ", p, " & ", paste(row, collapse = " & "), " \\\\"))
  }
  lines <- c(lines, "\\bottomrule", "\\end{tabular}", "\\end{table}")
  writeLines(lines, file.path(tab, "mc3_pred.tex"))
}

## ---- MC4: predictive quantiles under non-Gaussian and heteroskedastic designs ------------------------
dl <- c(gauss = "Gaussian (control)", t3 = "Student-$t_3$ shocks", skew = "Skewed growth shocks",
        ls = "Location-scale in $f$", sv = "Stochastic volatility")
p4 <- do.call(rbind, lapply(names(dl), function(dsn){
  f <- file.path(res, sprintf("mc_robust_%s.rds", dsn)); if(!file.exists(f)) return(NULL)
  p <- readRDS(f)$pred; p$design <- dsn; p }))
if(!is.null(p4)){
  p4$e_q <- abs(p4$qsimulate - p4$truth); p4$e_b <- abs(p4$bgvar - p4$truth); p4$e_s <- abs(p4$bgvar_sv - p4$truth)
  for(scope in c("all", "growth")){
    pp <- if(scope == "all") p4 else p4[p4$response == "AA.y2", ]
    a <- aggregate(cbind(e_q, e_b, e_s) ~ design + h + p, pp, mean)
    av <- aggregate(cbind(e_q, e_b, e_s) ~ design + h, pp, mean); av$p <- "avg"
    a <- rbind(a, av[, names(a)])
    a$r_b <- a$e_q / a$e_b; a$r_s <- a$e_q / a$e_s
    write.csv(a, file.path(res, sprintf("mc4_pred_%s.csv", scope)), row.names = FALSE)
    nrep <- length(unique(p4$seed[p4$design == "gauss"]))
    lines <- c("\\begin{table}[t]\\centering\\footnotesize\\setlength{\\tabcolsep}{3.5pt}",
      sprintf("\\caption{Predictive quantiles under the designs of Section~\\ref{sec:mc-robust}%s: ratio of the mean absolute error of the quantile GVAR (QGVAR) to that of the Gaussian mean BGVAR with constant volatility (BGVAR) and with stochastic volatility (BGVAR-SV), against the true conditional quantiles, %d replications per design. Rows ``avg'' average the errors over the seven levels $0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95$. Ratios below one favour the quantile GVAR.}\\label{tab:mc4%s}",
        if(scope == "all") ", averaged over the six variables" else ", growth $g$ only", nrep, if(scope == "all") "" else "g"),
      "\\begin{tabular}{llrrrrrr}", "\\toprule",
      " & & \\multicolumn{2}{c}{$h = 1$} & \\multicolumn{2}{c}{$h = 4$} & \\multicolumn{2}{c}{$h = 8$} \\\\",
      "\\cmidrule(lr){3-4}\\cmidrule(lr){5-6}\\cmidrule(lr){7-8}",
      "Design & Quantile & BGVAR & BGVAR-SV & BGVAR & BGVAR-SV & BGVAR & BGVAR-SV \\\\", "\\midrule")
    for(dsn in intersect(names(dl), unique(a$design))){
      for(p in c("0.05", "0.5", "0.95", "avg")){
        row <- unlist(lapply(c(1, 4, 8), function(h){ r <- a[a$design == dsn & a$h == h & as.character(a$p) == p, ]; c(f3(r$r_b), f3(r$r_s)) }))
        lines <- c(lines, paste0(if(p == "0.05") dl[[dsn]] else "", " & ", p, " & ", paste(row, collapse = " & "), " \\\\"))
      }
      if(dsn != tail(intersect(names(dl), unique(a$design)), 1)) lines <- c(lines, "\\addlinespace")
    }
    lines <- c(lines, "\\bottomrule", "\\end{tabular}", "\\end{table}")
    writeLines(lines, file.path(tab, sprintf("mc4_pred%s.tex", if(scope == "all") "" else "_g")))
  }
}

## ---- MC2 revisited: threshold design with T = 500 and with regime-dependent volatility -----------------
T5 <- lapply(c("threshold", "threshold_T500", "threshold_vol"), rmse_tab); names(T5) <- c("threshold", "threshold_T500", "threshold_vol")
T5 <- T5[!vapply(T5, is.null, TRUE)]
if(length(T5) > 1){
  tl <- c(threshold = "Threshold, $T = 200$", threshold_T500 = "Threshold, $T = 500$", threshold_vol = "Threshold with volatile regime 2, $T = 200$")
  lines <- c("\\begin{table}[t]\\centering\\footnotesize\\setlength{\\tabcolsep}{3.5pt}",
    "\\caption{Threshold designs: root mean squared error of the estimated responses to a unit structural shock to $A_3$ against the true state-dependent GIRF, averaged over horizons 1 to 12 and over the replications (200 for $T = 200$, 100 for $T = 500$). The first block repeats Table~\\ref{tab:mc2}.}\\label{tab:mc2b}",
    paste0("\\begin{tabular}{l", strrep("r", 6), "}"), "\\toprule",
    paste0("Estimator & ", paste(vlab, collapse = " & "), " \\\\"), "\\midrule")
  for(dsn in names(T5)){
    lines <- c(lines, sprintf("\\multicolumn{7}{l}{\\emph{%s}} \\\\", tl[[dsn]]))
    rm <- T5[[dsn]]$rmse
    for(m in names(mlab)) lines <- c(lines, paste0(mlab[m], " & ", paste(f3(sapply(vn, function(v) rm$se[rm$method == m & rm$response == v])), collapse = " & "), " \\\\"))
    if(dsn != tail(names(T5), 1)) lines <- c(lines, "\\addlinespace")
  }
  lines <- c(lines, "\\bottomrule", "\\end{tabular}", "\\end{table}")
  writeLines(lines, file.path(tab, "mc2b_irf.tex"))
  # predictive quantiles in the threshold variants
  pv <- do.call(rbind, lapply(names(T5), function(dsn){ p <- readRDS(file.path(res, sprintf("mc_%s.rds", dsn)))$pred; p$design <- dsn; p }))
  pv$e_q <- abs(pv$qsimulate - pv$truth); pv$e_b <- abs(pv$bgvar - pv$truth)
  a <- aggregate(cbind(e_q, e_b) ~ design + h + p, pv, mean); a$ratio <- a$e_q / a$e_b
  write.csv(a, file.path(res, "mc2b_pred.csv"), row.names = FALSE)
}
