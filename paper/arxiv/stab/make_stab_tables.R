# Table and tests of the stability-projection Monte Carlo (Section 9.8). Run from paper/arxiv.
f2 <- function(v) formatC(v, format = "f", digits = 2)
star <- function(p) ifelse(is.na(p), "", ifelse(p < 0.01, "^{***}", ifelse(p < 0.05, "^{**}", ifelse(p < 0.1, "^{*}", ""))))
ptest <- function(a, b){ ok <- is.finite(a) & is.finite(b) & a > 0 & b > 0
  d <- log(a[ok] / b[ok]); c(ratio = sum(a[ok]) / sum(b[ok]), p = t.test(d)$p.value, n = sum(ok)) }
rows <- list(); L <- c()
for(phi in c(0.5, 0.9, 0.95)){
  x <- readRDS(sprintf("stab/results/mc_stab_%s.rds", phi))
  mu <- aggregate(cbind(abs_err, cover) ~ seed + tau + method, x$mult, mean)
  st <- aggregate(stable ~ tau, x$info, mean); pj <- aggregate(projected ~ tau, x$info, mean)
  for(t in c(0.10, 0.50, 0.90)){
    g <- function(mt) mu[mu$tau == t & mu$method == mt, ]
    r <- g("raw"); pr <- g("project"); tr <- g("trim")
    a <- ptest(pr$abs_err, r$abs_err); tt <- merge(pr, tr, by = "seed"); b <- ptest(tt$abs_err.x, tt$abs_err.y)
    rows[[length(rows) + 1]] <- data.frame(phi = phi, tau = t, stable = st$stable[abs(st$tau - t) < 1e-9],
      projected = pj$projected[abs(pj$tau - t) < 1e-9], err_raw = mean(r$abs_err), err_proj = mean(pr$abs_err),
      ratio_raw = a["ratio"], p_raw = a["p"], ratio_trim = b["ratio"], p_trim = b["p"], n_trim = b["n"],
      cov_raw = mean(r$cover), cov_proj = mean(pr$cover), cov_trim = mean(tr$cover, na.rm = TRUE))
  }
  pe <- aggregate(err ~ seed + method + h, x$pred, mean)
  pe5 <- aggregate(err ~ seed + method + h, x$pred[x$pred$p %in% c(0.05, 0.95), ], mean)
  for(h in c(1, 4, 8)){
    a <- ptest(pe$err[pe$method == "project" & pe$h == h], pe$err[pe$method == "raw" & pe$h == h])
    b <- ptest(pe5$err[pe5$method == "project" & pe5$h == h], pe5$err[pe5$method == "raw" & pe5$h == h])
    rows[[length(rows) + 1]] <- data.frame(phi = phi, tau = NA, stable = NA, projected = NA, err_raw = NA, err_proj = NA,
      ratio_raw = a["ratio"], p_raw = a["p"], ratio_trim = b["ratio"], p_trim = b["p"], n_trim = h,
      cov_raw = NA, cov_proj = NA, cov_trim = NA)
  }
}
out <- do.call(rbind, rows); rownames(out) <- NULL
write.csv(out, "stab/results/mc_stab_summary.csv", row.names = FALSE)
print(out, digits = 3)
m <- out[!is.na(out$tau), ]; pr <- out[is.na(out$tau), ]
L <- c("\\begin{table}[t]\\centering\\footnotesize\\setlength{\\tabcolsep}{3.5pt}",
  "\\caption{Stability projection, Monte Carlo with a stable true system ($\\rho(\\Pi) = \\phi$, $T = 100$, 300 replications). Stable: share of unrestricted posterior draws whose fixed-quantile system is stable. Error: mean absolute error of the posterior median of the dynamic multipliers $F(\\tau)^h$, $h = 1, \\dots, 8$, over all 36 elements; ratios of the projected posterior to the unrestricted posterior (raw) and to the posterior with explosive draws discarded (trim), with paired $t$-tests of log ratios across replications ($^{*}$ 10\\%, $^{**}$ 5\\%, $^{***}$ 1\\%). Coverage: of 90\\% bands. Lower panel: mean absolute error of iterated predictive quantiles against the true conditional quantiles, projected relative to raw, all seven levels and the 5\\% and 95\\% levels.}\\label{tab:mcstab}",
  "\\begin{tabular}{llrrrrrrr}", "\\toprule",
  "$\\phi$ & $\\tau$ & Stable & Error (raw) & vs.\\ raw & vs.\\ trim & \\multicolumn{3}{c}{Coverage} \\\\",
  "\\cmidrule(lr){7-9}", " & & & & & & raw & trim & projected \\\\", "\\midrule")
for(i in seq_len(nrow(m))) L <- c(L, paste0(if(m$tau[i] == 0.1) m$phi[i] else "", " & ", f2(m$tau[i]), " & ", f2(m$stable[i]), " & ",
  formatC(m$err_raw[i], format = "f", digits = 3), " & $", f2(m$ratio_raw[i]), star(m$p_raw[i]), "$ & $", f2(m$ratio_trim[i]), star(m$p_trim[i]), "$ & ",
  f2(m$cov_raw[i]), " & ", f2(m$cov_trim[i]), " & ", f2(m$cov_proj[i]), " \\\\", if(m$tau[i] == 0.9 && m$phi[i] != 0.95) "\\addlinespace" else ""))
L <- c(L, "\\midrule", "\\multicolumn{9}{l}{\\emph{Iterated predictive quantiles, projected / raw}} \\\\",
  "$\\phi$ & & \\multicolumn{3}{c}{All levels: $h = 1, 4, 8$} & \\multicolumn{3}{c}{5\\% and 95\\%: $h = 1, 4, 8$} \\\\")
for(phi in c(0.5, 0.9, 0.95)){ q <- pr[pr$phi == phi, ]
  L <- c(L, paste0(phi, " & & ", paste(sprintf("$%s%s$", f2(q$ratio_raw), star(q$p_raw)), collapse = " & "), " & ",
                   paste(sprintf("$%s%s$", f2(q$ratio_trim), star(q$p_trim)), collapse = " & "), " & \\\\")) }
writeLines(c(L, "\\bottomrule", "\\end{tabular}", "\\end{table}"), "tables/mc5_stab.tex")
