# Tables of the out-of-sample Growth-at-Risk evaluation (Section 10), from the formal tests of
# audit/audit_oos.R. Run from paper/arxiv, after
#   Rscript app/oos_gar.R ...; Rscript app/oos_direct.R ...; Rscript app/oos_h4.R ...;
#   Rscript app/oos_direct_bayes.R 4 app/results/oos_h4.rds app/results/oos_h4_d2000.rds 2000;
#   Rscript audit/audit_oos.R app/results/oos_h4_d2000.rds
x  <- readRDS("app/results/oos_h4_d2000.rds")
te <- read.csv("audit/results/audit_oos.csv")
bt <- read.csv("audit/results/audit_oos_bt.csv")
wd <- read.csv("audit/results/audit_oos_width.csv", row.names = 1)
f2 <- function(v) formatC(v, format = "f", digits = 2)
qlab <- function(d){ d <- as.numeric(d); sprintf("%dQ%d", floor(d + 1e-9), round(4 * (d - floor(d + 1e-9))) + 1) }
star <- function(p) ifelse(p < 0.01, "^{***}", ifelse(p < 0.05, "^{**}", ifelse(p < 0.1, "^{*}", "")))
quant <- c(qgvar = "QGVAR", qgvar_s = "QGVAR-S", qgvar_d = "QGVAR-D")
bench <- c(bgvar = "BGVAR", bgvar_sv = "BGVAR-SV", direct = "Direct")
ncal <- 10L; nO <- length(x$origins)

qs_table <- function(type, label, what){
  L <- c("\\begin{table}[t]\\centering\\footnotesize\\setlength{\\tabcolsep}{3pt}",
    sprintf("\\caption{Out-of-sample quantile scores for output growth in 28 economies, %s forecasts, origins %s to %s. Entries: total quantile score of each quantile GVAR variant, pooled over economies and origins, relative to the benchmark in the column (below one favours the quantile GVAR). Stars: pooled Diebold--Mariano test of equal accuracy (loss differential summed over economies at each origin, Newey--West variance with bandwidth $h$), two-sided, $^{*}$ 10\\%%, $^{**}$ 5\\%%, $^{***}$ 1\\%%. Rows ``avg'' sum the scores over the seven levels $0.05, \\dots, 0.95$.%s}\\label{%s}",
            what, qlab(x$origins[ncal + 1]), qlab(x$origins[nO]),
            if(type == "cal") " All forecasts, benchmarks included, are corrected by split conformal calibration with past errors only." else "", label),
    "\\begin{tabular}{ll*{9}{r}}", "\\toprule",
    paste0(" & & ", paste(sprintf("\\multicolumn{3}{c}{%s}", quant), collapse = " & "), " \\\\"),
    "\\cmidrule(lr){3-5}\\cmidrule(lr){6-8}\\cmidrule(lr){9-11}",
    paste0("$h$ & $\\tau$ & ", paste(rep(c("BGVAR", "SV", "Direct"), 3), collapse = " & "), " \\\\"), "\\midrule")
  for(h in x$horizons){
    for(t in c(0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95, NA)){
      cells <- unlist(lapply(names(quant), function(m) sapply(names(bench), function(b){
        r <- te[te$type == type & te$h == h & te$model == m & te$bench == b &
                (if(is.na(t)) is.na(te$tau) else (!is.na(te$tau) & abs(te$tau - t) < 1e-9)), ]
        sprintf("$%s%s$", f2(r$ratio), star(r$p_dm)) })))
      L <- c(L, paste0(if(identical(t, 0.05)) h else "", " & ", if(is.na(t)) "avg" else formatC(t, format = "f", digits = 2), " & ", paste(cells, collapse = " & "), " \\\\"))
    }
    if(h != tail(x$horizons, 1)) L <- c(L, "\\addlinespace")
  }
  c(L, "\\bottomrule", "\\end{tabular}", "\\end{table}")
}
writeLines(qs_table("cal", "tab:oos", "calibrated"), "tables/oos_qs.tex")
writeLines(qs_table("raw", "tab:oosraw", "raw (uncalibrated)"), "tables/oos_qs_raw.tex")

rej <- function(p) sum(p < 0.05, na.rm = TRUE)
models <- c(quant, bench)
L <- c("\\begin{table}[t]\\centering\\footnotesize\\setlength{\\tabcolsep}{3.5pt}",
  "\\caption{Backtests of calibrated quantile forecasts of output growth in 28 economies: average hit rate and number of economies in which the test rejects at 5\\%. UC: Kupiec unconditional coverage; CC: Christoffersen conditional coverage; DQ: dynamic quantile test of Engle and Manganelli. Four-quarter-ahead forecasts overlap, so their hits are serially correlated under correct specification and only the unconditional test is reported.}\\label{tab:oosbt}",
  "\\begin{tabular}{ll*{6}{r}}", "\\toprule",
  " & & \\multicolumn{4}{c}{$h = 1$} & \\multicolumn{2}{c}{$h = 4$} \\\\", "\\cmidrule(lr){3-6}\\cmidrule(lr){7-8}",
  "$\\tau$ & Model & Hit rate & UC & CC & DQ & Hit rate & UC \\\\", "\\midrule")
for(t in c(0.05, 0.10, 0.95)){
  for(m in names(models)){
    d1 <- bt[bt$type == "cal" & bt$model == m & bt$h == 1 & abs(bt$tau - t) < 1e-9, ]
    d4 <- bt[bt$type == "cal" & bt$model == m & bt$h == 4 & abs(bt$tau - t) < 1e-9, ]
    L <- c(L, paste0(if(m == "qgvar") formatC(t, format = "f", digits = 2) else "", " & ", models[[m]], " & ", f2(mean(d1$hit_rate)), " & ", rej(d1$kupiec_p), " & ",
                     rej(d1$cc_p), " & ", rej(d1$dq_p), " & ", f2(mean(d4$hit_rate)), " & ", rej(d4$kupiec_p), " \\\\"))
  }
  if(t != 0.95) L <- c(L, "\\addlinespace")
}
writeLines(c(L, "\\bottomrule", "\\end{tabular}", "\\end{table}"), "tables/oos_bt.tex")
print(round(wd, 2))
