# Statistical significance of the Monte Carlo comparisons in Section 9. Each replication gives one error
# per estimator, so comparisons are paired across replications: t-test of the mean log ratio of absolute
# errors (or of RMSEs) and a sign test. Coverage rates get exact binomial intervals.
# Run from paper/arxiv: Rscript audit/audit_mc.R
res <- "mc/results"; dir.create("audit/results", showWarnings = FALSE)
paired <- function(a, b){            # a, b: per-replication losses of estimator 1 and 2
  ok <- is.finite(a) & is.finite(b) & a > 0 & b > 0; a <- a[ok]; b <- b[ok]
  lr <- log(a / b); tt <- t.test(lr)
  c(n = length(a), ratio = mean(a) / mean(b), geo_ratio = exp(mean(lr)), t = unname(tt$statistic), p_t = tt$p.value,
    share_1_better = mean(a < b), p_sign = binom.test(sum(a < b), length(a))$p.value)
}
out <- list()

## MC1: coverage, exact binomial 95% intervals and test against 0.90
d <- readRDS(file.path(res, "mc_coverage.rds")); x <- d[d$coef == "x", ]
cov <- aggregate(cover ~ method + tau + design + n + rho, x, function(v) c(k = sum(v), n = length(v)))
cov <- do.call(data.frame, cov)
cov$rate <- cov$cover.k / cov$cover.n
ci <- t(mapply(function(k, n) binom.test(k, n, p = 0.9)$conf.int, cov$cover.k, cov$cover.n))
cov$lo <- ci[, 1]; cov$hi <- ci[, 2]
cov$p_vs_90 <- mapply(function(k, n) binom.test(k, n, p = 0.9)$p.value, cov$cover.k, cov$cover.n)
out$mc1 <- cov
# ALD versus GB-HAC-log: paired comparison of coverage indicators (McNemar)
pr <- merge(x[x$method == "ALD", c("seed", "tau", "design", "n", "rho", "cover")],
            x[x$method == "GB-HAC-log", c("seed", "tau", "design", "n", "rho", "cover")], by = c("seed", "tau", "design", "n", "rho"))
mc <- do.call(rbind, lapply(split(pr, list(pr$tau, pr$design, pr$n, pr$rho), drop = TRUE), function(g){
  b <- sum(g$cover.x == 1 & g$cover.y == 0); c <- sum(g$cover.x == 0 & g$cover.y == 1)
  data.frame(tau = g$tau[1], design = g$design[1], n = g$n[1], rho = g$rho[1], ald = mean(g$cover.x), gb = mean(g$cover.y),
             p_mcnemar = if(b + c > 0) binom.test(b, b + c)$p.value else 1) }))
out$mc1_mcnemar <- mc

## Predictive quantiles (Tables 4, 5, 6 and the threshold variants): QGVAR against each benchmark,
## per design, quantile level, horizon, and variable scope (all variables / growth)
pred <- list()
for(f in c("gar", "threshold", "linear", "threshold_vol", "threshold_T500")){
  p <- readRDS(file.path(res, sprintf("mc_%s.rds", f)))$pred; p$design <- f; p$bgvar_sv <- NA; pred[[f]] <- p[, c("seed", "h", "p", "response", "truth", "qsimulate", "bgvar", "bgvar_sv", "design")] }
for(f in c("gauss", "t3", "skew", "ls", "sv")){
  p <- readRDS(file.path(res, sprintf("mc_robust_%s.rds", f)))$pred; p$design <- f; pred[[f]] <- p[, c("seed", "h", "p", "response", "truth", "qsimulate", "bgvar", "bgvar_sv", "design")] }
pred <- do.call(rbind, pred)
gvar <- c(gar = "AA.y2", gauss = "AA.y2", t3 = "AA.y2", skew = "AA.y2", ls = "AA.y2", sv = "AA.y2")
rows <- list()
for(dsn in unique(pred$design)) for(scope in c("all", "growth")) for(h in c(1, 4, 8)) for(pp in c(0.05, 0.5, 0.95, NA)){
  if(scope == "growth" && !dsn %in% names(gvar)) next
  g <- pred[pred$design == dsn & pred$h == h & (if(is.na(pp)) TRUE else abs(pred$p - pp) < 1e-9) &
              (if(scope == "growth") pred$response == gvar[[dsn]] else TRUE), ]
  if(!nrow(g)) next
  a <- tapply(abs(g$qsimulate - g$truth), g$seed, mean)
  for(b in c("bgvar", "bgvar_sv")){
    if(all(is.na(g[[b]]))) next
    e <- tapply(abs(g[[b]] - g$truth), g$seed, mean)
    rows[[length(rows) + 1]] <- data.frame(design = dsn, scope = scope, h = h, p = if(is.na(pp)) "avg" else as.character(pp),
                                           bench = b, t(paired(a, e[names(a)])))
  }
}
out$pred <- do.call(rbind, rows)

## Responses: RMSE per replication (horizons 1-12), fixed-quantile and distributional against mean GIRF
rr <- list()
for(f in c("threshold", "linear", "threshold_vol", "threshold_T500")){
  x <- readRDS(file.path(res, sprintf("mc_%s.rds", f)))$resp
  tr <- x[x$method == "truth", c("seed", "response", "horizon", "value")]; names(tr)[4] <- "truth"
  e <- merge(x[x$method != "truth" & x$horizon >= 1, ], tr)
  r <- aggregate(cbind(se = (value - truth)^2) ~ method + response + seed, e, function(v) sqrt(mean(v)))
  for(v in unique(r$response)) for(mth in c("q0.10", "q0.50", "q0.90", "qsimulate")){
    a <- r[r$method == mth & r$response == v, ]; b <- r[r$method == "mean" & r$response == v, ]
    a <- a[match(b$seed, a$seed), ]
    rr[[length(rr) + 1]] <- data.frame(design = f, response = v, method = mth, t(paired(a$se, b$se)))
  }
}
out$resp <- do.call(rbind, rr)

## Distributional responses in the downside-risk design: QGVAR against the mean GIRF, per quantile
x <- readRDS(file.path(res, "mc_gar.rds"))$dr
tr <- x[x$method == "truth", c("seed", "alpha", "response", "horizon", "value")]; names(tr)[5] <- "truth"
e <- merge(x[x$method != "truth" & x$horizon <= 8, ], tr)
r <- aggregate(cbind(se = (value - truth)^2) ~ method + alpha + response + seed, e, function(v) sqrt(mean(v)))
dd <- list()
for(v in unique(r$response)) for(a in c(0.05, 0.5, 0.95)){
  q <- r[r$method == "qsimulate" & r$alpha == a & r$response == v, ]; m <- r[r$method == "mean" & r$alpha == a & r$response == v, ]
  q <- q[match(m$seed, q$seed), ]
  dd[[length(dd) + 1]] <- data.frame(response = v, alpha = a, t(paired(q$se, m$se)))
}
out$dr <- do.call(rbind, dd)
saveRDS(out, "audit/results/audit_mc.rds")
for(nm in names(out)) write.csv(out[[nm]], sprintf("audit/results/audit_mc_%s.csv", nm), row.names = FALSE)
print(out$mc1[out$mc1$method %in% c("ALD", "GB-HAC-log"), ], digits = 3)
print(out$dr, digits = 3)
print(out$resp[out$resp$response %in% c("AA.y1", "AA.y2"), ], digits = 3)
print(out$pred[out$pred$scope == "growth" & out$pred$p != "0.5", ], digits = 3)
