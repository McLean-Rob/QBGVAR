## Validation (5): uncertainty of the descriptive claims of Section 4.5.
set.seed(571)
dd <- readRDS("../results/densities.rds"); fc <- dd$fc; ft <- dd$dens$fit
mbb <- function(n, L = 8) { k <- ceiling(n / L); s <- sample(seq_len(n - L + 1), k, replace = TRUE)
  as.vector(sapply(s, function(i) i:(i + L - 1)))[seq_len(n)] }
stat <- function(q, sh, md) c(sd05_50 = sd(q[, "0.05"]) / sd(q[, "0.5"]), sd95_50 = sd(q[, "0.95"]) / sd(q[, "0.5"]),
  sd05_95 = sd(q[, "0.05"]) / sd(q[, "0.95"]), cor05 = cor(q[, "0.05"], q[, "0.5"]), cor95 = cor(q[, "0.95"], q[, "0.5"]),
  cor_shape = cor(sh, md))
dens <- do.call(rbind, lapply(c("US.y", "DE.y", "JP.y", "GB.y"), function(v) {
  q <- fc$quantiles[v, "4", , ]; s <- ft[ft$variable == v & ft$horizon == 4, ]
  est <- stat(q, s$shape, s$median)
  B <- replicate(2000, { i <- mbb(nrow(q)); stat(q[i, ], s$shape[i], s$median[i]) })
  data.frame(variable = v, stat = names(est), estimate = est, lo = apply(B, 1, quantile, .05),
             hi = apply(B, 1, quantile, .95), row.names = NULL)
}))
## in-sample coverage of the central 90% band: exact binomial interval (origins overlap at h = 4)
cov <- do.call(rbind, lapply(fc$variables, function(v) do.call(rbind, lapply(c("1", "4"), function(h) {
  q <- fc$quantiles[v, h, , ]; r <- fc$realized[v, h, ]; ok <- is.finite(r)
  x <- sum(r[ok] >= q[ok, "0.05"] & r[ok] <= q[ok, "0.95"]); n <- sum(ok); b <- binom.test(x, n, 0.9)
  data.frame(variable = v, horizon = h, coverage = x / n, lo = b$conf.int[1], hi = b$conf.int[2], p = b$p.value)
}))))
## tail-treatment table: Wilson intervals for the shares below 10% and above 90%
tl <- readRDS("../results/tails.rds")
tails <- do.call(rbind, lapply(split(tl, list(tl$tails, tl$draws, tl$horizon), drop = TRUE), function(z) {
  n <- 40 * nrow(z)                                         # 40 origins per variable
  w <- function(p) { x <- round(p * n); b <- prop.test(x, n, 0.10, correct = FALSE); c(b$conf.int, b$p.value) }
  lo <- w(mean(z$below10)); hi <- w(mean(z$above90))
  data.frame(tails = z$tails[1], draws = z$draws[1], horizon = z$horizon[1], n = n,
             below10 = mean(z$below10), below_lo = lo[1], below_hi = lo[2], below_p = lo[3],
             above90 = mean(z$above90), above_lo = hi[1], above_hi = hi[2], above_p = hi[3])
}))
saveRDS(list(density = dens, coverage = cov, tails = tails), "../results/validation_densities.rds")
print(dens, digits = 3); print(cov, digits = 3); print(tails, digits = 3)
