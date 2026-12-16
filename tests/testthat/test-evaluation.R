# Tests for out-of-sample forecasts, quantile backtests, score comparisons and conformal calibration.

test_that("Kupiec and Christoffersen statistics match their formulas", {
  set.seed(2)
  y <- rnorm(200); q <- rep(qnorm(0.1), 200); tau <- 0.1
  bt <- quantile_backtest(y, q, tau)
  hit <- y <= q; x <- sum(hit); n <- 200; p <- x / n
  lr <- -2 * (x * log(tau) + (n - x) * log(1 - tau) - x * log(p) - (n - x) * log(1 - p))
  expect_equal(bt$kupiec, lr, tolerance = 1e-10)
  expect_equal(bt$hit_rate, p)
  # clustered hits are detected by the independence test
  yc <- rep(c(rep(-5, 5), rep(5, 45)), 4)
  bc <- quantile_backtest(yc, rep(0, 200), 0.1)
  expect_equal(bc$hit_rate, 0.1)
  expect_gt(bc$kupiec_p, 0.99)
  expect_lt(bc$ind_p, 1e-6)
  expect_lt(bc$dq_p, 1e-6)
  expect_error(quantile_backtest(1:5, 1:5, 0.5), "Too few")
})

test_that("Gaglianone test accepts true quantiles and rejects a wrong slope", {
  skip_if_not_installed("quantreg")
  set.seed(4)
  n <- 400; s <- exp(rnorm(n, 0, 0.5)); y <- rnorm(n, 0, s)
  qt <- qnorm(0.1, 0, s)
  expect_gt(quantile_backtest(y, qt, 0.1)$gaglianone_p, 0.01)
  expect_lt(quantile_backtest(y, 0.3 * qt, 0.1)$gaglianone_p, 0.01)
})

test_that("quantile score comparison", {
  set.seed(5)
  n <- 300; s <- exp(rnorm(n, 0, 0.5)); y <- rnorm(n, 0, s)
  good <- qnorm(0.05, 0, s); bad <- rep(qnorm(0.05, 0, mean(s)), n)
  expect_equal(qs_compare(y, good, good, 0.05)$ratio, 1)
  cmp <- qs_compare(y, good, bad, 0.05, h = 2)
  expect_lt(cmp$ratio, 1); expect_lt(cmp$dm, 0); expect_lt(cmp$p.value, 0.05)
})

test_that("conformal calibration restores coverage without looking ahead", {
  set.seed(6)
  n <- 400; y <- rnorm(n); q <- rep(qnorm(0.05) + 0.8, n)    # biased: covers about 25%
  for(m in c("split", "aci")){
    qc <- conformal_quantiles(y, q, 0.05, method = m)
    expect_lt(abs(mean(y[101:n] <= qc[101:n]) - 0.05), 0.03)
  }
  y2 <- c(rnorm(200), rnorm(200, -1.5)); q2 <- rep(qnorm(0.05), n)
  qa <- conformal_quantiles(y2, q2, 0.05, method = "aci", gamma = 0.02)
  expect_lt(abs(mean(y2[251:n] <= qa[251:n]) - 0.05), 0.04)
  # no look-ahead: changing future outcomes does not change earlier calibrated forecasts
  y3 <- y; y3[301:n] <- y3[301:n] + 10
  for(m in c("split", "aci")){
    for(h in c(1, 3)){
      a <- conformal_quantiles(y, q, 0.05, method = m, h = h); b <- conformal_quantiles(y3, q, 0.05, method = m, h = h)
      expect_equal(a[1:(300 + h)], b[1:(300 + h)])
    }
  }
  # the window restricts the calibration sample
  qw <- conformal_quantiles(y2, q2, 0.05, method = "split", window = 50)
  expect_lt(abs(mean(y2[301:n] <= qw[301:n]) - 0.05), 0.05)
})

test_that("recursive out-of-sample forecasts do not use future data and are reproducible", {
  data(testdata, package = "QBGVAR")
  fit <- suppressWarnings(qbgvar(Data = testdata, W = W.test, plag = 1, tau = c(0.1, 0.5, 0.9), draws = 100, burnin = 100,
                                 chains = 2, seed = 5, verbose = FALSE, mean.model = FALSE))
  a <- qbgvar_oos(fit, "US.y", horizons = 1:2, start = 60, end = 62, draws = 60, burnin = 50, paths = 5,
                  verbose = FALSE, cores = 1)
  b <- qbgvar_oos(fit, "US.y", horizons = 1:2, start = 60, end = 62, draws = 60, burnin = 50, paths = 5,
                  verbose = FALSE, cores = 2)
  expect_identical(a$quantiles, b$quantiles)
  expect_equal(dim(a$quantiles), c(1, 2, 3, 3))
  expect_equal(a$realized["US.y", "1", 1], unname(fit$xglobal[61, "US.y"]))
  f2 <- fit; f2$xglobal[61:nrow(f2$xglobal), ] <- f2$xglobal[61:nrow(f2$xglobal), ] + 1
  c2 <- qbgvar_oos(f2, "US.y", horizons = 1:2, start = 60, end = 60, draws = 60, burnin = 50, paths = 5, verbose = FALSE)
  expect_equal(c2$quantiles[, , 1, ], a$quantiles[, , 1, ])
  r <- qbgvar_oos(fit, "US.y", horizons = 1, start = 50, end = 75, refit.every = 13, draws = 60, burnin = 50,
                  paths = 5, verbose = FALSE, cores = 2)
  ev <- evaluate_oos(r, tau = c(0.1, 0.9))
  expect_equal(nrow(ev), 2 * 3)
  expect_true(all(ev$n == 26))
  expect_true(all(ev$calibration %in% c("none", "split", "aci")))
})
