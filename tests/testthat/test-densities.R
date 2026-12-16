# Tests for predictive distributions from every origin, skewed t fits, risk measures and PIT tests.

test_that("skewed t functions: Student t special case, normalization and inversion", {
  x <- c(-3, -0.7, 0, 0.4, 2.5)
  expect_equal(as.numeric(QBGVAR:::pskewt_cpp(x, 0, 1, 0, 5)), pt(x, 5), tolerance = 1e-5)
  expect_equal(as.numeric(QBGVAR:::dskewt_cpp(x, 1, 2, 0, 7)), dt((x - 1) / 2, 7) / 2, tolerance = 1e-12)
  expect_equal(integrate(function(z) as.numeric(QBGVAR:::dskewt_cpp(z, 0.3, 1.5, 2, 4)), -Inf, Inf)$value, 1, tolerance = 1e-6)
  p <- c(0.01, 0.2, 0.5, 0.93)
  q <- as.numeric(QBGVAR:::qskewt_cpp(p, -1, 0.7, -3, 6))
  expect_equal(as.numeric(QBGVAR:::pskewt_cpp(q, -1, 0.7, -3, 6)), p, tolerance = 1e-4)
  # negative shape puts more mass in the left tail
  q0 <- as.numeric(QBGVAR:::qskewt_cpp(c(0.05, 0.5, 0.95), 0, 1, -3, 6))
  expect_gt(q0[2] - q0[1], q0[3] - q0[2])
})

test_that("density_fit recovers a skewed t from its quantiles and orders the risk measures", {
  probs <- seq(0.01, 0.99, by = 0.01)
  truth <- rbind(c(1, 0.5, -2, 5), c(0.5, 0.8, 1, 12), c(-0.2, 0.3, 0, 3))
  qa <- array(NA_real_, c(1, 1, 3, length(probs)), dimnames = list("v", "1", c("a", "b", "c"), probs))
  for(o in 1:3) qa[1, 1, o, ] <- QBGVAR:::qskewt_cpp(probs, truth[o, 1], truth[o, 2], truth[o, 3], truth[o, 4])
  fc <- structure(list(quantiles = qa, realized = array(c(0.2, NA, 0), c(1, 1, 3)), probs = probs, horizons = 1,
                       origins = 1:3, origin_dates = c("a", "b", "c"), target_dates = list(`1` = c("b", "c", NA)),
                       variables = "v", data = matrix(rnorm(50), dimnames = list(NULL, "v")), gaussian = NULL),
                  class = "qbgvar.forecast")
  d <- density_fit(fc)$fit
  for(o in 1:3){
    qf <- QBGVAR:::qskewt_cpp(c(0.05, 0.25, 0.75, 0.95), d$location[o], d$scale[o], d$shape[o], d$df[o])
    qt <- QBGVAR:::qskewt_cpp(c(0.05, 0.25, 0.75, 0.95), truth[o, 1], truth[o, 2], truth[o, 3], truth[o, 4])
    expect_lt(max(abs(qf - qt)) / (qt[4] - qt[1]), 5e-3)
  }
  expect_true(all(d$ES <= d$GaR & d$GaR <= d$median & d$median <= d$LR))
  expect_equal(d$pit[1], as.numeric(QBGVAR:::pskewt_cpp(0.2, d$location[1], d$scale[1], d$shape[1], d$df[1])))
  expect_true(is.na(d$pit[2]))
  # expected shortfall of a skewed t against direct numerical integration of the true quantile function
  es <- integrate(function(u) as.numeric(QBGVAR:::qskewt_cpp(u, 1, 0.5, -2, 5)), 1e-6, 0.05)$value / 0.05
  expect_equal(d$ES[1], es, tolerance = 0.02)
})

test_that("qforecast reproduces the global system when coefficients do not vary across quantiles", {
  data(testdata, package = "QBGVAR")
  fit <- suppressWarnings(qbgvar(Data = testdata, W = W.test, plag = 1, tau = c(0.25, 0.75), draws = 150, burnin = 100,
                                 chains = 2, seed = 5, verbose = FALSE,
                                 mean.args = list(draws = 100, burnin = 100, prior = "NG", SV = FALSE, eigen = FALSE)))
  flat <- fit
  for(cc in names(flat$quantile)) flat$quantile[[cc]]$q0.75 <- flat$quantile[[cc]]$q0.25
  fc <- qforecast(flat, "US.y", horizons = 1:2, origins = c(40, 60), draws = 1, paths = 5, verbose = FALSE)
  g <- qbgvar_global(flat, draws = 10, eigen = FALSE, verbose = FALSE, tau = 0.25)$global$q0.25$stacked.results
  K <- ncol(flat$xglobal); A <- g$A_large[, , 1]
  for(o in 1:2){
    y1 <- A[, 1:K] %*% flat$xglobal[c(40, 60)[o], ] + A[, K + 1]
    y2 <- A[, 1:K] %*% y1 + A[, K + 1]
    expect_equal(unname(fc$quantiles["US.y", "1", o, c("0.05", "0.95")]), rep(unname(y1["US.y", 1]), 2), tolerance = 1e-9)
    expect_equal(unname(fc$quantiles["US.y", "2", o, "0.5"]), unname(y2["US.y", 1]), tolerance = 1e-9)
  }
  expect_equal(fc$realized["US.y", "1", 1], unname(flat$xglobal[41, "US.y"]))
  a <- qforecast(fit, c("US.y", "EA.y"), horizons = c(1, 3), origins = 50:55, draws = 10, paths = 20, cores = 1, verbose = FALSE)
  b <- qforecast(fit, c("US.y", "EA.y"), horizons = c(1, 3), origins = 50:55, draws = 10, paths = 20, cores = 2, verbose = FALSE)
  expect_identical(a$quantiles, b$quantiles)
  # Gaussian benchmark: one-step mean is the posterior average of the reduced-form forecast
  sr <- fit$mean$stacked.results; S <- dim(sr$A_large)[3]
  pick <- unique(round(seq(1, S, length.out = min(10, S))))
  m1 <- mean(vapply(pick, function(s) (sr$A_large[, 1:K, s] %*% fit$xglobal[50, ] + sr$A_large[, K + 1, s])["US.y", 1], 0))
  expect_equal(a$gaussian$mean["US.y", "1", 1], m1, tolerance = 1e-10)
  expect_true(all(a$gaussian$sd["US.y", "3", ] > a$gaussian$sd["US.y", "1", ]))
})

test_that("PIT tests: size under uniformity and power against misspecification", {
  set.seed(3)
  u <- runif(200)
  t1 <- pit_test(u)
  expect_false(any(t1$reject05))
  expect_true(all(pit_test(u^3)$reject05))
  t4 <- pit_test(u, horizon = 4, boot = 199)
  expect_true(all(t4$p.value > 0.05))
  expect_true(all(pit_test(u^3, horizon = 4, boot = 199)$p.value < 0.05))
  expect_error(pit_test(runif(5)), "Too few")
})

test_that("density plots", {
  skip_if_not_installed("ggplot2")
  probs <- seq(0.01, 0.99, by = 0.01)
  qa <- array(NA_real_, c(1, 1, 4, length(probs)), dimnames = list("v", "1", c("a", "b", "c", "d"), probs))
  for(o in 1:4) qa[1, 1, o, ] <- QBGVAR:::qskewt_cpp(probs, o / 10, 0.5, -1, 6)
  fc <- structure(list(quantiles = qa, realized = array(0, c(1, 1, 4)), probs = probs, horizons = 1, origins = 1:4,
                       origin_dates = c("2001", "2002", "2003", "2004"), target_dates = list(`1` = c("2002", "2003", "2004", NA)),
                       variables = "v", data = matrix(rnorm(50), dimnames = list(NULL, "v")), gaussian = NULL),
                  class = "qbgvar.forecast")
  d <- density_fit(fc)
  expect_s3_class(plot_density_date(d, "2002"), "ggplot")
  pdf(NULL); r <- plot_density3d(d); grDevices::dev.off()
  expect_false(r$relative)
  expect_equal(dim(r$density), c(4, 160))
  expect_equal(dim(r$pmat), c(4, 4))
  # the first origin is drawn at the back: further from the viewer than the last one (painter's order)
  far <- c(mean(r$grid), -r$time[1], 0, 1) %*% r$pmat
  near <- c(mean(r$grid), -r$time[4], 0, 1) %*% r$pmat
  expect_gt(far[4], near[4])
  expect_error(plot_density3d(structure(list(fit = d$fit[1, ]), class = "qbgvar.density")), "two origins")
})
