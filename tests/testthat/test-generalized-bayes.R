# Generalized Bayes quantile regression (inference = "gb")

test_that("the calibrated learning rate scales as 1 / scale of y", {
  set.seed(11)
  n <- 300; X <- cbind(1, rnorm(n), rnorm(n)); y <- drop(X %*% c(1, 0.5, -0.3)) + rt(n, 5)
  big <- rep(1e8, 3)
  e1 <- QBGVAR:::gbqr_eta(y, X, 0.25, rep(0, 3), big, -1L)$eta
  e2 <- QBGVAR:::gbqr_eta(10 * y, X, 0.25, rep(0, 3), big, -1L)$eta
  expect_equal(e2, e1 / 10, tolerance = 1e-3)
})

test_that("with i.i.d. errors the learning rate is close to f(0) / (tau (1 - tau))", {
  set.seed(12)
  n <- 4000; X <- cbind(1, rnorm(n)); y <- drop(X %*% c(0, 1)) + rnorm(n)
  for(tau in c(0.25, 0.5)){
    eta <- QBGVAR:::gbqr_eta(y, X, tau, c(0, 0), c(1e8, 1e8), 0L)$eta
    target <- stats::dnorm(stats::qnorm(tau)) / (tau * (1 - tau))
    expect_equal(eta, target, tolerance = 0.15)
  }
})

test_that("a fixed scale in the Gibbs sampler stays fixed", {
  set.seed(13)
  n <- 100; X <- cbind(1, rnorm(n)); y <- drop(X %*% c(1, 1)) + rnorm(n)
  f <- QBGVAR:::bqr_sampler(y, X, 0.5, 200L, 100L, 1L, 0L, c(0, 0), c(10, 10), c(0L, 1L), 3, 2, NULL, 0.4)
  expect_true(all(f$sigma == 0.4))
  expect_true(all(is.finite(f$beta)))
})

test_that("generalized Bayes bands cover the slope under dependent heavy-tailed errors", {
  skip_on_cran()
  set.seed(14)
  R <- 60; hit <- logical(R)
  for(r in seq_len(R)){
    x <- as.numeric(stats::arima.sim(list(ar = 0.6), 120))
    e <- as.numeric(stats::arima.sim(list(ar = 0.5), 120, rand.gen = function(n, ...) stats::rt(n, 4)))
    y <- 1 + 0.5 * x + e; X <- cbind(1, x)
    eta <- QBGVAR:::gbqr_eta(y, X, 0.5, c(0, 0), c(100, 10), -1L)$eta
    f <- QBGVAR:::bqr_sampler(y, X, 0.5, 1000L, 500L, 1L, 0L, c(0, 0), c(100, 10), c(0L, 1L), 3, 2, NULL, 1 / eta)
    b <- stats::quantile(f$beta[2, ], c(0.05, 0.95))
    hit[r] <- b[1] < 0.5 && b[2] > 0.5
  }
  expect_gt(mean(hit), 0.8)   # nominal 0.90; the ALD bands cover about 0.75 in this design
})

test_that("qbgvar(inference = 'gb') estimates, stores eta and is reproducible", {
  data(testdata, package = "QBGVAR", envir = environment())
  fit <- function() suppressWarnings(qbgvar(Data = testdata, W = W.test, plag = 1, tau = c(0.25, 0.75), draws = 150,
                                            burnin = 100, chains = 2, mean.model = FALSE, inference = "gb",
                                            verbose = FALSE, seed = 3))
  a <- fit(); b <- fit()
  expect_identical(a$args$inference, "gb")
  expect_identical(a$args$prior, "normal")
  eta <- a$quantile[[1]][[1]]$eta
  expect_length(eta, length(a$quantile[[1]][[1]]$beta))
  expect_true(all(is.finite(eta) & eta > 0))
  expect_true(all(is.finite(a$diagnostics$rhat)))
  expect_identical(a$quantile[[2]][[2]]$beta, b$quantile[[2]][[2]]$beta)
  expect_error(qbgvar(Data = testdata, W = W.test, prior = "HS", inference = "gb", verbose = FALSE), "Gaussian prior")
  g <- qbgvar_global(a, eigen = FALSE, verbose = FALSE)
  expect_s3_class(g, "qbgvar")
})
