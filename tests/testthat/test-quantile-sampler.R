# Tests for the Bayesian quantile regression sampler and qbgvar().

sim_location_scale <- function(n, seed){
  set.seed(seed)
  x1 <- rnorm(n); x2 <- runif(n, 0, 2)
  y  <- 1 + 0.5 * x1 + (1 + 0.5 * x2) * rnorm(n)
  list(y = y, X = cbind(cons = 1, x1 = x1, x2 = x2))
}
true_beta <- function(tau) c(1 + qnorm(tau), 0.5, 0.5 * qnorm(tau))

test_that("sampler recovers known conditional quantiles (location-scale model)", {
  d <- sim_location_scale(2000, 11)
  for(tau in c(0.1, 0.5, 0.9)){
    set.seed(3)
    f <- QBGVAR:::bqr_sampler(d$y, d$X, tau, 3000L, 1000L, 1L, 0L, rep(0, 3), rep(100, 3), c(0L, 0L, 0L))
    est <- apply(f$beta, 1, median)
    expect_equal(est, true_beta(tau), tolerance = 0.15, ignore_attr = TRUE)
  }
})

test_that("posterior median agrees with quantreg::rq under a flat prior", {
  skip_if_not_installed("quantreg")
  d <- sim_location_scale(1000, 12)
  for(tau in c(0.25, 0.75)){
    set.seed(4)
    f <- QBGVAR:::bqr_sampler(d$y, d$X, tau, 3000L, 1000L, 1L, 0L, rep(0, 3), rep(1e4, 3), c(0L, 0L, 0L))
    rq_coef <- stats::coef(quantreg::rq(d$y ~ d$X[, -1], tau = tau))
    expect_equal(apply(f$beta, 1, median), rq_coef, tolerance = 0.05, ignore_attr = TRUE)
  }
})

test_that("Horseshoe shrinks irrelevant regressors towards zero", {
  set.seed(5)
  n <- 300; X <- cbind(cons = 1, matrix(rnorm(n * 10), n, 10))
  y <- 1 + 2 * X[, 2] + rnorm(n)
  set.seed(6)
  f <- QBGVAR:::bqr_sampler(y, X, 0.5, 2000L, 1000L, 1L, 1L, rep(0, 11), rep(10, 11), c(0L, rep(1L, 10)))
  est <- apply(f$beta, 1, median)
  expect_equal(est[2], 2, tolerance = 0.1)
  expect_lt(max(abs(est[3:11])), 0.15)
})

test_that("continuing a chain from its state equals one long chain", {
  d <- sim_location_scale(200, 13)
  set.seed(7)
  long <- QBGVAR:::bqr_sampler(d$y, d$X, 0.3, 200L, 50L, 1L, 1L, rep(0, 3), rep(10, 3), c(0L, 1L, 1L))
  set.seed(7)
  a <- QBGVAR:::bqr_sampler(d$y, d$X, 0.3, 100L, 50L, 1L, 1L, rep(0, 3), rep(10, 3), c(0L, 1L, 1L))
  b <- QBGVAR:::bqr_sampler(d$y, d$X, 0.3, 100L, 0L, 1L, 1L, rep(0, 3), rep(10, 3), c(0L, 1L, 1L), 3, 2, a$state)
  expect_equal(cbind(a$beta, b$beta), long$beta, tolerance = 1e-12)
})

test_that("sampler validates its inputs", {
  d <- sim_location_scale(50, 14)
  expect_error(QBGVAR:::bqr_sampler(d$y, d$X, 1, 10L, 0L, 1L, 0L, rep(0, 3), rep(1, 3), c(0L, 0L, 0L)), "tau")
  expect_error(QBGVAR:::bqr_sampler(d$y, d$X, 0.5, 10L, 0L, 1L, 0L, rep(0, 2), rep(1, 3), c(0L, 0L, 0L)), "one entry")
})

test_that("qbgvar() runs end to end, is reproducible and independent of the number of cores", {
  data(testdata, package = "QBGVAR")
  run <- function(cores) suppressWarnings(qbgvar(Data = testdata, W = W.test, plag = 1, tau = c(0.25, 0.75),
                                                  draws = 100, burnin = 50, chains = 2, cores = cores,
                                                  mean.model = FALSE, seed = 99, verbose = FALSE))
  m1 <- run(1)
  expect_s3_class(m1, "qbgvar")
  expect_named(m1$quantile, names(m1$gW))
  expect_equal(names(m1$quantile[[1]]), c("q0.25", "q0.75"))
  b <- m1$quantile[[1]][[1]]$beta[[1]]
  expect_equal(ncol(b), 200)
  expect_true(all(is.finite(b)))
  expect_equal(nrow(m1$diagnostics), 2 * ncol(m1$xglobal))
  cf <- coef(m1)
  expect_true(all(c("country", "tau", "equation", "regressor", "value") %in% names(cf)))
  skip_on_os("windows")
  m2 <- run(2)
  expect_equal(m1$quantile, m2$quantile)
})

test_that("qbgvar() checks its arguments", {
  data(testdata, package = "QBGVAR")
  expect_error(qbgvar(Data = testdata, W = W.test, tau = c(0, 0.5), verbose = FALSE), "tau")
  expect_error(qbgvar(Data = testdata, W = W.test, draws = "auto", chains = 1, verbose = FALSE), "chains")
  expect_error(qbgvar(Data = testdata, W = W.test, control = list(foo = 1), verbose = FALSE), "control")
})

test_that("R-hat and bulk ESS agree with the posterior package", {
  skip_if_not_installed("posterior")
  set.seed(8); n <- 1000; m <- 4
  ar <- matrix(0, n, m); for(c in 1:m){ x <- 0; for(i in 1:n){ x <- 0.8 * x + rnorm(1); ar[i, c] <- x } }
  shifted <- matrix(rnorm(n * m), n, m); shifted[, 1] <- shifted[, 1] + 0.5
  for(x in list(ar, shifted)){
    d <- QBGVAR:::diag_rhat_ess(array(x, c(n, m, 1)))
    expect_equal(d$rhat[1], posterior::rhat(x), tolerance = 1e-6)
    expect_equal(d$ess[1], posterior::ess_bulk(x), tolerance = 0.01)
  }
})
