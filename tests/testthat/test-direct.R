# Direct quantile projections: shapes, alignment, no look-ahead and rearrangement.
skip_on_cran()

data(testdata)
growth <- lapply(testdata, function(x) ts(100 * diff(x), start = c(1995, 2), frequency = 4))
model <- qbgvar(growth, W.test, tau = c(0.25, 0.5, 0.75), draws = 50, burnin = 50, chains = 1,
                mean.model = FALSE, verbose = FALSE)
Traw <- nrow(model$xglobal)

test_that("qbgvar_direct returns a qbgvar.oos object with aligned realized values", {
  dp <- qbgvar_direct(model, variables = c("US.y", "EA.y"), horizons = c(1, 4), start = 50, end = Traw - 4,
                      refit.every = 5, draws = 60, burnin = 60, verbose = FALSE)
  expect_s3_class(dp, "qbgvar.oos")
  expect_equal(dim(dp$quantiles), c(2, 2, Traw - 53, 3))
  expect_equal(unname(dp$realized["US.y", "4", ]), unname(model$xglobal[50:(Traw - 4) + 4, "US.y"]))
  expect_equal(unname(dp$realized["EA.y", "1", ]), unname(model$xglobal[50:(Traw - 4) + 1, "EA.y"]))
  expect_true(all(is.finite(dp$quantiles)))
  # rearranged: quantiles are non-decreasing in tau at every origin
  expect_true(all(apply(dp$quantiles, 1:3, function(q) all(diff(q) >= 0))))
  ev <- evaluate_oos(dp, tau = dp$tau, calibration = "none")
  expect_equal(nrow(ev), 2 * 2 * 3)
})

test_that("forecasts use only data available at the refit origin and the origin itself", {
  a <- qbgvar_direct(model, "US.y", horizons = 2, start = 55, end = 59, refit.every = 5,
                     draws = 60, burnin = 60, seed = 3, verbose = FALSE)
  m2 <- model
  m2$xglobal[60:Traw, ] <- m2$xglobal[60:Traw, ] + 100
  b <- qbgvar_direct(m2, "US.y", horizons = 2, start = 55, end = 59, refit.every = 5,
                     draws = 60, burnin = 60, seed = 3, verbose = FALSE)
  expect_equal(a$quantiles, b$quantiles)
})

test_that("the forecast from the last observation has no realized value", {
  d <- qbgvar_direct(model, "US.y", horizons = 2, start = Traw, end = Traw, draws = 40, burnin = 40,
                     verbose = FALSE)
  expect_true(all(is.finite(d$quantiles)))
  expect_true(is.na(d$realized[1, 1, 1]))
})

test_that("qbgvar_direct checks its arguments", {
  expect_error(qbgvar_direct(model, "XX.y", verbose = FALSE), "variable names")
  expect_error(qbgvar_direct(model, "US.y", horizons = 0, verbose = FALSE), "horizons")
  expect_error(qbgvar_direct(model, "US.y", start = 5, verbose = FALSE), "start")
})
