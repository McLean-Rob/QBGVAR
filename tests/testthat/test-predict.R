test_that("forecast quantiles summarize the stored posterior draws", {
  set.seed(651)
  fit <- predict(postprocess_model(), n.ahead = 3,
                 quantiles = c(0.16, 0.5, 0.84), save.store = TRUE, verbose = FALSE)
  expect_s3_class(fit, "bgvar.pred")
  expect_equal(dim(fit$fcast), c(4L, 3L, 3L))
  expect_true(all(is.finite(fit$fcast)))
  expect_true(all(fit$fcast[, , 1] <= fit$fcast[, , 2]))
  expect_true(all(fit$fcast[, , 2] <= fit$fcast[, , 3]))
  for (i in 1:3) {
    expect_equal(unname(fit$fcast[, , i]),
                 unname(apply(fit$pred_store, c(2, 3), quantile,
                              probs = c(0.16, 0.5, 0.84)[i])))
  }
  set.seed(651)
  compact <- predict(postprocess_model(), n.ahead = 3,
                     quantiles = c(0.16, 0.5, 0.84), verbose = FALSE)
  expect_equal(compact$fcast, fit$fcast)
  expect_null(compact$pred_store)
})

test_that("hard conditional forecasts honor the supplied path", {
  model <- postprocess_model()
  path <- matrix(NA_real_, 3, 4, dimnames = list(NULL, colnames(model$xglobal)))
  path[, "AA.y"] <- c(0.2, 0.4, 0.6)
  set.seed(61)
  fit <- predict(model, n.ahead = 3, constr = path,
                 quantiles = c(0.16, 0.5, 0.84), verbose = FALSE)
  expect_equal(unname(fit$fcast["AA.y", , ]),
               matrix(path[, "AA.y"], 3, 3), tolerance = 1e-8)
  expect_true(all(is.finite(fit$fcast)))
})

test_that("forecasting validates quantiles and conditional matrix dimensions", {
  model <- postprocess_model()
  expect_error(predict(model, quantiles = "median", verbose = FALSE), "numeric vector")
  expect_error(predict(model, n.ahead = 3, constr = matrix(NA, 2, 4), verbose = FALSE),
               "dimensions of 'constr'")
  expect_error(predict(model, n.ahead = 3, constr = matrix(NA, 3, 4),
                       constr_sd = matrix(0, 2, 4), verbose = FALSE),
               "dimensions of 'constr_sd'")
})

test_that("the first forecast step starts from the last observation", {
  skip_on_cran()
  data(testdata)
  d <- lapply(testdata, function(x) ts(100 * diff(x), start = c(1995, 2), frequency = 4))
  set.seed(1)
  m <- bgvar(Data = d, W = W.test, plag = 1, draws = 300, burnin = 300, prior = "NG", SV = FALSE,
             eigen = FALSE, verbose = FALSE)
  Tn <- nrow(m$xglobal); K <- ncol(m$xglobal)
  # move the last observation far away: only a recursion that starts from y_T reacts to it, and with
  # common random numbers the step-1 predictive mean must shift by A_1 (y_T' - y_T)
  m2 <- m; m2$xglobal[Tn, ] <- m$xglobal[Tn, ] + 10 * apply(m$xglobal, 2, sd)
  set.seed(2); p0 <- predict(m, n.ahead = 1, save.store = TRUE, verbose = FALSE)
  set.seed(2); p1 <- predict(m2, n.ahead = 1, save.store = TRUE, verbose = FALSE)
  A1 <- apply(m$stacked.results$A_large[, seq_len(K), , drop = FALSE], c(1, 2), mean)
  expected <- as.vector(A1 %*% (m2$xglobal[Tn, ] - m$xglobal[Tn, ]))
  shift <- colMeans(p1$pred_store[, , 1]) - colMeans(p0$pred_store[, , 1])
  expect_lt(max(abs(shift - expected)), 0.1 * max(abs(expected)))
})
