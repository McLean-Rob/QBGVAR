# Tests for dynamic connectedness (SV route and rolling windows), net pairwise spillovers and plots.

fit_dyn <- function(){
  data(testdata, package = "QBGVAR")
  suppressWarnings(qbgvar(Data = testdata, W = W.test, plag = 1, tau = c(0.1, 0.9), draws = 150, burnin = 100,
                          chains = 2, seed = 5, verbose = FALSE,
                          mean.args = list(draws = 100, burnin = 100, prior = "NG", SV = TRUE, eigen = FALSE)))
}
fit <- fit_dyn()

test_that("time-varying GFEVD equals the static C++ GFEVD when the covariance is constant", {
  sr <- fit$mean$stacked.results
  K <- dim(sr$A_large)[1]; S <- 20
  A <- sr$A_large[, , 1:S]; G <- sr$Ginv_large[, , 1:S]
  S0 <- sr$S_large[, , 1]
  St <- array(S0, c(K, K, 3))
  tv <- QBGVAR:::gfevd_tv(A, G, St, 1L, 6L, 2L)
  st <- QBGVAR:::gfevd_running(A, array(S0, c(K, K, S)), G, 1L, 6L, 1L)
  for(t in 1:3) expect_equal(tv$fevd[, , t], st$fevd[, , 6], tolerance = 1e-12)
  expect_equal(as.numeric(tv$draws_used), rep(S, 3))
})

test_that("SV route gives one table per period with Diebold-Yilmaz identities", {
  d <- connectedness_dynamic(fit, method = "sv", horizon = 6, draws = 50)
  s <- d$summary
  expect_equal(length(unique(s$date)), dim(fit$mean$cc.results$sig[[1]])[1])
  expect_equal(unique(s$model), "mean")
  for(dt in unique(s$date)[c(1, 10)]){
    sd <- s[s$date == dt, ]
    expect_equal(sum(sd$NET), 0, tolerance = 1e-10)
    expect_equal(mean(sd$FROM), sd$total[1], tolerance = 1e-10)
    pw <- d$pairwise$mean[, , dt]
    expect_equal(unname(rowSums(pw)), rep(100, nrow(pw)), tolerance = 1e-10)
  }
  # volatility moves connectedness over time
  expect_gt(stats::sd(unique(s$total)), 0)
  data(testdata, package = "QBGVAR")
  nosv <- fit; nosv$mean$args$SV <- FALSE
  expect_error(connectedness_dynamic(nosv, method = "sv"), "SV = TRUE")
})

test_that("rolling windows: country aggregation, net pairwise identities and reproducibility", {
  d1 <- connectedness_dynamic(fit, method = "rolling", horizon = 4, by = "country", window = 60, step = 8,
                              draws = 60, burnin = 50, verbose = FALSE, cores = 1)
  d2 <- connectedness_dynamic(fit, method = "rolling", horizon = 4, by = "country", window = 60, step = 8,
                              draws = 60, burnin = 50, verbose = FALSE, cores = 2)
  expect_equal(d1$summary, d2$summary)
  s <- d1$summary
  expect_setequal(unique(s$model), c("mean", "q0.10", "q0.90"))
  expect_equal(sort(unique(s$unit)), c("EA", "UK", "US"))
  ends <- seq(60, nrow(fit$xglobal), by = 8)
  expect_equal(length(unique(s$date[s$model == "q0.10"])), length(ends))
  for(m in c("q0.10", "mean")){
    dt <- utils::tail(unique(s$date[s$model == m]), 1)
    np <- net_pairwise(d1, m, dt)
    expect_equal(np, -t(np), ignore_attr = TRUE)
    sd <- s[s$model == m & s$date == dt, ]
    expect_equal(unname(rowSums(np)[sd$unit]), sd$NET, tolerance = 1e-10)
  }
  expect_error(connectedness_dynamic(fit, method = "rolling", window = 10), "too short")
})

test_that("static tables, plots and printing", {
  g <- gfevd(qbgvar_global(fit, draws = 30, eigen = FALSE, verbose = FALSE), n.ahead = 4, verbose = FALSE)
  cn <- connectedness(g, by = "country")
  np <- net_pairwise(cn$tables$q0.10)
  sm <- cn$summary[cn$summary$model == "q0.10", ]
  expect_equal(unname(rowSums(np)[sm$unit]), sm$NET, tolerance = 1e-10)
  d <- connectedness_dynamic(fit, method = "sv", horizon = 4, draws = 30, by = "country")
  expect_output(print(d), "Dynamic connectedness")
  skip_if_not_installed("ggplot2")
  expect_s3_class(plot(d), "ggplot")
  expect_s3_class(plot(d, "net", units = "US"), "ggplot")
})
