# Tests for the distributional simulation (qsimulate), distributional responses and the QQ surface.

fit_sim <- function(){
  data(testdata, package = "QBGVAR")
  suppressWarnings(qbgvar(Data = testdata, W = W.test, plag = 1, tau = c(0.25, 0.75), draws = 150, burnin = 100,
                          chains = 2, seed = 5, verbose = FALSE,
                          mean.args = list(draws = 100, burnin = 100, prior = "NG", SV = FALSE, eigen = FALSE)))
}
fit <- fit_sim()
vn <- colnames(fit$xglobal)
# Same coefficients at every grid level: the simulation becomes deterministic and must reproduce the
# stacked global system of qbgvar_global().
flat <- fit
for(cc in names(flat$quantile)) flat$quantile[[cc]]$q0.75 <- flat$quantile[[cc]]$q0.25

test_that("with equal coefficients across quantiles the simulation equals the global system", {
  s <- qsimulate(flat, shock = vn[1], theta = 2, type = "impulse", draws = 30, paths = 3, n.ahead = 2)
  expect_equal(dim(s$sims), c(length(vn), 3, 2, 90))
  expect_lt(max(abs(s$sims[, , , 1:3] - as.vector(s$sims[, , , 1]))), 1e-12)   # paths identical
  g <- qbgvar_global(flat, draws = 30, eigen = FALSE, verbose = FALSE, tau = 0.25)$global$q0.25$stacked.results
  K <- length(vn); y <- fit$xglobal[nrow(fit$xglobal), ]
  for(d in c(1, 17)){
    A <- g$A_large[, , d]; Ginv <- g$Ginv_large[, , d]
    p1 <- A[, 1:K] %*% y + A[, K + 1]
    p2 <- A[, 1:K] %*% p1 + A[, K + 1]
    sim <- s$sims[, , 1, (d - 1) * 3 + 1]
    expect_equal(as.numeric(sim[, 1]), as.numeric(p1), tolerance = 1e-10)
    expect_equal(as.numeric(sim[, 2]), as.numeric(p2), tolerance = 1e-10)
    # Impulse to the structural equation of the first EA variable: Ginv A0^{-1} e_1 times the size.
    blk <- QBGVAR:::.qb_sim_block(QBGVAR:::.qb_country_design(1, names(flat$quantile), flat$xglobal, flat$gW, NULL,
                                                              flat$args$lags, FALSE),
                                  flat$quantile[[1]]["q0.25"], flat$gW[[1]], vn, 30)
    e <- numeric(K); e[1:6] <- solve(diag(6) - blk$L[, , d])[, 1]
    eff <- s$sims[, 1, 2, (d - 1) * 3 + 1] - s$sims[, 1, 1, (d - 1) * 3 + 1]
    expect_equal(as.numeric(eff), as.numeric(2 * Ginv %*% e), tolerance = 1e-10)
  }
})

test_that("simulation is reproducible and does not depend on the number of threads", {
  a <- qsimulate(fit, shock = "US.y", theta = c(0.3, 0.7), draws = 20, paths = 5, n.ahead = 3, cores = 1, seed = 9)
  b <- qsimulate(fit, shock = "US.y", theta = c(0.3, 0.7), draws = 20, paths = 5, n.ahead = 3, cores = 2, seed = 9)
  expect_identical(a$sims, b$sims)
  c2 <- qsimulate(fit, shock = "US.y", theta = c(0.3, 0.7), draws = 20, paths = 5, n.ahead = 3, seed = 10)
  expect_false(identical(a$sims, c2$sims))
  expect_true(all(is.finite(a$sims)))
})

test_that("a quantile scenario only changes the shocked periods through the shocked equation", {
  s <- qsimulate(fit, shock = "US.y", theta = c(0.3, 0.7), responses = c("US.y", "EA.y"), draws = 20, paths = 10,
                 n.ahead = 2)
  # A higher quantile level of the US output equation raises US output on impact on average (path by path
  # it may not, because of quantile crossing and contemporaneous feedback through the star variables).
  expect_gt(mean(s$sims["US.y", 1, 3, ]), mean(s$sims["US.y", 1, 2, ]))
  expect_equal(dimnames(s$sims)$scenario, c("baseline", "theta=0.3", "theta=0.7"))
  expect_warning(qsimulate(fit, shock = "US.y", theta = 0.05, draws = 5, paths = 2, n.ahead = 1), "extrapolated")
  expect_warning(qsimulate(fit, shock = "US.y", theta = 0.05, draws = 5, paths = 2, n.ahead = 1, tails = "clamp"), "clamped")
})

test_that("distributional_response and qq_surface return consistent tables", {
  s <- qsimulate(fit, shock = "US.y", theta = 0.75, responses = "EA.y", draws = 20, paths = 10, n.ahead = 2)
  d <- distributional_response(s, probs = c(0.1, 0.5, 0.9))
  expect_equal(nrow(d), 3 * 4)
  expect_equal(d$effect, d$scenario_value - d$baseline)
  b <- s$sims["EA.y", "1", "baseline", ]
  expect_equal(d$baseline[d$horizon == 1 & d$prob %in% 0.5], unname(stats::quantile(b, 0.5)))
  q <- qq_surface(fit, shock = "US.y", response = "EA.y", theta = c(0.25, 0.75), tau = c(0.1, 0.9),
                  horizon = c(0, 2), draws = 10, paths = 10)
  expect_equal(dim(q$surface), c(2, 2, 2))
  expect_false(anyNA(q$surface))
  expect_error(qsimulate(fit, shock = "XX.y", theta = 0.5), "shock")
  expect_error(qsimulate(fit, shock = "US.y", theta = 1.2), "\\(0, 1\\)")
})

test_that("exponential tails widen the simulated distribution beyond the grid and match the formula", {
  cl <- qsimulate(fit, shock = "US.y", theta = 0.5, responses = "US.y", draws = 20, paths = 50, n.ahead = 0,
                  tails = "clamp")
  ex <- qsimulate(fit, shock = "US.y", theta = 0.5, responses = "US.y", draws = 20, paths = 50, n.ahead = 0)
  r <- function(s) diff(stats::quantile(s$sims["US.y", 1, 1, ], c(0.02, 0.98)))
  expect_gt(r(ex), r(cl))
  # Exponential tails coincide with linear interpolation inside the grid: a model whose two grid levels
  # are 0.25 and 0.75 gives the same scenario effect with both settings when every u is inside the grid.
  f3 <- fit; f3$tau <- c(1e-9, 1 - 1e-9)   # pretend the grid covers (0, 1): nothing is outside it
  names_old <- QBGVAR:::.qb_tau_names(c(0.25, 0.75)); names_new <- QBGVAR:::.qb_tau_names(f3$tau)
  for(cc in names(f3$quantile)) names(f3$quantile[[cc]]) <- names_new[match(names(f3$quantile[[cc]]), names_old)]
  e1 <- qsimulate(f3, shock = "US.y", theta = 0.3, draws = 5, paths = 5, n.ahead = 1)
  e2 <- qsimulate(f3, shock = "US.y", theta = 0.3, draws = 5, paths = 5, n.ahead = 1, tails = "clamp")
  expect_equal(e1$sims, e2$sims)
})
