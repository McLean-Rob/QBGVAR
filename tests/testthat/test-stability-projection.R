# Posterior projection onto the stable region (qbgvar_global(stability = "project")).
skip_on_cran()

data(testdata)
growth <- lapply(testdata, function(x) ts(100 * diff(x), start = c(1995, 2), frequency = 4))
set.seed(11)
m <- suppressWarnings(qbgvar(growth, W.test, tau = c(0.1, 0.5, 0.9), draws = 150, burnin = 150, chains = 1,
                             mean.model = FALSE, verbose = FALSE))
raw <- qbgvar_global(m, draws = 60, eigen = FALSE, verbose = FALSE)
prj <- qbgvar_global(m, draws = 60, stability = "project", verbose = FALSE)
r_med <- as.numeric(raw$global$q0.50$stacked.results$F.eigen)

test_that("explosive median draws are dropped and every retained draw is stable", {
  keep <- prj$global$q0.50$stacked.results$stability$keep
  expect_equal(keep, which(r_med < 1))
  for(n in names(prj$global)){
    st <- prj$global[[n]]$stacked.results
    expect_equal(st$stability$median, "drop")
    expect_equal(st$stability$keep, keep)
    expect_equal(dim(st$A_large)[3], length(keep))
    expect_true(all(st$F.eigen < 1))
    expect_true(all(st$stability$lambda >= 0 & st$stability$lambda <= 1))
    expect_true(all(st$stability$kappa == 1))
  }
  expect_true(all(c("kept", "projected", "median_lambda", "kappa_share", "median_rule") %in% names(prj$global_info)))
})

test_that("draws that need no projection are left unchanged", {
  for(n in names(prj$global)){
    st <- prj$global[[n]]$stacked.results; keep <- st$stability$keep; un <- st$stability$lambda == 1
    expect_equal(st$stability$radius_before, as.numeric(raw$global[[n]]$stacked.results$F.eigen)[keep])
    if(any(un)) expect_equal(st$A_large[, , un], raw$global[[n]]$stacked.results$A_large[, , keep[un]])
  }
})

test_that("the intercept offsets the slope change at the sample mean of the regressors", {
  cN <- names(m$quantile)
  d <- QBGVAR:::.qb_country_design(1, cN, m$xglobal, m$gW, NULL, m$args$lags, m$args$trend)
  xb <- colMeans(cbind(d$X, d$Y))
  q <- QBGVAR:::.qb_thin_q(m$quantile[[1]]$q0.10, 20); t0 <- QBGVAR:::.qb_thin_q(m$quantile[[1]]$q0.50, 20)
  q2 <- QBGVAR:::.qb_shrink_q(q, 1:20, seq(0, 0.95, length.out = 20), t0, xb)
  for(e in names(q$beta)){
    x <- xb[rownames(q$beta[[e]])]; x["cons"] <- 1
    expect_equal(colSums(q$beta[[e]] * x), colSums(q2$beta[[e]] * x))
    expect_false(isTRUE(all.equal(q$beta[[e]], q2$beta[[e]])))
  }
})

test_that("median = 'scale' and the min_keep fallback scale explosive median draws toward zero", {
  skip_if(all(r_med < 1))
  for(p in list(qbgvar_global(m, draws = 60, stability = "project", median = "scale", verbose = FALSE),
                qbgvar_global(m, draws = 60, stability = "project", min_keep = 1, verbose = FALSE))){
    st <- p$global$q0.50$stacked.results
    expect_equal(st$stability$median, "scale")
    expect_equal(length(st$stability$keep), 60)
    expect_equal(st$stability$kappa < 1, r_med >= 1)
    for(n in names(p$global)) expect_true(all(p$global[[n]]$stacked.results$F.eigen < 1))
  }
})

test_that("the bisection returns the largest stable factor up to its resolution", {
  st <- prj$global$q0.10$stacked.results; lam <- st$stability$lambda; keep <- st$stability$keep
  moved <- which(lam < 1)
  skip_if(!length(moved))
  s <- moved[1]; cN <- names(m$quantile)
  des <- lapply(seq_along(cN), function(cc) QBGVAR:::.qb_country_design(cc, cN, m$xglobal, m$gW, NULL, m$args$lags, m$args$trend))
  xbar <- lapply(des, function(d) colMeans(cbind(d$X, d$Y)))
  q <- lapply(m$quantile, function(z) QBGVAR:::.qb_sub_q(QBGVAR:::.qb_thin_q(z[["q0.10"]], 60), keep))
  qm <- lapply(m$quantile, function(z) QBGVAR:::.qb_sub_q(QBGVAR:::.qb_thin_q(z[["q0.50"]], 60), keep))
  up <- Map(function(a, b, xb) QBGVAR:::.qb_shrink_q(a, s, min(1, lam[s] + 2^-8), b, xb), q, qm, xbar)
  stackfun <- function(qs, S) {
    gp <- lapply(seq_along(cN), function(cc) QBGVAR:::.qb_country_store(des[[cc]], qs[[cc]], S, max(m$args$lags), m$gW[[cc]], m$args$trend))
    names(gp) <- cN
    QBGVAR:::.gvar.stacking.wrapper(m$xglobal, max(m$args$lags), gp, S, 1, m$args$trend, FALSE, NULL, FALSE, 1)
  }
  expect_gte(QBGVAR:::.qb_radius_sub(up, s, stackfun), 1)
})

test_that("projection needs the median and checks its arguments", {
  m2 <- m; m2$tau <- c(0.1, 0.9)
  expect_error(qbgvar_global(m2, draws = 20, stability = "project", verbose = FALSE), "median")
  expect_error(qbgvar_global(m, draws = 20, stability = "project", rho_bar = -1, verbose = FALSE), "rho_bar")
  expect_error(qbgvar_global(m, draws = 20, stability = "project", min_keep = 2, verbose = FALSE), "min_keep")
})

test_that("the default trimming is unchanged", {
  tr <- qbgvar_global(m, draws = 60, verbose = FALSE)
  for(n in names(tr$global)){
    r <- raw$global[[n]]$stacked.results$F.eigen
    expect_equal(tr$global[[n]]$stacked.results$F.eigen, r[r < 1.05])
  }
  expect_false("projected" %in% names(tr$global_info))
})
