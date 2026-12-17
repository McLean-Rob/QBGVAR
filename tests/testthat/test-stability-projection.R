# Posterior projection onto the stable region (qbgvar_global(stability = "project")).
skip_on_cran()

data(testdata)
growth <- lapply(testdata, function(x) ts(100 * diff(x), start = c(1995, 2), frequency = 4))
set.seed(11)
m <- suppressWarnings(qbgvar(growth, W.test, tau = c(0.1, 0.5, 0.9), draws = 150, burnin = 150, chains = 1,
                             mean.model = FALSE, verbose = FALSE))
raw <- qbgvar_global(m, draws = 60, eigen = FALSE, verbose = FALSE)
prj <- qbgvar_global(m, draws = 60, stability = "project", verbose = FALSE)

test_that("every projected draw is stable and no draw is discarded", {
  for(n in names(prj$global)){
    st <- prj$global[[n]]$stacked.results
    expect_equal(dim(st$A_large)[3], 60)
    expect_true(all(st$F.eigen < 1))
    expect_true(all(st$stability$lambda >= 0 & st$stability$lambda <= 1))
    expect_true(all(st$stability$kappa >= 0 & st$stability$kappa <= 1))
  }
  expect_true(all(c("projected", "median_lambda", "kappa_share") %in% names(prj$global_info)))
})

test_that("draws that need no projection are left unchanged", {
  for(n in names(prj$global)){
    st <- prj$global[[n]]$stacked.results; un <- st$stability$lambda == 1 & st$stability$kappa == 1
    expect_equal(st$stability$radius_before, raw$global[[n]]$stacked.results$F.eigen)
    if(any(un)) expect_equal(st$A_large[, , un], raw$global[[n]]$stacked.results$A_large[, , un])
    expect_true(all(st$stability$radius_before[un] < 1))
  }
})

test_that("the bisection returns the largest stable factor up to its resolution", {
  st <- prj$global$q0.90$stacked.results; lam <- st$stability$lambda
  moved <- which(lam < 1 & st$stability$kappa == 1)
  skip_if(!length(moved))
  # one bisection step above the chosen factor must be explosive
  s <- moved[1]; q <- lapply(m$quantile, function(z) QBGVAR:::.qb_thin_q(z[["q0.90"]], 60))
  qm <- lapply(m$quantile, function(z) QBGVAR:::.qb_thin_q(z[["q0.50"]], 60))
  up <- Map(function(a, b) QBGVAR:::.qb_shrink_q(a, s, min(1, lam[s] + 2^-8), b), q, qm)
  stackfun <- function(qs, S) {
    cN <- names(m$quantile)
    d <- lapply(seq_along(cN), function(cc) QBGVAR:::.qb_country_design(cc, cN, m$xglobal, m$gW, NULL, m$args$lags, m$args$trend))
    gp <- lapply(seq_along(cN), function(cc) QBGVAR:::.qb_country_store(d[[cc]], qs[[cc]], S, max(m$args$lags), m$gW[[cc]], m$args$trend))
    names(gp) <- cN
    QBGVAR:::.gvar.stacking.wrapper(m$xglobal, max(m$args$lags), gp, S, 1, m$args$trend, FALSE, NULL, FALSE, 1)
  }
  expect_gte(QBGVAR:::.qb_radius_sub(up, s, stackfun), 1)
})

test_that("projection needs the median and checks its arguments", {
  m2 <- m; m2$tau <- c(0.1, 0.9)
  expect_error(qbgvar_global(m2, draws = 20, stability = "project", verbose = FALSE), "median")
  expect_error(qbgvar_global(m, draws = 20, stability = "project", rho_bar = -1, verbose = FALSE), "rho_bar")
})

test_that("the default trimming is unchanged", {
  tr <- qbgvar_global(m, draws = 60, verbose = FALSE)
  for(n in names(tr$global)){
    r <- raw$global[[n]]$stacked.results$F.eigen
    expect_equal(tr$global[[n]]$stacked.results$F.eigen, r[r < 1.05])
  }
  expect_false("projected" %in% names(tr$global_info))
})
