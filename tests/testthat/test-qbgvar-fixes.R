# Regression tests for bugs fixed in QBGVAR relative to BGVAR 2.7.0.

test_that("gfevd(running = FALSE) runs and orders its bands low16 <= median <= high84", {
  data(testdata, package = "QBGVAR")
  set.seed(1)
  m <- bgvar(Data = testdata, W = W.test, plag = 1, draws = 60, burnin = 60,
             prior = "NG", SV = FALSE, eigen = FALSE, verbose = FALSE)
  g <- gfevd(m, n.ahead = 4, running = FALSE, verbose = FALSE)
  expect_equal(dimnames(g$FEVD)[[4]], c("low16", "median", "high84"))
  expect_true(all(g$FEVD[, , , "low16"] <= g$FEVD[, , , "median"] + 1e-12))
  expect_true(all(g$FEVD[, , , "median"] <= g$FEVD[, , , "high84"] + 1e-12))
  expect_false(isTRUE(all.equal(g$FEVD[, , , "low16"], g$FEVD[, , , "high84"])))
})

test_that("parallel spectral radius matches the single-thread result", {
  data(testdata, package = "QBGVAR")
  set.seed(2)
  m1 <- bgvar(Data = testdata, W = W.test, plag = 2, draws = 40, burnin = 40, prior = "HS",
              SV = FALSE, eigen = 100, verbose = FALSE)
  set.seed(2)
  m2 <- bgvar(Data = testdata, W = W.test, plag = 2, draws = 40, burnin = 40, prior = "HS",
              SV = FALSE, eigen = 100, verbose = FALSE, expert = list(cores = 2, applyfun = lapply))
  expect_equal(m1$stacked.results$F.eigen, m2$stacked.results$F.eigen, tolerance = 1e-12)
})
