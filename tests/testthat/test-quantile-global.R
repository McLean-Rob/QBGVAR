# Tests for the global system per quantile, impulse responses, GFEVD and connectedness.

test_that("reduced form matches direct algebra", {
  set.seed(1)
  T <- 50; M <- 3; k <- 4; S <- 2
  Y <- matrix(rnorm(T * M), T, M); X <- cbind(matrix(rnorm(T * (k - 1)), T), 1)
  B <- array(rnorm(k * M * S), c(k, M, S)); L <- array(0, c(M, M, S))
  L[2, 1, ] <- c(0.3, -0.2); L[3, 1:2, ] <- c(0.1, 0.5, 0.4, -0.1)
  rf <- QBGVAR:::qb_reduced_form(Y, X, B, L)
  for(s in 1:S){
    A0 <- diag(M) - L[, , s]
    expect_equal(rf$C[, , s], B[, , s] %*% t(solve(A0)), tolerance = 1e-12)
    E <- Y %*% t(A0) - X %*% B[, , s]
    expect_equal(rf$Sigma[, , s], solve(A0) %*% cov(E) %*% t(solve(A0)), tolerance = 1e-12)
  }
})

fit_small <- function(){
  data(testdata, package = "QBGVAR")
  suppressWarnings(qbgvar(Data = testdata, W = W.test, plag = 1, tau = c(0.25, 0.75), draws = 150, burnin = 100,
                          chains = 2, seed = 5, verbose = FALSE,
                          mean.args = list(draws = 100, burnin = 100, prior = "NG", SV = FALSE, eigen = FALSE)))
}

test_that("the stacked global system reproduces every country model exactly", {
  m <- qbgvar_global(fit_small(), draws = 50, eigen = FALSE, verbose = FALSE)
  expect_equal(m$global_info$stable, c(50, 50))
  g <- m$global$q0.25
  xg <- m$xglobal; Tn <- nrow(xg); bigK <- ncol(xg)
  s <- 7
  Ginv <- g$stacked.results$Ginv_large[, , s]; G <- solve(Ginv)
  A <- g$stacked.results$A_large[, , s]
  H <- G %*% A[, 1:bigK]; a0 <- G %*% A[, bigK + 1]
  global_res <- t(G %*% t(xg[-1, ]) - H %*% t(xg[-Tn, ]) - as.vector(a0))
  # Country by country, the block of the global residual must equal the country reduced-form
  # residual Y - X C at the same draw.
  cN <- names(m$quantile)
  for(cc in seq_along(cN)){
    d <- QBGVAR:::.qb_country_design(cc, cN, xg, m$gW, NULL, m$args$lags, FALSE)
    q <- m$quantile[[cc]]$q0.25
    n <- length(q$sigma[[1]]); pick <- unique(round(seq(1, n, length.out = 50)))[s]
    M <- d$M; eqs <- colnames(d$Y); k <- ncol(d$X)
    B <- array(0, c(k, M, 1)); L <- array(0, c(M, M, 1))
    for(j in seq_len(M)){
      b <- q$beta[[eqs[j]]][, pick]
      B[, j, 1] <- b[colnames(d$X)]
      if(j > 1) L[j, seq_len(j - 1), 1] <- b[eqs[seq_len(j - 1)]]
    }
    C <- QBGVAR:::qb_reduced_form(d$Y, d$X, B, L)$C[, , 1]
    country_res <- d$Y - d$X %*% C
    cols <- match(eqs, colnames(xg))
    expect_equal(unname(global_res[, cols]), unname(country_res), tolerance = 1e-8)
  }
  expect_true(all(is.finite(global_res)))
})

test_that("irf(), gfevd() and connectedness() work on qbgvar objects", {
  m <- fit_small()
  si <- get_shockinfo("girf"); si$shock <- "US.stir"; si$scale <- 1
  ir <- irf(m, n.ahead = 4, shockinfo = si, verbose = FALSE)
  expect_s3_class(ir, "qbgvar.irf")
  expect_setequal(names(ir$models), c("mean", "q0.25", "q0.75"))
  d <- as.data.frame(ir)
  expect_true(all(c("model", "tau", "response", "horizon", "shock", "stat", "value") %in% names(d)))
  expect_equal(sort(unique(d$horizon)), 0:4)
  g <- gfevd(m, n.ahead = 4, verbose = FALSE, tau = 0.25)
  expect_setequal(names(g$fevd), c("mean", "q0.25"))
  expect_equal(unname(rowSums(g$fevd$q0.25[, , 4])), rep(1, ncol(m$xglobal)), tolerance = 1e-10)
  for(by in c("variable", "country")){
    cn <- connectedness(g, by = by)
    tab <- cn$tables$q0.25; n <- ncol(tab) - 1
    expect_equal(unname(rowSums(tab[seq_len(n), seq_len(n)])), rep(100, n), tolerance = 1e-8)
    expect_equal(sum(tab["NET", seq_len(n)]), 0, tolerance = 1e-8)
    expect_equal(attr(tab, "total"), mean(tab[seq_len(n), "FROM"]))
  }
  expect_error(connectedness(g, horizon = 99), "horizon")
})

test_that("C++ GFEVD equals BGVAR's gfevd(running = TRUE)", {
  data(testdata, package = "QBGVAR")
  set.seed(3)
  m <- bgvar(Data = testdata, W = W.test, plag = 2, draws = 40, burnin = 40, prior = "NG", SV = TRUE,
             eigen = FALSE, verbose = FALSE)
  ref <- gfevd(m, n.ahead = 6, running = TRUE, verbose = FALSE)$FEVD
  sr <- m$stacked.results
  new <- QBGVAR:::gfevd_running(sr$A_large, sr$S_large, sr$Ginv_large, 2L, 6L, 2L)
  expect_equal(new$fevd, unname(ref), tolerance = 1e-10, ignore_attr = TRUE)
  expect_equal(new$draws_used, 40)
})

test_that("lean C++ GIRF matches irf.bgvar", {
  data(testdata, package = "QBGVAR")
  set.seed(4)
  m <- bgvar(Data = testdata, W = W.test, plag = 2, draws = 30, burnin = 30, prior = "NG", SV = FALSE,
             eigen = FALSE, verbose = FALSE)
  si <- get_shockinfo("girf", nr_rows = 2); si$shock <- c("US.stir", "EA.y"); si$scale <- c(1, -0.5)
  ref <- irf(m, n.ahead = 6, shockinfo = si, quantiles = c(.16, .5, .84), verbose = FALSE)$posterior
  q <- structure(list(mean = m, tau = numeric(0), global = list(), xglobal = m$xglobal), class = "qbgvar")
  new <- irf(q, n.ahead = 6, shockinfo = si, quantiles = c(.16, .5, .84), verbose = FALSE, tau = numeric(0))
  expect_equal(unname(new$models$mean$posterior), unname(ref), tolerance = 1e-8)
})
