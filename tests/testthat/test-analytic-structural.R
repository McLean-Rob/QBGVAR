# Closed-form checks of the C++ generalized impulse responses and GFEVD on hand-made systems,
# independent of BGVAR (the comparisons with BGVAR are in test-quantile-global.R).

ma_coefs <- function(A, K, p, H){
  Phi <- vector("list", H); Phi[[1]] <- diag(K)
  for(h in seq_len(H - 1) + 1){
    acc <- matrix(0, K, K)
    for(l in seq_len(min(p, h - 1))) acc <- acc + A[, (l - 1) * K + seq_len(K)] %*% Phi[[h - l]]
    Phi[[h]] <- acc
  }
  Phi
}

make_system <- function(K = 3, p = 2, seed = 1, G = NULL){
  set.seed(seed)
  A <- cbind(matrix(runif(K * K * p, -0.25, 0.25), K, K * p), runif(K))   # [A_1 ... A_p | const]
  Ginv <- if(is.null(G)) solve(diag(K) - matrix(c(0, 0.3, -0.2, 0, 0, 0.4, 0, 0, 0), K, K)) else G
  L <- matrix(rnorm(K * K), K); S <- crossprod(L) / K + diag(K)
  list(A = A, S = S, Ginv = Ginv, K = K, p = p)
}

test_that("GIRF equals the closed form Phi_h G^{-1} S e_j / (G^{-1} S)_jj times the scale", {
  sy <- make_system()
  H <- 9; j <- 2; scale <- -10
  cube <- function(x) array(x, c(dim(x), 1))
  out <- QBGVAR:::girf_draws(cube(sy$A), cube(sy$S), cube(sy$Ginv), sy$p, H, j - 1L, scale, 1L)[[1]][, , 1]
  Phi <- ma_coefs(sy$A, sy$K, sy$p, H)
  imp <- sy$Ginv %*% sy$S[, j]
  expected <- sapply(seq_len(H), function(h) Phi[[h]] %*% imp / imp[j] * scale)
  expect_equal(out, expected, tolerance = 1e-12)
  expect_equal(out[j, 1], scale, tolerance = 1e-12)                  # unit (scaled) impact on the shocked variable
})

test_that("without contemporaneous links the GIRF is the Pesaran-Shin response Phi_h Sigma e_j / sigma_jj", {
  sy <- make_system(G = diag(3), seed = 2)
  H <- 6; cube <- function(x) array(x, c(dim(x), 1))
  for(j in 1:3){
    out <- QBGVAR:::girf_draws(cube(sy$A), cube(sy$S), cube(sy$Ginv), sy$p, H, j - 1L, 1, 1L)[[1]][, , 1]
    Phi <- ma_coefs(sy$A, 3, sy$p, H)
    expect_equal(out, sapply(Phi, function(P) P %*% sy$S[, j] / sy$S[j, j]), tolerance = 1e-12)
  }
})

test_that("GFEVD equals the closed form and has the textbook limiting cases", {
  sy <- make_system(seed = 3)
  H <- 8; cube <- function(x) array(x, c(dim(x), 1))
  got <- QBGVAR:::gfevd_running(cube(sy$A), cube(sy$S), cube(sy$Ginv), sy$p, H, 1L)$fevd
  Phi <- ma_coefs(sy$A, sy$K, sy$p, H)
  invGS <- sy$Ginv %*% sy$S
  sq <- lapply(Phi, function(P) sweep(P %*% invGS, 2, sqrt(diag(invGS)), "/")^2)
  for(h in seq_len(H)){
    num <- Reduce(`+`, sq[seq_len(h)])
    expect_equal(got[, , h], num / rowSums(num), tolerance = 1e-12)
  }
  expect_equal(apply(got, c(1, 3), sum), matrix(1, sy$K, H), tolerance = 1e-12)
  # no dynamics, no contemporaneous links and orthogonal shocks: each variable explains itself only
  A0 <- sy$A; A0[] <- 0
  diagS <- diag(c(1, 2, 3))
  got0 <- QBGVAR:::gfevd_running(cube(A0), cube(diagS), cube(diag(3)), sy$p, 4L, 1L)$fevd
  for(h in 1:4) expect_equal(got0[, , h], diag(3), tolerance = 1e-12)
})

test_that("GIRF and GFEVD average correctly over posterior draws", {
  s1 <- make_system(seed = 4); s2 <- make_system(seed = 5)
  A <- array(c(s1$A, s2$A), c(dim(s1$A), 2)); S <- array(c(s1$S, s2$S), c(3, 3, 2))
  G <- array(c(s1$Ginv, s2$Ginv), c(3, 3, 2))
  one <- function(k) QBGVAR:::gfevd_running(A[, , k, drop = FALSE], S[, , k, drop = FALSE], G[, , k, drop = FALSE], 2L, 5L, 1L)$fevd
  both <- QBGVAR:::gfevd_running(A, S, G, 2L, 5L, 2L)
  expect_equal(both$draws_used, 2)
  expect_equal(both$fevd, (one(1) + one(2)) / 2, tolerance = 1e-12)
  ir <- QBGVAR:::girf_draws(A, S, G, 2L, 5L, 0L, 1, 2L)[[1]]
  expect_equal(dim(ir), c(3, 5, 2))
  expect_equal(ir[, , 2], QBGVAR:::girf_draws(A[, , 2, drop = FALSE], S[, , 2, drop = FALSE], G[, , 2, drop = FALSE],
                                              2L, 5L, 0L, 1, 1L)[[1]][, , 1], tolerance = 1e-12)
})
