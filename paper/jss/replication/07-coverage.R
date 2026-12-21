## Validation (3): frequentist coverage of the credible bands of the fixed-quantile GIRF.
## DGP: a 3-country GVAR(1) with 2 variables per country, recursive within countries, contemporaneous
## foreign loadings, and i.i.d. errors that are Gaussian or Student-t(5). Every conditional quantile is
## then linear with common slopes (location shift), so the true fixed-quantile GIRF equals the true GIRF
## G^{-1} S e_j-normalized response of the generating system at every quantile level.
library("QBGVAR"); library("parallel")
cores <- as.integer(Sys.getenv("QB_CORES", "3")); R <- as.integer(Sys.getenv("QB_REPS", "100"))
cn <- c("AA", "BB", "CC"); vn <- c("y", "r"); K <- 6; Tn <- 200; H <- 8
W <- matrix(c(0, .6, .4, .5, 0, .5, .3, .7, 0), 3, 3, byrow = TRUE, dimnames = list(cn, cn))
gn <- paste(rep(cn, each = 2), vn, sep = ".")
## country structural parameters
A0 <- matrix(c(1, 0, -0.4, 1), 2, 2, byrow = TRUE)          # r_t responds to y_t contemporaneously
Phi <- matrix(c(0.5, -0.1, 0.1, 0.6), 2, 2, byrow = TRUE)
L0 <- diag(c(0.3, 0.2)); L1 <- diag(c(0.1, 0.1)); D <- diag(c(1, 0.5))
## global system: G y_t = H y_{t-1} + u_t, u_i = A0^{-1} e_i
Wi <- function(i) { M <- matrix(0, 4, K); M[1:2, (2 * i - 1):(2 * i)] <- diag(2)
  for (j in 1:3) M[3:4, (2 * j - 1):(2 * j)] <- W[i, j] * diag(2); M }
A0i <- solve(A0)
G <- do.call(rbind, lapply(1:3, function(i) cbind(diag(2), -A0i %*% L0) %*% Wi(i)))
Hm <- do.call(rbind, lapply(1:3, function(i) cbind(A0i %*% Phi, A0i %*% L1) %*% Wi(i)))
S <- as.matrix(Matrix::bdiag(replicate(3, A0i %*% D %*% t(A0i), simplify = FALSE)))
Ginv <- solve(G); A <- cbind(Ginv %*% Hm, 0)
stopifnot(max(Mod(eigen(Ginv %*% Hm)$values)) < 0.95)
shock <- which(gn == "AA.y"); cube <- function(x) array(x, c(dim(x), 1))
truth <- QBGVAR:::girf_draws(cube(A), cube(S), cube(Ginv), 1L, H + 1L, shock - 1L, 1, 1L)[[1]][, , 1]
dimnames(truth) <- list(gn, 0:H)
simulate <- function(dist, seed) {
  set.seed(seed); burn <- 100; y <- matrix(0, Tn + burn, K)
  Dh <- sqrt(diag(D))
  for (t in 2:(Tn + burn)) {
    e <- if (dist == "gauss") rnorm(K) else rt(K, 5) / sqrt(5 / 3)
    u <- as.vector(sapply(1:3, function(i) A0i %*% (Dh * e[(2 * i - 1):(2 * i)])))
    y[t, ] <- Ginv %*% (Hm %*% y[t - 1, ] + u)
  }
  y <- y[-seq_len(burn), ]
  setNames(lapply(1:3, function(i) { z <- y[, (2 * i - 1):(2 * i)]; colnames(z) <- vn
    ts(z, start = c(1970, 1), frequency = 4) }), cn)
}
one <- function(job) {
  d <- simulate(job$dist, job$rep)
  m <- suppressWarnings(qbgvar(d, W, plag = 1, tau = c(0.10, 0.50, 0.90), draws = "auto", burnin = 1000,
                               chains = 2, mean.model = FALSE, inference = job$inference, seed = job$rep,
                               cores = 1, verbose = FALSE))
  m <- qbgvar_global(m, draws = 1000, eigen = 1.05, verbose = FALSE)
  si <- get_shockinfo("girf"); si$shock <- "AA.y"
  ir <- irf(m, n.ahead = H, shockinfo = si, quantiles = c(.05, .16, .50, .84, .95), mean = FALSE, verbose = FALSE)$data
  ir <- reshape(ir[, c("model", "response", "horizon", "stat", "value")], idvar = c("model", "response", "horizon"),
                timevar = "stat", direction = "wide")
  ir$truth <- truth[cbind(match(ir$response, gn), ir$horizon + 1)]
  ir$in68 <- ir$truth >= ir$value.Q16 & ir$truth <= ir$value.Q84
  ir$in90 <- ir$truth >= ir$value.Q5 & ir$truth <= ir$value.Q95
  ir$err <- ir$value.Q50 - ir$truth
  cbind(dist = job$dist, inference = job$inference, rep = job$rep,
        ir[!(ir$response == "AA.y" & ir$horizon == 0), c("model", "response", "horizon", "truth", "in68", "in90", "err")])
}
jobs <- expand.grid(rep = seq_len(R), dist = c("gauss", "t5"), inference = c("ald", "gb"), stringsAsFactors = FALSE)
res <- mclapply(split(jobs, seq_len(nrow(jobs))), function(j) tryCatch(one(j), error = function(e) NULL),
                mc.cores = cores, mc.preschedule = FALSE)
cov <- do.call(rbind, res)
saveRDS(list(coverage = cov, truth = truth, failed = sum(sapply(res, is.null))), "../results/validation_coverage.rds")
cat("failed replications:", sum(sapply(res, is.null)), "of", nrow(jobs), "\n")
print(aggregate(cbind(in68, in90, abs(err)) ~ dist + inference + model, cov, mean))
