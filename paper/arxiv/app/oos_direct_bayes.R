# Direct Bayesian quantile GVAR projections (QGVAR-D, eq. (direct)) on the windows and origins of oos_gar.R,
# with a chosen run length; replaces ref$qgvar_d. Same design as part (2) of oos_h4.R.
# Run from paper/arxiv:  Rscript app/oos_direct_bayes.R cores in.rds out.rds draws
suppressPackageStartupMessages(library(QBGVAR))
args  <- commandArgs(TRUE)
cores <- as.integer(args[1]); ref <- readRDS(args[2]); out <- args[3]; draws <- as.integer(args[4])
hor <- ref$horizons; probs <- ref$tau
data(pesaranData)
growth <- lapply(pesaranData, function(x){
  x <- zoo::coredata(x); d1 <- function(v) diff(x[, v])
  d <- cbind(y = 400 * d1("y"), Dp = 400 * x[-1, "Dp"],
             r = if("r" %in% colnames(x)) 400 * d1("r") else NULL,
             lr = if("lr" %in% colnames(x)) 400 * d1("lr") else NULL,
             eq = if("eq" %in% colnames(x)) 100 * d1("eq") else NULL)
  ts(d, start = c(1979, 3), frequency = 4)
})
cN <- names(growth)
base <- qbgvar(growth, W.8016, plag = 1, tau = probs, draws = 20, burnin = 20, chains = 1, mean.model = FALSE,
               cores = cores, seed = 1, verbose = FALSE)
X <- base$xglobal; dates <- seq(1979.5, by = 0.25, length.out = nrow(X))
origins <- match(as.numeric(ref$origins), dates); refits <- origins[seq(1, length(origins), by = 4)]
qd <- array(NA_real_, dim(ref$qgvar), dimnames = dimnames(ref$qgvar)); t0 <- Sys.time()
tasks <- expand.grid(cc = seq_along(cN), j = seq_along(hor), k = seq_along(probs))
for(r in seq_along(refits)){
  nxt <- if(r < length(refits)) refits[r + 1] else Inf
  os <- origins[origins >= refits[r] & origins < nxt]
  res <- parallel::mclapply(seq_len(nrow(tasks)), function(i){
    cc <- tasks$cc[i]; h <- hor[tasks$j[i]]; k <- tasks$k[i]
    d <- QBGVAR:::.qb_country_design(cc, cN, X[seq_len(refits[r]), , drop = FALSE], base$gW, NULL, c(1, 1), FALSE)
    Z <- cbind(d$Y, d$X[, grepl("\\*$", colnames(d$X)), drop = FALSE])
    colnames(Z) <- paste0(sub("\\*$", "s", colnames(Z)), ".lag1")
    n <- nrow(Z); est <- seq_len(n - h)
    des <- list(Y = d$Y[est + h, 1, drop = FALSE], X = cbind(Z[est, , drop = FALSE], cons = 1), M = 1)
    set.seed(1000 * r + i)
    b <- rowMeans(QBGVAR:::.qb_country_tau(des, probs[k], draws, draws, 1L, "HS", base$args$control)$beta[[1]])
    dn <- QBGVAR:::.qb_country_design(cc, cN, X, base$gW, NULL, c(1, 1), FALSE)
    Zn <- cbind(dn$Y, dn$X[, grepl("\\*$", colnames(dn$X)), drop = FALSE])
    as.numeric(cbind(Zn[os - 1, , drop = FALSE], 1) %*% b)
  }, mc.cores = cores)
  for(i in seq_len(nrow(tasks))) qd[tasks$cc[i], tasks$j[i], match(os, origins), tasks$k[i]] <- res[[i]]
  message(sprintf("window %d of %d (%.1f min)", r, length(refits), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
qd <- aperm(apply(qd, 1:3, sort), c(2, 3, 4, 1)); dimnames(qd) <- dimnames(ref$qgvar)
ref$qgvar_d500 <- ref$qgvar_d; ref$qgvar_d <- qd; ref$qgvar_d_draws <- draws
saveRDS(ref, out); message("done")
